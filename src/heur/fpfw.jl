# Build the LMO: raw SCIP-LPI (lmoWarmStart) or MOI-based. The LPI one's basis is seeded from SCIP's
# LP basis if optimal. Rebuilt at the stage-1 -> stage-2 transition too, since manhattan's aux rows are
# sized by activeGIntIdx; there the old LMO's last lock-free basis is carried over instead.
function setupLMO!(
    scip::Ptr{SCIP.SCIP_},
    data::FPFWRunData,
    config::FPFWConfig,
    lp::LPInfo,
    activeGIntIdx::Vector{Int},
    stage::Int;
    freeOld::Bool = false
)
    setupStart = time()
    if config.lmoWarmStart
        # Fallback basis = most recent basis from a successful lock-free solve (locks would leave
        # locked vars nonbasic at a tightened bound), so it is the safest one to carry over.
        prevCstat, prevRstat = Cint[], Cint[]
        if freeOld
            prevCstat, prevRstat = data.lmo.fallbackCstat[], data.lmo.fallbackRstat[]
            oldLpiRef = Ref(data.lmo.lpi)
            SCIP.@SCIP_CALL SCIP.SCIPlpiFree(oldLpiRef)
        end

        data.lmo = buildLPILMO(scip, lp.lpCols, lp.lpRows, lp.colDict, activeGIntIdx, config.norm, stage, lp.ncols, lp.nrows, config.verbose;
                                primal=config.lmoPrimalSimplex)
        scipLpiRef = Ref{Ptr{SCIP.SCIP_LPI}}(C_NULL)
        SCIP.@SCIP_CALL SCIP.SCIPgetLPI(scip, scipLpiRef)

        if !isempty(prevCstat)
            LPIinitBaseFrom(data.lmo, prevCstat, prevRstat, lp.ncols, lp.nrows)
        elseif SCIP.SCIPlpiIsOptimal(scipLpiRef[]) == SCIP.TRUE
            LPIinitBase(scip, data.lmo, lp.ncols, lp.nrows)
        end
    else
        data.lmo, data.auxConstraintRefs = SCIPbuildLMO(scip, lp.lpCols, lp.lpRows, lp.colDict, activeGIntIdx, config.norm, lp.ncols, lp.nrows)
    end
    data.stats.lmoSetupTime += timeElapsed(setupStart)
end

# Check if stage 1 is complete
#  1. All binaries are integral in xFrac, or
#  2. Stage 1 hit its iteration cap, or
#  3. Stage 1 stalled (DEF_STAGE1_NOIMPR_LIMIT iterations with no real closestDist gain)
function stage1Complete(
    st::StageState,
    scip::Ptr{SCIP.SCIP_},
    binIdx::Vector{Int},
    xFrac::Vector{Float64}
)::Bool
    return countFracVars(scip, binIdx, xFrac) == 0 ||
           st.stageIter >= DEF_STAGE1_MAX_ITER ||
           st.stage1NoImpr > DEF_STAGE1_NOIMPR_LIMIT
end

# Advance `st` from stage 1 (binaries only) to stage 2 (all integers): widen the active sets,
# rebuild the LMO and FW functions, reset the per-stage counters and cycle cache, and resume
# xFrac/prevProj from the closest point stage 1 reached.
function transitionToStage2!(
    st::StageState,
    scip::Ptr{SCIP.SCIP_},
    config::FPFWConfig,
    data::FPFWRunData,
    lp::LPInfo,
    xRound::Vector{Float64},
    xFrac::Vector{Float64},
    prevProj::Vector{Float64},
    visitedRounded::Set{UInt}
)
    st.stage = 2
    st.stageIter = 0
    st.activeGIntIdx = lp.gIntIdx
    st.activeIntIdx = lp.intIdx
    st.activeIntIdxSet = Set(lp.intIdx)
    st.avgFlips = min(DEF_AVG_FLIPS, length(lp.intIdx))

    setupLMO!(scip, data, config, lp, st.activeGIntIdx, st.stage; freeOld=true)
    f, grad!, dist = buildFWFunctions(config.norm, lp.binIdx, st.activeGIntIdx, st.activeIntIdx, xRound)

    empty!(visitedRounded)
    st.prevHash = UInt(0)
    st.bestProjObj = Inf
    st.stagnationCount = 0
    st.consecutivePerturbs = 0
    st.consecutiveAsrShakes = 0
    st.transitioned = true

    # LMO was just rebuilt, so locked bounds are already gone — reset tracking to match.
    empty!(st.lockedIdx)
    st.roundStableCount .= 0

    # Resume stage 2 from stage 1's closest projection and rounded point.
    xFrac .= st.closestFrac
    prevProj .= st.closestFrac
    st.closestDist = Inf

    return nothing, f, grad!, dist  # first return is for activeSet = nothing
end

# Projection using Frank-Wolfe
function fwProject(
    config::FPFWConfig,
    f::Function,
    grad!::Function,
    dist::Function,
    lmo::FrankWolfe.LinearMinimizationOracle,
    xFrac::Vector{Float64},
    xRound::Vector{Float64},
    activeGIntIdx::Vector{Int},
    activeIntIdx::Vector{Int},
    activeSet::Union{Nothing, FrankWolfe.ActiveSet},
    prevGrad::Vector{Float64},
    ncols::Int32,
    remainingTime::Float64
)
    # Rebuilt each call so stateful line searches (e.g. Adaptive) reset per FW solve
    ls = buildLineSearch(config.fwStepSize, config.fixedStepSize)

    if config.norm == :manhattan
        # Manhattan start: xFrac plus one aux per general integer, set to |xFrac - xRound| (a feasible start)
        nGInt = length(activeGIntIdx)
        xStart = zeros(Float64, ncols + nGInt)
        xStart[1:ncols] .= xFrac

        # Set feasible aux values to the distance from xFrac to xRound for each general integer
        for (k, i) in enumerate(activeGIntIdx)
            xStart[ncols + k] = abs(xFrac[i] - xRound[i])
        end

        gradFn = grad!
    else
        # Smooth norms start: xFrac (a feasible start)
        xStart = xFrac

        # check for grad flips in smooth norms (only when verbose >= 2)
        gradFn = grad!  # default to the original grad! function
        if config.verbose >= 2
            prevGrad .= 0.0
            gradFn = buildGradCheck(grad!, prevGrad, activeIntIdx, xRound)  # wrap grad! to check for flips
        end
    end

    # Build the callback for early termination if FW stagnates
    callback = if config.fwStallMaxIters > 0
        buildStallCallback(config.fwStallMaxIters, config.fwMinImprovement; debug=config.verbose >= 2)
    else
        nothing
    end

    fwResult = runFW(
        config.fwVariant,
        f,
        gradFn,
        lmo;
        x0=xStart,
        activeSet=activeSet,
        warmStart=config.fwWarmStart,
        ls=ls,
        remainingTime=remainingTime,
        fwMaxIterations=config.fwMaxIterations,
        callback=callback,
        verbose=false
    )

    xProj = config.norm == :manhattan ? fwResult.x[1:ncols] : fwResult.x
    projObj = dist(xProj, xRound)  # pure distance to the rounding target

    fwIters = isempty(fwResult.traj_data) ? 0 : fwResult.traj_data[end][1]
    fwGap = isempty(fwResult.traj_data) ? NaN : fwResult.traj_data[end][4]

    # Update the active set for warm-starting the next FW iteration (if enabled)
    if config.fwWarmStart && config.fwVariant !== :vanilla
        newActiveSet = fwResult.active_set
    else
        newActiveSet = activeSet
    end

    return xProj, projObj, fwIters, fwGap, newActiveSet
end

# Main FPFW Heuristic Implementation
function SCIP.find_primal_solution(
    scip::Ptr{SCIP.SCIP_},
    heur::FPFWHeuristic,
    heurtiming::SCIP.SCIP_HEURTIMING,
    nodeinfeasible::Bool,
    heur_ptr::Ptr{SCIP.SCIP_HEUR},
)::Tuple{SCIP.SCIP_RETCODE, SCIP.SCIP_RESULT}
    config = heur.config
    data = heur.data
    stats = data.stats

    # Guard the heuristic to only run once per solve
    if data.called > 0
        return (SCIP.SCIP_OKAY, SCIP.SCIP_DIDNOTRUN)
    end

    # DURINGLPLOOP can fire mid-LP-solve; only proceed once the LP is actually optimal
    if SCIP.SCIPgetLPSolstat(scip) != SCIP.SCIP_LPSOLSTAT_OPTIMAL
        return (SCIP.SCIP_OKAY, SCIP.SCIP_DIDNOTRUN)
    end

    # Get LP data
    lp = getLPInfo(scip)
    (; lpCols, lpRows, colDict, binIdx, gIntIdx, intIdx, ncols, nrows, initSol) = lp
    data.gIntFlipBudgetCap = max(length(gIntIdx) ÷ 10, DEF_MIN_GINT_FLIP_CAP)

    data.called += 1

    if config.scipTimeLimit > 0
        SCIP.@SCIP_CALL SCIP.SCIPsetRealParam(scip, "limits/time", SCIP.SCIPgetSolvingTime(scip) + config.timeLimit)
    end

    # Time tracking
    heurStartTime = time()
    rootTime = SCIP.SCIPgetSolvingTime(scip)
    heurTimeLimit = config.timeLimit
    stats.rootTime = rootTime

    # Log initial LP solve info
    if config.verbose >= 1
        initObj = origObjective(scip, lpCols, initSol, ncols)
        printInitialSolveInfo(scip, initObj, intIdx)
    end

    # Log initial basis info
    if config.verbose >= 2
        cstat, rstat = LPIgetBase(scip, ncols, nrows)
        printInitialBasisInfo(cstat, rstat)
    end

    # Per-stage state
    st = if countFracVars(scip, binIdx, initSol) > 0
        StageState(; stage=1, activeIntIdx=binIdx, activeGIntIdx=Int[], closestFrac=copy(initSol), closestRound=copy(initSol), roundStableCount=zeros(Int, ncols))
    else
        StageState(; stage=2, activeIntIdx=intIdx, activeGIntIdx=gIntIdx, closestFrac=copy(initSol), closestRound=copy(initSol), roundStableCount=zeros(Int, ncols))
    end

    if config.verbose >= 2
        printstyled("[debug info]\n", color=:yellow)
    end

    # Build LMO from current LP
    setupLMO!(scip, data, config, lp, st.activeGIntIdx, st.stage)

    # Solution vectors
    xFrac = copy(initSol)              # LP-feasible solution
    prevProj = copy(initSol)           # for distance calculation
    xRound = zeros(Float64, ncols)     # rounded solution (target for FW projection)
    prevRound = zeros(Float64, ncols)  # for cycle detection
    xProbe = zeros(Float64, ncols)     # for randomized feasibility check

    # FW setup
    activeSet = nothing
    prevGrad = zeros(Float64, ncols)  # for detecting gradient flips in smooth norms (only used at verbose >= 2)
    f, grad!, dist = buildFWFunctions(config.norm, binIdx, st.activeGIntIdx, st.activeIntIdx, xRound)

    # Objective feasibility pump: initial weight, disabled when there's no objective
    alpha = lp.objScale > 0.0 ? config.alpha : 0.0

    # Cycle detection cache (only used with unitary step size)
    visitedRounded = Set{UInt}()

    # TODO: store the best solution found across iterations, not just the first one
    # foundSolution = nothing

    pumpDisplay = config.verbose == 1 ? setupPumpDisplay(config) : nothing

    # Main FPFW loop
    result = SCIP.SCIP_DIDNOTFIND
    while true
        # Check time limit
        if timeElapsed(heurStartTime) > heurTimeLimit
            stats.exitReason = TIME_LIMIT
            break
        end

        # Check stage 2 iteration cap
        if st.stage == 2 && st.stageIter >= DEF_STAGE2_MAX_ITER
            stats.exitReason = ITER_LIMIT
            break
        end

        # Advance to stage 2 once stage 1 is done (binaries satisfied / iter cap / stalled)
        if st.stage == 1 && stage1Complete(st, scip, lp.binIdx, xFrac)
            activeSet, f, grad!, dist = transitionToStage2!(st, scip, config, data, lp,
                                                            xRound, xFrac, prevProj, visitedRounded)
        end

        # Check global iteration limit (should rarely be reached since stage 1 and stage 2 have their own caps)
        if stats.pumpIterations >= DEF_MAX_PUMP_ITER
            stats.exitReason = ITER_LIMIT
            break
        end

        stats.pumpIterations += 1
        st.stageIter += 1
        restarted = false
        perturbed = false
        shaken = false
        flips = 0

        iterStartTime = time()  # FP iter start time

        if config.verbose >= 2
            printstyled("[FPFW Iteration $(stats.pumpIterations)]\n"; color=:blue)
        end

        # Random feasibility check (skip the first iteration to save time)
        if config.randFeasCheck && stats.pumpIterations > 1 && timeElapsed(heurStartTime) <= heurTimeLimit
            rrStartTime = time()
            stats.rfcCalls += 1
            found, probed = randFeasCheck!(scip, heur_ptr, lp, xFrac, xProbe)
            stats.rrTime += timeElapsed(rrStartTime)
            probed && (stats.rfcProbeCalls += 1)

            if found
                result = recordSolutionFound!(stats, SOLUTION_RFC, scip, heurStartTime)
                origObj = origObjective(scip, lpCols, xProbe, ncols)
                step = dist(xProbe, prevProj)

                logDirectAccept(config, pumpDisplay, stats, st.stage, alpha, origObj, step, heurStartTime, flips, perturbed, restarted, shaken, "randFeasCheck", "RandFeasCheck")

                break
            end
        end

        # Step 1: Round LP-feasible solution w.r.t. the current stage's active integer variables.
        if st.transitioned
            # First stage-2 iterate: keep stage 1's binary rounding, round general integers only
            roundSolution!(xRound, st.closestRound, gIntIdx, config.randRound)
            st.transitioned = false
        else
            if config.fwActiveSetRound && activeSet !== nothing && !isempty(activeSet.atoms) &&
               st.stagnationCount >= config.fwActiveSetRoundStagnation &&
               (config.fwActiveSetRoundMaxStagnation <= 0 || st.stagnationCount < config.fwActiveSetRoundMaxStagnation)
                roundSolution!(xRound, sampleActiveSetAtom(activeSet), st.activeIntIdx, config.randRound)
                stats.activeSetRoundCount += 1
            else
                roundSolution!(xRound, xFrac, st.activeIntIdx, config.randRound)
            end
        end

        # Rounding debug info
        if config.verbose >= 2
            fracIdx = [i for i in st.activeIntIdx if !isVarInteger(scip, xFrac[i])]
            nUp = count(i -> xRound[i] > xFrac[i], fracIdx)
            nDown = length(fracIdx) - nUp
            nChanged = count(i -> SCIP.SCIPisEQ(scip, xRound[i], prevRound[i]) == SCIP.FALSE, fracIdx)
            println("  xRound: $nUp up, $nDown down, $nChanged changed / $(length(fracIdx)) fractional")
        end

        # Cycle / stagnation detection
        repeatRound = false  # unitary only: xRound identical to one already submitted this stage
        if config.fwStepSize == :unitary && config.exactCycleCheck
            h = hashRounded(xRound, st.activeIntIdx)

            # stucked: the rounded solution is identical to the previous iteration's
            # cycled: the rounded solution has been seen before (but not in the previous iteration)
            stucked = h == st.prevHash
            cycled = !stucked && h in visitedRounded
            stagnated = config.pumpStagnation && st.stagnationCount >= DEF_MAX_STAGNATION

            if stucked || cycled || stagnated
                # Restart (rather than perturb) on a genuine longer cycle or if the perturbation limit has been reached
                doRestart = cycled || st.consecutivePerturbs >= DEF_MAX_PERTURBS

                if !doRestart
                    flips, nWalksat = perturb(scip, xRound, xFrac, lp, st, config)
                    perturbed = flips > 0
                    if perturbed
                        stats.perturbCount += 1
                        if stats.firstPerturbation == 0
                            stats.firstPerturbation = stats.pumpIterations
                        end
                        if nWalksat > 0
                            stats.walksatCount += 1
                        end
                        st.consecutivePerturbs += 1
                        st.stagnationCount = 0
                        st.bestProjObj = Inf
                        h = hashRounded(xRound, st.activeIntIdx)  # rehash after perturbation
                        # check if the perturbation produced an already-seen rounded solution
                        if h in visitedRounded
                            doRestart = true
                        end
                    else
                        # edge case: perturbation failed to flip any variables, so escalate to a restart
                        # happens only when the LP solution is already integral but rejected by SCIP
                        doRestart = true
                    end
                end

                if doRestart
                    for _ in 1:DEF_MAX_RES_RETRIES
                        flips = restart(scip, xRound, xFrac, prevRound, lp, st, config, data)
                        if flips > 0
                            stats.restartCount += 1
                            restarted = true
                        end
                        h = hashRounded(xRound, st.activeIntIdx)  # rehash after restart
                        if !(h == st.prevHash || h in visitedRounded)
                            break
                        end
                    end

                    if restarted
                        st.consecutivePerturbs = 0
                        st.consecutiveAsrShakes = 0
                        st.stagnationCount = 0
                        st.bestProjObj = Inf
                    end
                end
            end

            # Check if we visited this rounded point, either last iter or in the visitedRounded
            # If so, we can skip the resubmit below
            repeatRound = h == st.prevHash || h in visitedRounded

            st.prevHash = h
            updateLockState!(scip, st, config, data.lmo, xRound, prevRound, stats, ncols)
            prevRound .= xRound
            push!(visitedRounded, h)
        else
            # Non-unitary FW (or exactCycleCheck=false) converges gradually, so exact-hash cycle detection would over-trigger
            # Use objective stagnation instead (no improvement for DEF_MAX_STAGNATION iterations)
            if st.stagnationCount >= DEF_MAX_STAGNATION
                # Active-set shake: an informed escape tried before a blind perturb; needs >= 2 atoms,
                # otherwise the sampled atom is xFrac itself and the shake would be a no-op
                if st.consecutiveAsrShakes < config.fwAsrShakes && activeSet !== nothing &&
                   length(activeSet.atoms) >= 2
                    st.consecutiveAsrShakes += 1
                    roundSolution!(xRound, sampleActiveSetAtom(activeSet), st.activeIntIdx, config.randRound)
                    stats.asrShakeCount += 1
                    shaken = true
                    st.stagnationCount = 0
                    st.bestProjObj = Inf
                    if config.verbose >= 2
                        println("  [asrShake] $(st.consecutiveAsrShakes)/$(config.fwAsrShakes) from $(length(activeSet.atoms)) atoms")
                    end
                # consecutivePerturbs: perturbs since the last restart (or stage start)
                elseif st.consecutivePerturbs < DEF_MAX_PERTURBS
                    st.consecutivePerturbs += 1
                    flips, nWalksat = perturb(scip, xRound, xFrac, lp, st, config)
                    if nWalksat > 0
                        stats.walksatCount += 1
                    end
                    perturbed = flips > 0
                    if perturbed
                        stats.perturbCount += 1
                        if stats.firstPerturbation == 0
                            stats.firstPerturbation = stats.pumpIterations
                        end
                        # Reset counters; a real perturb re-arms the active-set shakes
                        st.stagnationCount = 0
                        st.bestProjObj = Inf
                        st.consecutiveAsrShakes = 0
                    end

                else  # escalate to a restart once consecutivePerturbs reaches DEF_MAX_PERTURBS
                    flips = restart(scip, xRound, xFrac, prevRound, lp, st, config, data)
                    restarted = flips > 0
                    if restarted
                        stats.restartCount += 1
                        # Reset counters
                        st.consecutivePerturbs = 0
                        st.consecutiveAsrShakes = 0
                        st.stagnationCount = 0
                        st.bestProjObj = Inf
                    end
                end
            end
            updateLockState!(scip, st, config, data.lmo, xRound, prevRound, stats, ncols)
            prevRound .= xRound
        end

        # LMO's rounding-target constraints must reflect the final xRound (post perturb/restart)
        if config.norm == :manhattan
            if config.lmoWarmStart
                LPIupdateRounding!(data.lmo, st.activeGIntIdx, xRound)
            else
                MOIupdateRounding!(data.lmo, data.auxConstraintRefs, st.activeGIntIdx, xRound)
            end
        end

        if perturbed && config.verbose >= 4
            println("  xRound = $(xRound[st.activeIntIdx])  (after perturb)")
        end

        if restarted && config.verbose >= 4
            println("  xRound = $(xRound[st.activeIntIdx])  (after restart)")
        end

        # Try to submit the rounded solution to SCIP.
        # Avoid submitting a rounding that was already submitted (and rejected) earlier this stage.
        if !repeatRound
            stats.roundSubmits += 1
            if submitSolution(scip, heur_ptr, lpCols, xRound, ncols)
                result = recordSolutionFound!(stats, SOLUTION_ROUND, scip, heurStartTime)
                origObj = origObjective(scip, lpCols, xRound, ncols)
                step = dist(xRound, prevProj)

                logDirectAccept(config, pumpDisplay, stats, st.stage, alpha, origObj, step, heurStartTime, flips, perturbed, restarted, shaken, "feasRound", "FeasRound")

                break
            end
        end

        # Skip diveSolve in stage 1 (only binaries are active, so diveSolve can't produce a complete MIP solution)
        # Skip it without continuous columns: fixing all integers leaves nothing to solve, so it would only repeat the rejected submit
        if config.useDive && st.stage == 2 && length(intIdx) < ncols && timeElapsed(heurStartTime) <= heurTimeLimit
            if config.verbose >= 2
                printstyled("  [diveSolve] fixing integers to the current rounding and diving to solve for continuous values...\n", color=:yellow)
            end
            diveStartTime = time()
            stats.diveCalls += 1
            feasible, sol = diveSolve(scip, lpCols, intIdx, xRound, ncols,
                                      heurTimeLimit - timeElapsed(heurStartTime))
            stats.diveTime += timeElapsed(diveStartTime)
            if feasible
                if submitSolution(scip, heur_ptr, lpCols, sol, ncols)
                    result = recordSolutionFound!(stats, SOLUTION_DIVE, scip, heurStartTime)
                    origObj = origObjective(scip, lpCols, sol, ncols)
                    step = dist(sol, prevProj)

                    logDirectAccept(config, pumpDisplay, stats, st.stage, alpha, origObj, step, heurStartTime, flips, perturbed, restarted, shaken, "diveSolve", "DiveSolve")
                    break
                end
            end
        end

        # Step 2: "Projection" using Frank-Wolfe
        fOFP, gradOFP! = f, grad!
        if alpha > 0.0
            distScale = sqrt(length(st.activeIntIdx))  # || delta ||
            weight = distScale / max(lp.objScale, 1.0)
            fOFP, gradOFP! = buildOFPFunctions(f, grad!, alpha, weight, lp.objCoeffs, ncols)
        end

        remainingTime = heurTimeLimit - timeElapsed(heurStartTime)
        if remainingTime <= 0
            stats.exitReason = TIME_LIMIT
            break
        end
        
        # Optionally drop the active set after a perturbation or restart (not a shake), so this FW call
        # starts from xFrac alone instead of vertices that fit the target before the escape
        if config.fwResetOnEscape && (perturbed || restarted)
            activeSet = nothing
        end

        fwStartTime = time()
        # Simplex counters and fallback basis exist only on the raw-LPI LMO (lmoWarmStart)
        isLPI = data.lmo isa LPILMO
        simplexItersBefore = isLPI ? data.lmo.simplexIters[] : 0

        # Bound the LMO's own LP solves to what's left of the budget, so a single slow LP can't run unbounded
        data.lmo.deadline[] = time() + remainingTime

        local xProj, projObj, fwIters, fwGap
        deadlineExceeded = false
        solverError = false
        for attempt in 1:2
            try
                xProj, projObj, fwIters, fwGap, activeSet = fwProject(
                    config, fOFP, gradOFP!, dist, data.lmo, xFrac, xRound, st.activeGIntIdx, st.activeIntIdx,
                    activeSet, prevGrad, ncols, remainingTime
                )
                # Solve just succeeded with nothing locked: save this basis as the retry fallback.
                if isLPI && isempty(st.lockedIdx)
                    cstat, rstat = LPIgetLMOBase(data.lmo)
                    data.lmo.fallbackCstat[] = cstat
                    data.lmo.fallbackRstat[] = rstat
                end
                break
            catch e
                if e isa LMODeadlineExceeded
                    deadlineExceeded = true
                    break
                elseif e isa LMOSolverError
                    # Solver error: give up cleanly instead of crashing
                    solverError = true
                    break
                elseif e isa LMOPrimalInfeasible && attempt == 1 && isLPI
                    # Unlock everything and reset the warm-start basis to the fallback, then retry.
                    unlockAll!(st, data.lmo)
                    if !isempty(data.lmo.fallbackCstat[])
                        LPIsetBase(data.lmo, data.lmo.fallbackCstat[], data.lmo.fallbackRstat[])
                    end
                    stats.lockInfeasibleRetries += 1
                elseif !isLPI || e isa LMOPrimalInfeasible
                    # MOI-based LMO error, or still infeasible after the retry (numerical trouble): treat as a solver error
                    solverError = true
                    break
                else
                    rethrow()
                end
            end
        end

        if deadlineExceeded
            stats.fwTime += timeElapsed(fwStartTime)
            stats.lmoSimplexIters += isLPI ? data.lmo.simplexIters[] - simplexItersBefore : 0
            stats.exitReason = TIME_LIMIT
            break
        end

        if solverError
            stats.fwTime += timeElapsed(fwStartTime)
            stats.lmoSimplexIters += isLPI ? data.lmo.simplexIters[] - simplexItersBefore : 0
            stats.exitReason = INFEASIBLE_FW
            break
        end

        # Update FW stats
        stats.fwTime += timeElapsed(fwStartTime)
        stats.fwIterations += fwIters
        stats.lmoSimplexIters += isLPI ? data.lmo.simplexIters[] - simplexItersBefore : 0
        if !isnan(fwGap)
            stats.sumFwGap += fwGap
            stats.fwGapSamples += 1
        end

        if config.verbose >= 4
            println("   xProj = $(xProj[st.activeIntIdx])")
        end

        # Compute metrics for logging
        origObj = origObjective(scip, lpCols, xProj, ncols)
        nFrac = countFracVars(scip, st.activeIntIdx, xProj)
        step = dist(xProj, prevProj)
        iterTime = timeElapsed(iterStartTime)

        # Safety check: FW must always return a feasible point (LP polytope is preserved)
        if !isSolutionLPFeasible(scip, lpRows, lpCols, xProj, colDict)
            stats.exitReason = INFEASIBLE_FW
            logIteration(config, pumpDisplay, stats, st.stage, alpha, origObj, projObj, step, nFrac, fwIters, fwGap,
                iterTime, heurStartTime, flips, perturbed, restarted, shaken, "infeasibleFW", "infeasibleFW")
            break
        end

        # stagnationCount: iters without a DEF_MIN_IMPROVEMENT drop vs bestProjObj (best since the last shake).
        # used to trigger perturb/restart
        if projObj < st.bestProjObj * (1 - DEF_MIN_IMPROVEMENT)
            st.bestProjObj = projObj
            st.stagnationCount = 0
        else
            st.stagnationCount += 1
        end

        # stage1NoImpr: iters without a DEF_MIN_IMPROVEMENT drop vs closestDist (stage's all-time best, survives shakes).
        # used to force the stage 1 -> 2 transition
        if st.stage == 1
            if projObj < st.closestDist * (1 - DEF_MIN_IMPROVEMENT)
                st.stage1NoImpr = 0
            else
                st.stage1NoImpr += 1
            end
        end

        # Closest point of the stage
        if SCIP.SCIPisLT(scip, projObj, st.closestDist) == SCIP.TRUE
            st.closestDist = projObj
            st.closestFrac .= xProj
            st.closestRound .= xRound
        end

        # Step 3: Check feasibility and integrality
        if isSolutionIntegral(scip, xProj, intIdx)
            if submitSolution(scip, heur_ptr, lpCols, xProj, ncols)
                result = recordSolutionFound!(stats, SOLUTION_FWPROJ, scip, heurStartTime)
                logIteration(config, pumpDisplay, stats, st.stage, alpha, origObj, projObj, step, nFrac, fwIters, fwGap,
                    iterTime, heurStartTime, flips, perturbed, restarted, shaken, "feasFWProj", "accepted")

                break
            else  # if SCIP rejects the solution, continue
                logIteration(config, pumpDisplay, stats, st.stage, alpha, origObj, projObj, step, nFrac, fwIters, fwGap,
                    iterTime, heurStartTime, flips, perturbed, restarted, shaken, "rejected", "rejected")
            end
        else  # if xProj is not integral, continue to the next iteration
            logIteration(config, pumpDisplay, stats, st.stage, alpha, origObj, projObj, step, nFrac, fwIters, fwGap,
                iterTime, heurStartTime, flips, perturbed, restarted, shaken, "", "continuing")
        end

        if alpha > 0.0
            alpha *= config.alphaFactor
            if alpha <= DEF_ALPHA_MIN
                alpha = 0.0
            end
        end

        # Continue with the projected solution for next FW iteration
        prevProj .= xProj
        xFrac .= xProj
    end

    # Finalize stats
    stats.heurTime = timeElapsed(heurStartTime)
    stats.primalBound = Float64(SCIP.SCIPgetPrimalbound(scip))

    # Free the LMO if it was warm-started
    if config.lmoWarmStart && data.lmo !== nothing
        lpiRef = Ref(data.lmo.lpi)
        SCIP.@SCIP_CALL SCIP.SCIPlpiFree(lpiRef)
        data.lmo = nothing
    end

    return (SCIP.SCIP_OKAY, result)
end