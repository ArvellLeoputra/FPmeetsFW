# Run statistics: gap and primal integral, the printed summary, and results.json.

# Seconds since start
function timeElapsed(start::Float64)
    return time() - start
end

# Instance name from an instance file path, without directory and file extension
function instanceName(fileName::String)
    base = basename(fileName)
    for suf in (".mps.gz", ".mps", ".lp.gz", ".lp")
        if endswith(base, suf)
            return base[1:end-length(suf)]
        end
    end
    return base
end

# Optimal or best known objective of the instance, from the "=opt=" and "=best=" lines of SOLU_FILE
function loadKnownOptimal(fileName::String)
    name = instanceName(fileName)
    if !isfile(SOLU_FILE)
        return NaN
    end
    for line in eachline(SOLU_FILE)
        parts = split(line)
        if length(parts) < 3
            continue
        end
        status = strip(parts[1], '=')
        if (status == "opt" || status == "best") && parts[2] == name
            return parse(Float64, parts[3])
        end
    end
    return NaN
end

# Primal gap to the optimal or best known objective: 0 if both are 0, |best - found| / |best| if both have
# the same sign, Inf otherwise or without a solution, NaN if no reference value is known
function computeGap(knownOptimal::Float64, primalBound::Float64, solutionFound::Bool)
    if isnan(knownOptimal)  # no reference available for this instance
        return NaN
    end
    if !solutionFound
        return Inf
    end
    if knownOptimal == 0.0 && primalBound == 0.0
        return 0.0
    elseif knownOptimal * primalBound > 0
        return abs(knownOptimal - primalBound) / abs(knownOptimal)
    else
        return Inf
    end
end

# Area under the primal gap over time, with gap 1 until the first solution
function computePrimalIntegral(events::Vector{Tuple{Float64, Float64}}, totalTime::Float64)
    area = 0.0
    prevTime = 0.0
    prevGap  = 1.0

    for (t, gap) in events
        area += prevGap * (t - prevTime)
        prevTime = t
        prevGap = gap
    end

    area += prevGap * (totalTime - prevTime)
    return area
end

# Fill in the final statistics. If the heuristic never ran, the result comes from SCIP alone.
function buildStats(scip::SCIP.SCIPData, heur::FPFWHeuristic, totalTime::Float64, fileName::String)
    stats = heur.data.stats
    stats.totalTime = totalTime

    if heur.data.called == 0
        stats.primalBound = Float64(SCIP.SCIPgetPrimalbound(scip))
        stats.rootTime = totalTime
        stats.solutionFound = SCIP.SCIPgetNSols(scip) > 0

        status = SCIP.SCIPgetStatus(scip)
        if status == SCIP.SCIP_STATUS_OPTIMAL
            stats.exitReason = SCIP_OPTIMAL
        elseif status == SCIP.SCIP_STATUS_INFEASIBLE
            stats.exitReason = SCIP_INFEASIBLE
        elseif status == SCIP.SCIP_STATUS_UNBOUNDED
            stats.exitReason = SCIP_UNBOUNDED
        elseif status == SCIP.SCIP_STATUS_TIMELIMIT
            stats.exitReason = SCIP_TIME_LIMIT
        elseif status == SCIP.SCIP_STATUS_NODELIMIT
            stats.exitReason = SCIP_NODE_LIMIT
        else
            stats.exitReason = SCIP_UNKNOWN
        end
    end

    stats.primalIntegral = computePrimalIntegral(stats.primalEvents, totalTime)
    stats.knownOptimal = loadKnownOptimal(fileName)
    stats.gap = computeGap(stats.knownOptimal, stats.primalBound, stats.solutionFound)
    return stats
end

# Record a found solution and its gap at the current time
function recordSolutionFound!(stats, exitReason, scip, heurStartTime)
    stats.solutionFound = true
    stats.exitReason = exitReason
    push!(stats.primalEvents, (timeElapsed(heurStartTime), min(1.0, Float64(SCIP.SCIPgetGap(scip)))))
    return SCIP.SCIP_FOUNDSOL
end

# Print the instance and SCIP version at the start of a run
function printRunInfo(scip::SCIP.SCIPData, config::FPFWConfig)
    name = unsafe_string(SCIP.SCIPgetProbName(scip))
    scipVersion = "$(SCIP.SCIPmajorVersion()).$(SCIP.SCIPminorVersion()).$(SCIP.SCIPtechVersion())"
    varCount = SCIP.SCIPgetNOrigVars(scip)
    binCount = SCIP.SCIPgetNBinVars(scip)
    intCount = SCIP.SCIPgetNIntVars(scip)
    contCount = SCIP.SCIPgetNContVars(scip)

    printstyled("[run info]\n", color=:cyan)
    println("runName = $(config.runName)")
    println("scipVersion = $scipVersion")
    println("instance = $name")
    println("totalVars = $varCount")
    println("binaryVars = $binCount")
    println("integerVars = $intCount")
    println("continuousVars = $contCount")
    println("readTime = $(round(SCIP.SCIPgetReadingTime(scip); digits=4))s")
end

# Print the FPFW settings of the run
function printConfigs(config::FPFWConfig)
    printstyled("[FPFW configs]\n", color=:cyan)
    println("norm = $(config.norm)")
    println("fwVariant = $(config.fwVariant)")
    println("fwMaxIterations = $(config.fwMaxIterations)")
    println("fwStepSize = $(config.fwStepSize)")
    if config.fwStepSize == :fixed
        println("fixedStepSize = $(config.fixedStepSize)")
    end
    println("fwStallMaxIters = $(config.fwStallMaxIters)")
    if config.fwStallMaxIters > 0
        println("fwMinImprovement = $(config.fwMinImprovement)")
    end
    println("fwLockThreshold = $(config.fwLockThreshold)")
    if config.fwLockThreshold > 0
        println("fwLockMaxFrac = $(config.fwLockMaxFrac)")
        println("fwLockCap = $(config.fwLockCap)")
    end
    println("timeLimit = $(config.timeLimit)")
    if config.scipTimeLimit > 0
        println("scipTimeLimit = $(config.scipTimeLimit)")
    end
    println("alpha = $(config.alpha)")
    println("alphaFactor = $(config.alphaFactor)")
    println("randomizedRounding = $(config.randRound ? "enabled" : "disabled")")
    println("walksatPerturb = $(config.walksatPerturb ? "enabled" : "disabled")")
    println("randomizedFeasibilityCheck = $(config.randFeasCheck ? "enabled" : "disabled")")
    println("fwWarmStart = $(config.fwWarmStart ? "enabled" : "disabled")")
    println("fwActiveSetRound = $(config.fwActiveSetRound ? "enabled" : "disabled")")
    println("fwAsrShakes = $(config.fwAsrShakes)")
    println("fwResetOnEscape = $(config.fwResetOnEscape)")
    println("lmoWarmStart = $(config.lmoWarmStart ? "enabled" : "disabled")")
    println("useDive = $(config.useDive ? "enabled" : "disabled")")
    println("exactCycleCheck = $(config.exactCycleCheck ? "enabled" : "disabled")")
    println("pumpStagnation = $(config.pumpStagnation ? "enabled" : "disabled")")
    println("presolve = $(config.presolve ? "enabled" : "disabled")")
    println("seed = $(config.seed)")
    println("verbose = $(config.verbose)")
end

# Print the result and pump statistics at the end of a run
function printResults(stats::FPFWStats)
    exitMsg = if stats.exitReason == TIME_LIMIT
        "time limit reached"
    elseif stats.exitReason == ITER_LIMIT
        "iteration limit reached without a solution"
    elseif stats.exitReason == INFEASIBLE_FW
        "FW returned a point outside the feasible polytope (numerical error)"
    elseif stats.exitReason == SOLUTION_ROUND
        "integer feasible solution found by direct rounding at iteration $(stats.pumpIterations)"
    elseif stats.exitReason == SOLUTION_DIVE
        "integer feasible solution found by dive (integers fixed, LP solved) at iteration $(stats.pumpIterations)"
    elseif stats.exitReason == SOLUTION_FWPROJ
        "integer feasible solution found by FW projection at iteration $(stats.pumpIterations)"
    elseif stats.exitReason == SOLUTION_RFC
        "integer feasible solution found by randomized rounding at iteration $(stats.pumpIterations)"
    elseif stats.exitReason == SCIP_OPTIMAL
        "problem solved to optimality by SCIP before heuristic was called"
    elseif stats.exitReason == SCIP_INFEASIBLE
        "LP is infeasible, thus MIP is infeasible"
    elseif stats.exitReason == SCIP_TIME_LIMIT
        "time limit reached before heuristic was called"
    elseif stats.exitReason == SCIP_NODE_LIMIT
        "SCIP node limit reached before heuristic was called"
    elseif stats.exitReason == SCIP_UNBOUNDED
        "LP is unbounded, thus MIP is unbounded"
    else
        "unknown exit"
    end

    printstyled("[result]\n", color=:cyan)
    println("primalBound = $(round(stats.primalBound, digits=4))")
    println("knownOptimal = $(isnan(stats.knownOptimal) ? "n/a" : round(stats.knownOptimal, digits=4))")
    gapStr = isnan(stats.gap) ? "n/a (no reference)" : isinf(stats.gap) ? "inf" : @sprintf("%.2f %%", stats.gap * 100)
    println("gap = $gapStr")
    println("primalIntegral = $(round(stats.primalIntegral, digits=4))")
    println("solFound = $(stats.solutionFound)")
    println("totalTime = $(round(stats.totalTime, digits=4))s")
    println("rootTime = $(round(stats.rootTime, digits=4))s")
    println("exitReason = $exitMsg")

    if !startswith(string(stats.exitReason), "SCIP_")
        printstyled("[pump stats]\n", color=:cyan)
        println("heurTime = $(round(stats.heurTime, digits=4))s")
        println("lmoSetupTime = $(round(stats.lmoSetupTime, digits=4))s")
        println("fwTime = $(round(stats.fwTime, digits=4))s")
        println("randRoundTime = $(round(stats.rrTime, digits=4))s")
        println("diveTime = $(round(stats.diveTime, digits=4))s")
        println("pumpIterations = $(stats.pumpIterations)")
        println("rfcCalls = $(stats.rfcCalls)")
        println("rfcProbeCalls = $(stats.rfcProbeCalls)")
        println("diveCalls = $(stats.diveCalls)")
        println("roundSubmits = $(stats.roundSubmits)")
        println("activeSetRoundCount = $(stats.activeSetRoundCount)")
        println("asrShakeCount = $(stats.asrShakeCount)")
        println("fwIterations = $(stats.fwIterations)")
        avgFwGapStr = stats.fwGapSamples > 0 ? @sprintf("%.6g", stats.sumFwGap / stats.fwGapSamples) : "n/a"
        println("avgFwGap = $avgFwGapStr")
        println("lmoSimplexIters = $(stats.lmoSimplexIters)")
        println("lockVarsPeak = $(stats.lockVarsPeak)")
        println("lockInfeasibleRetries = $(stats.lockInfeasibleRetries)")
        println("lockRejected = $(stats.lockRejected)")
        println("lockCheckSimplexIters = $(stats.lockCheckSimplexIters)")
        println("perturbCount = $(stats.perturbCount)")
        println("restartCount = $(stats.restartCount)")
        println("walksatCount = $(stats.walksatCount)")
        println("firstPerturbation = $(stats.firstPerturbation)")
    end
end

# Write the run statistics to resultsDir/results.json
function writeResults(stats::FPFWStats, config::FPFWConfig, fileName::String, resultsDir::String)
    mkpath(resultsDir)

    result = Dict(
        "instance" => basename(fileName),
        "runName" => config.runName,
        "primalBound" => stats.primalBound,
        "knownOptimal" => isnan(stats.knownOptimal) ? nothing : stats.knownOptimal,
        "gap" => isnan(stats.gap) ? "NaN" : (isinf(stats.gap) ? "Inf" : stats.gap),
        "primalIntegral" => stats.primalIntegral,
        "solutionFound" => stats.solutionFound,
        "totalTime" => stats.totalTime,
        "rootTime" => stats.rootTime,
        "heurTime" => stats.heurTime,
        "fwTime" => stats.fwTime,
        "randRoundTime" => stats.rrTime,
        "diveTime" => stats.diveTime,
        "lmoSetupTime" => stats.lmoSetupTime,
        "rfcCalls" => stats.rfcCalls,
        "rfcProbeCalls" => stats.rfcProbeCalls,
        "diveCalls" => stats.diveCalls,
        "roundSubmits" => stats.roundSubmits,
        "activeSetRoundCount" => stats.activeSetRoundCount,
        "asrShakeCount" => stats.asrShakeCount,
        "pumpIterations" => stats.pumpIterations,
        "fwIterations" => stats.fwIterations,
        "avgFwGap" => stats.fwGapSamples > 0 ? stats.sumFwGap / stats.fwGapSamples : nothing,
        "lmoSimplexIters" => stats.lmoSimplexIters,
        "lockVarsPeak" => stats.lockVarsPeak,
        "lockInfeasibleRetries" => stats.lockInfeasibleRetries,
        "lockRejected" => stats.lockRejected,
        "lockCheckSimplexIters" => stats.lockCheckSimplexIters,
        "perturbCount" => stats.perturbCount,
        "restartCount" => stats.restartCount,
        "walksatCount" => stats.walksatCount,
        "firstPerturbation" => stats.firstPerturbation,
        "exitReason" => string(stats.exitReason),
    )

    open(joinpath(resultsDir, "results.json"), "w") do io
        JSON.print(io, result, 2)
    end
end
