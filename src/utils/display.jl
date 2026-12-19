# Console output of the pump: the iteration table at verbose 1 and one line per iteration at verbose >= 2.

struct PumpDisplayColumn
    name::String
    width::Int
    decimals::Int
end

struct PumpDisplay
    column::Vector{PumpDisplayColumn}
end

# Add a column to the iteration table
function addColumn!(display::PumpDisplay, name::String, width::Int, decimals::Int = 0)
    push!(display.column, PumpDisplayColumn(name, width, decimals))
end

# Print the column names
function printHeader!(display::PumpDisplay)
    for col in display.column
        print(rpad(col.name, col.width))
    end
    println()
end

# Format a number with the column's decimals, in scientific notation if the integer part is too long
function formatValue(val::Float64, decimals::Int)
    if isnan(val)
        return "NaN"
    end

    fixedStr = Printf.format(Printf.Format("%.$(decimals)f"), val)
    dotIdx = findfirst('.', fixedStr)
    intDigits = count(isdigit, fixedStr[1:dotIdx-1])
    if intDigits <= DEF_MAX_INT_DIGITS
        return fixedStr
    end

    # Integer part exceeds the fixed digit cap: fall back to scientific notation
    return Printf.format(Printf.Format("%.$(decimals)e"), val)
end

# Number of flips, or empty if there were none
function formatFlips(flips::Int)
    return flips > 0 ? string(flips) : ""
end

# Print one row of the iteration table
function printRow!(display::PumpDisplay, values...)
    # Reprint the header every 10 iterations (values[1] is the iteration number).
    iter = values[1]
    if iter isa Integer && iter > 1 && (iter - 1) % 10 == 0
        printHeader!(display)
    end

    for (col, val) in zip(display.column, values)
        if val isa Float64
            val = formatValue(val, col.decimals)
        end
        print(rpad(string(val), col.width))
    end
    println()
end

# Print presolve, root LP and degeneracy information before the pump starts
function printInitialSolveInfo(scip, initObj, intIdx)
    # deg: share of nonbasic variables with zero reduced cost, high values mean many optimal LP solutions
    # varconsratio: estimate of the dimension of the optimal face
    deg = Ref{Cdouble}(0.0)
    varconsratio = Ref{Cdouble}(0.0)
    SCIP.@SCIP_CALL SCIP.SCIPgetLPDualDegeneracy(scip, deg, varconsratio)

    printstyled("[initialSolve]\n", color=:cyan)
    @printf("presolve = %d->%d vars, %d->%d conss, %d rounds, %.2fs\n",
        SCIP.SCIPgetNOrigVars(scip), SCIP.SCIPgetNVars(scip),
        SCIP.SCIPgetNOrigConss(scip), SCIP.SCIPgetNConss(scip),
        SCIP.SCIPgetNPresolRounds(scip), SCIP.SCIPgetPresolvingTime(scip))
    @printf("rootLP = %dx%d, origObj %.6f, %d iters, %.2fs\n",
        SCIP.SCIPgetNLPCols(scip), SCIP.SCIPgetNLPRows(scip),
        initObj, SCIP.SCIPgetNLPIterations(scip), SCIP.SCIPgetFirstLPTime(scip))
    @printf("lpSolves = %d (primal %d, dual %d, resolve %d)\n",
        SCIP.SCIPgetNLPs(scip), SCIP.SCIPgetNPrimalLPs(scip),
        SCIP.SCIPgetNDualLPs(scip), SCIP.SCIPgetNResolveLPs(scip))
    @printf("fracVars = %d / %d\n", SCIP.SCIPgetNLPBranchCands(scip), length(intIdx))
    @printf("separation = %d rounds, %d cuts\n",
        SCIP.SCIPgetNSepaRounds(scip), SCIP.SCIPgetNCutsApplied(scip))
    @printf("degeneracy = %.4f, var/cons %.4f\n", deg[], varconsratio[])
end

# Print how many columns and rows of the initial basis are at lower bound, basic or at upper bound
function printInitialBasisInfo(cstat, rstat)
    @printf("Initial basis: cstat L=%d B=%d U=%d | rstat L=%d B=%d U=%d\n",
        count(==(0), cstat), count(==(1), cstat), count(==(2), cstat),
        count(==(0), rstat), count(==(1), rstat), count(==(2), rstat))
end

# Build the iteration table, with the alpha and A columns only when they are used
function setupPumpDisplay(config)
    pumpDisplay = PumpDisplay(PumpDisplayColumn[])
    addColumn!(pumpDisplay, "iter", 7)
    addColumn!(pumpDisplay, "stage", 7)
    if config.alpha > 0.0
        addColumn!(pumpDisplay, "alpha", 9, 4)
    end
    addColumn!(pumpDisplay, "origObj", 15, 2)
    addColumn!(pumpDisplay, "projObj", 15, 4)
    addColumn!(pumpDisplay, "step", 15, 4)
    addColumn!(pumpDisplay, "nFrac", 8)
    addColumn!(pumpDisplay, "fwIters", 10)
    addColumn!(pumpDisplay, "fwGap", 13, 6)
    addColumn!(pumpDisplay, "time", 10, 2)
    addColumn!(pumpDisplay, "#flips", 8)
    if config.fwAsrShakes > 0
        addColumn!(pumpDisplay, "A", 3)
    end
    addColumn!(pumpDisplay, "P", 3)
    addColumn!(pumpDisplay, "R", 3)
    addColumn!(pumpDisplay, "status", 14)

    printstyled("[pump]\n", color=:cyan)
    printHeader!(pumpDisplay)

    return pumpDisplay
end

# Verbose-mode counterpart to printRow! for a single FW-projection iteration
function printVerboseIteration(
    stage::Int,
    alpha::Float64,
    origObj::Float64,
    projObj::Float64,
    step::Float64,
    nFrac::Int,
    fwIters::Int,
    fwGap::Float64,
    iterTime::Float64,
    flips::String,
    perturbed::Bool,
    restarted::Bool,
    outcome::String;
    shakeFlag::String = ""
)
    alphaStr = alpha > 0.0 ? @sprintf("alpha=%.4f ", alpha) : ""
    @printf("FW: stage=%d %sorigObj=%.4f projObj=%.4f step=%.4f nFrac=%d fwIters=%d fwGap=%.6g iterTime=%.4fs #flips=%s %sP=%s R=%s -> %s\n",
        stage, alphaStr, origObj, projObj, step, nFrac, fwIters, fwGap, iterTime, flips,
        shakeFlag, perturbed ? "*" : " ", restarted ? "*" : " ", outcome)
end

# P/A/R flag columns, A (active-set shake) only exists when fwAsrShakes is on
function flagCols(config, perturbed, shaken, restarted; blank = "")
    p = perturbed ? "*" : blank
    r = restarted ? "*" : blank
    return config.fwAsrShakes > 0 ? (shaken ? "*" : blank, p, r) : (p, r)
end

# Logs one FW-projection iteration's outcome
function logIteration(
    config, pumpDisplay, stats, stage, alpha, origObj, projObj, step, nFrac, fwIters, fwGap,
    iterTime, heurStartTime, flips, perturbed, restarted, shaken, rowLabel, verboseLabel
)
    if config.verbose == 1
        head = config.alpha > 0.0 ? (stats.pumpIterations, stage, alpha) : (stats.pumpIterations, stage)
        printRow!(pumpDisplay, head..., origObj, projObj, step, nFrac, fwIters, fwGap,
            timeElapsed(heurStartTime), formatFlips(flips), flagCols(config, perturbed, shaken, restarted)..., rowLabel)

    elseif config.verbose >= 2
        shakeFlag = config.fwAsrShakes > 0 ? "A=$(shaken ? "*" : " ") " : ""
        printVerboseIteration(stage, alpha, origObj, projObj, step, nFrac, fwIters, fwGap, iterTime,
            formatFlips(flips), perturbed, restarted, verboseLabel; shakeFlag = shakeFlag)
    end
end

# Logs a direct-acceptance event (RandFeasCheck / FeasRound / DiveSolve)
function logDirectAccept(
    config, pumpDisplay, stats, stage, alpha, origObj, step, heurStartTime,
    flips, perturbed, restarted, shaken, rowLabel, verboseLabel
)
    elapsed = timeElapsed(heurStartTime)
    if config.verbose == 1
        head = config.alpha > 0.0 ? (stats.pumpIterations, stage, alpha) : (stats.pumpIterations, stage)
        printRow!(pumpDisplay, head..., origObj, 0.0, step, 0, 0, NaN, elapsed,
            formatFlips(flips), flagCols(config, perturbed, shaken, restarted)..., rowLabel)

    elseif config.verbose >= 2
        alphaStr = alpha > 0.0 ? @sprintf("alpha=%.4f ", alpha) : ""
        shakeFlag = config.fwAsrShakes > 0 ? "A=$(shaken ? "*" : " ") " : ""
        @printf("%s: stage=%d %sorigObj=%.4f step=%.4f elapsed=%.4fs #flips=%s %sP=%s R=%s\n",
            verboseLabel, stage, alphaStr, origObj, step, elapsed, formatFlips(flips),
            shakeFlag, perturbed ? "*" : " ", restarted ? "*" : " ")
    end
end
