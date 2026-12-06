# Valid options for FPFWConfig fields
const VALID_NORMS = (:euclidean, :manhattan)
const VALID_FW_VARIANTS = (:vanilla, :away, :blended_pairwise, :blended)
const VALID_FW_STEP_SIZES = (:agnostic, :backtracking, :secant, :adaptive, :unitary, :fixed)

# Read a .cfg file into key => value pairs
function parseCfgFile(path::String)
    if !isfile(path)
        error("Configuration file 'fpfw.cfg' not found: $path")
    end

    params = Dict{String, String}()
    for line in readlines(path)
        line = strip(line)
        if !isempty(line) && !startswith(line, "#") && contains(line, "=")
            key, value = split(line, "=", limit=2)
            params[strip(key)] = strip(value)
        end
    end
    return params
end

# Parse and validate the settings into an FPFWConfig
function buildFPFWConfig(params::Dict{String, String})
    inputs = [
        "runName",
        "norm",
        "fwVariant",
        "fwMaxIterations",
        "fwStepSize",
        "timeLimit",
        "alpha",
        "alphaFactor",
        "randomizedRounding",
        "randomFeasibilityCheck",
        "walksatPerturb",
        "fwWarmStart",
        "lmoWarmStart",
        "useDive",
        "presolve",
        "seed",
        "verbose"
    ]

    for input in inputs
        if !haskey(params, input)
            error("Missing key '$input' in fpfw.cfg or CLI args")
        end
    end

    runName = params["runName"]
    norm = Symbol(params["norm"])
    fwVariant = Symbol(params["fwVariant"])
    fwMaxIterations = parse(Int, params["fwMaxIterations"])
    fwStepSize = Symbol(params["fwStepSize"])
    fixedStepSize = parse(Float64, get(params, "fixedStepSize", "0.5"))
    fwStallMaxIters = parse(Int, get(params, "fwStallMaxIters", "0"))
    fwMinImprovement = parse(Float64, get(params, "fwMinImprovement", "0.10"))
    fwLockThreshold = parse(Int, get(params, "fwLockThreshold", "0"))
    fwLockMaxFrac = parse(Float64, get(params, "fwLockMaxFrac", "0.1"))
    fwLockCap = parse(Int, get(params, "fwLockCap", "100"))
    timeLimit = parse(Float64, params["timeLimit"])
    scipTimeLimit = parse(Float64, get(params, "scipTimeLimit", "0.0"))
    alpha = parse(Float64, params["alpha"])
    alphaFactor = parse(Float64, params["alphaFactor"])
    randRound = parse(Bool, params["randomizedRounding"])
    randFeasCheck = parse(Bool, params["randomFeasibilityCheck"])
    walksatPerturb = parse(Bool, params["walksatPerturb"])
    fwWarmStart = parse(Bool, params["fwWarmStart"])
    fwActiveSetRound = parse(Bool, get(params, "fwActiveSetRound", "false"))
    fwActiveSetRoundStagnation = parse(Int, get(params, "fwActiveSetRoundStagnation", "0"))
    fwActiveSetRoundMaxStagnation = parse(Int, get(params, "fwActiveSetRoundMaxStagnation", "0"))
    fwAsrShakes = parse(Int, get(params, "fwAsrShakes", "0"))
    fwResetOnEscape = parse(Bool, get(params, "fwResetOnEscape", "false"))
    lmoWarmStart = parse(Bool, params["lmoWarmStart"])
    useDive = parse(Bool, params["useDive"])
    exactCycleCheck = parse(Bool, get(params, "exactCycleCheck", "true"))
    pumpStagnation = parse(Bool, get(params, "pumpStagnation", "true"))
    lmoSimplex = get(params, "lmoSimplex", "dual")
    lmoSimplex in ("dual", "primal") || error("lmoSimplex must be dual or primal, got $lmoSimplex")
    presolve = parse(Bool, params["presolve"])
    seed = parse(Int, params["seed"])
    verbose = parse(Int, params["verbose"])

    if verbose < 0 || verbose > 4
        error("Invalid verbose: $verbose. Must be 0, 1, 2, 3, or 4")
    end

    if norm ∉ VALID_NORMS
        error("Invalid norm: $norm. Must be one of: $VALID_NORMS")
    end

    if fwVariant ∉ VALID_FW_VARIANTS
        error("Invalid fwVariant: $fwVariant. Must be one of: $VALID_FW_VARIANTS")
    end

    if fwStepSize ∉ VALID_FW_STEP_SIZES
        error("Invalid fwStepSize: $fwStepSize. Must be one of: $VALID_FW_STEP_SIZES")
    end

    # Avoid manhattan norm with step sizes that require a smooth objective
    if norm == :manhattan && fwStepSize ∈ (:adaptive, :secant, :backtracking)
        error("manhattan norm requires a smooth objective — use agnostic, unitary, or fixed instead")
    end

    if fwStepSize == :fixed && (fixedStepSize <= 0.0 || fixedStepSize > 1.0)
        error("Invalid fixedStepSize: $fixedStepSize. Must be in (0, 1]")
    end

    # Avoid warm-starting the active set for manhattan norm
    if norm == :manhattan && fwWarmStart
        error("manhattan norm does not support fwWarmStart — set fwWarmStart=false")
    end

    if fwMaxIterations < 0
        error("Invalid fwMaxIterations: $fwMaxIterations. Must be a positive integer")
    end

    if fwStallMaxIters < 0
        error("Invalid fwStallMaxIters: $fwStallMaxIters. Must be >= 0 (0 disables the check)")
    end

    if fwMinImprovement <= 0.0 || fwMinImprovement >= 1.0
        error("Invalid fwMinImprovement: $fwMinImprovement. Must be in (0, 1)")
    end

    if fwLockThreshold < 0
        error("Invalid fwLockThreshold: $fwLockThreshold. Must be >= 0 (0 disables)")
    end

    if fwLockThreshold > 0 && !lmoWarmStart
        error("fwLockThreshold requires lmoWarmStart=true — bound-locking needs the raw SCIP-LPI LMO")
    end

    if fwLockThreshold > 0 && norm == :manhattan
        error("manhattan norm does not support fwLockThreshold — bound-locking is euclidean-only")
    end

    if fwActiveSetRound && (!fwWarmStart || fwVariant == :vanilla)
        error("fwActiveSetRound requires fwWarmStart=true and fwVariant != :vanilla — vanilla has no active set")
    end

    if fwActiveSetRoundStagnation < 0
        error("Invalid fwActiveSetRoundStagnation: $fwActiveSetRoundStagnation. Must be >= 0 (0 = every iteration)")
    end

    if fwActiveSetRoundMaxStagnation < 0
        error("Invalid fwActiveSetRoundMaxStagnation: $fwActiveSetRoundMaxStagnation. Must be >= 0 (0 = no ceiling)")
    end

    if fwAsrShakes < 0
        error("Invalid fwAsrShakes: $fwAsrShakes. Must be >= 0 (0 disables)")
    end

    if fwAsrShakes > 0 && (!fwWarmStart || fwVariant == :vanilla || fwStepSize == :unitary)
        error("fwAsrShakes requires fwWarmStart=true, fwVariant != :vanilla, and a non-unitary fwStepSize")
    end

    if !pumpStagnation && !(fwStepSize == :unitary && exactCycleCheck)
        error("pumpStagnation=false requires fwStepSize=unitary and exactCycleCheck=true — otherwise the pump never perturbs")
    end

    if fwResetOnEscape && (!fwWarmStart || fwVariant == :vanilla)
        error("fwResetOnEscape requires fwWarmStart=true and fwVariant != :vanilla — there is no active set to reset")
    end

    if fwAsrShakes > 0 && fwActiveSetRound
        error("fwAsrShakes and fwActiveSetRound are alternative uses of the active set; enable at most one")
    end

    if fwActiveSetRoundMaxStagnation > 0 && fwActiveSetRoundMaxStagnation <= fwActiveSetRoundStagnation
        error("fwActiveSetRoundMaxStagnation ($fwActiveSetRoundMaxStagnation) must be > fwActiveSetRoundStagnation ($fwActiveSetRoundStagnation), or the window is empty")
    end

    if fwLockMaxFrac <= 0.0 || fwLockMaxFrac > 1.0
        error("Invalid fwLockMaxFrac: $fwLockMaxFrac. Must be in (0, 1]")
    end

    if fwLockCap <= 0
        error("Invalid fwLockCap: $fwLockCap. Must be > 0")
    end

    if alpha < 0.0 || alpha > 1.0
        error("Invalid alpha: $alpha. Must be in [0, 1]")
    end

    if alphaFactor <= 0.0 || alphaFactor >= 1.0
        error("Invalid alphaFactor: $alphaFactor. Must be in (0, 1)")
    end

    return FPFWConfig(
        runName = runName,
        norm = norm,
        fwVariant = fwVariant,
        fwMaxIterations = fwMaxIterations,
        fwStepSize = fwStepSize,
        fixedStepSize = fixedStepSize,
        fwStallMaxIters = fwStallMaxIters,
        fwMinImprovement = fwMinImprovement,
        fwLockThreshold = fwLockThreshold,
        fwLockMaxFrac = fwLockMaxFrac,
        fwLockCap = fwLockCap,
        timeLimit = timeLimit,
        scipTimeLimit = scipTimeLimit,
        alpha = alpha,
        alphaFactor = alphaFactor,
        randRound = randRound,
        randFeasCheck = randFeasCheck,
        walksatPerturb = walksatPerturb,
        fwWarmStart = fwWarmStart,
        fwActiveSetRound = fwActiveSetRound,
        fwActiveSetRoundStagnation = fwActiveSetRoundStagnation,
        fwActiveSetRoundMaxStagnation = fwActiveSetRoundMaxStagnation,
        fwAsrShakes = fwAsrShakes,
        fwResetOnEscape = fwResetOnEscape,
        lmoWarmStart = lmoWarmStart,
        useDive = useDive,
        exactCycleCheck = exactCycleCheck,
        pumpStagnation = pumpStagnation,
        lmoPrimalSimplex = lmoSimplex == "primal",
        presolve = presolve,
        seed = seed,
        verbose = verbose,
    )
end

# Read the CLI args: MPS file, optional .cfg (default settings/fpfw.cfg), then key=value overrides
function loadConfig(args::Vector{String})
    if length(args) < 1
        error("Usage: julia main.jl <mps_file> [key=value ...]")
    end

    # Load MPS file
    if !isfile(args[1])
        error("File not found: $(args[1])")
    end
    fileName = args[1]

    # Load configuration file
    settingsDir = joinpath(@__DIR__, "..", "..", "settings")
    cliArgsIdx = 2

    if length(args) >= 2 && !contains(args[2], "=")
        cfgArg = args[2]
        if isfile(cfgArg)  # absolute path
            cfgPath = cfgArg
        elseif isfile(joinpath(settingsDir, cfgArg))  # relative path
            cfgPath = joinpath(settingsDir, cfgArg)
        else
            error("Configuration file not found: $cfgArg")
        end
        cliArgsIdx = 3
    else
        cfgPath = joinpath(settingsDir, "fpfw.cfg")
    end

    params = parseCfgFile(cfgPath)

    # Override parameters with CLI args
    for arg in args[cliArgsIdx:end]
        if contains(arg, "=")
            key, value = split(arg, "=", limit=2)
            params[strip(key)] = strip(value)
        end
    end

    # resultsDir is an optional CLI-only key: the directory to write results.json into.
    resultsDir = get(params, "resultsDir", "")

    return fileName, buildFPFWConfig(params), resultsDir
end
