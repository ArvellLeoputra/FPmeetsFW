# Solve one instance with the FPFW heuristic and write the results.

# Read the instance, run SCIP with the heuristic at the root, then print and save the statistics
function runInstance(fileName::String, config::FPFWConfig, resultsDir::String="")
    printstyled("Timestamp: ", Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"), "\n", color=:cyan)

    globalStartTime = time()
    Random.seed!(config.seed)

    scipTimeLimit = config.scipTimeLimit > 0 ? config.scipTimeLimit : config.timeLimit
    model = minimal_setup(time_limit=scipTimeLimit, presolve=config.presolve, verbosity=config.verbose)
    backend = JuMP.unsafe_backend(model)
    scip = backend.inner

    SCIP.@SCIP_CALL SCIP.SCIPreadProb(scip, fileName, C_NULL)

    printRunInfo(scip, config)
    printConfigs(config)

    heur = FPFWHeuristic(config, FPFWRunData())
    SCIP.include_heuristic(
        backend,
        heur,
        name="FPFWHeuristic",
        priority=9999,
        timing_mask=SCIP.SCIP_HEURTIMING_DURINGLPLOOP
    )
    # Not checked: SCIP can end with an LP error after the heuristic, and the results are still written
    SCIP.SCIPsolve(scip)

    totalTime = timeElapsed(globalStartTime)

    stats = buildStats(scip, heur, totalTime, fileName)
    printResults(stats)

    if !isempty(resultsDir)
        writeResults(stats, config, fileName, resultsDir)
    end

    return nothing
end
