# Root-node check of MIPLIB instances, flags the ones to exclude.
# Usage, all instances or one SLURM array task:
#   julia --project scripts/instance_filter/filter_instances.jl <instance_dir> [out.csv] [rootTimeLimit]
#   julia --project scripts/instance_filter/filter_instances.jl <instance_dir> <outDir> <rootTimeLimit> task <taskIndex>

using JuMP
using SCIP

include("../../src/scip/setup.jl")

struct RootSolve
    readOk::Bool
    nVars::Int32
    nBin::Int32
    nInt::Int32
    nCont::Int32
    status::Symbol       # :optimal, :infeasible, :unbounded, :nodelimit, :timelimit, :unknown
    rootTime::Float64
    nRootLPIters::Int64
    presolTime::Float64
    solveTime::Float64
end

struct InstanceReport
    name::String
    nVars::Int32
    nBin::Int32
    nInt::Int32
    nCont::Int32
    status::Symbol
    rootTime::Float64
    nRootLPIters::Int64
    presolTime::Float64
    solveTime::Float64
    exclude::Bool
    reason::String
end

const CSV_HEADER = "name,nVars,nBin,nInt,nCont,status,rootTime,nRootLPIters,presolTime,solveTime,exclude,reason"

csvRow(r::InstanceReport) = "$(r.name),$(r.nVars),$(r.nBin),$(r.nInt),$(r.nCont),$(r.status),$(round(r.rootTime,digits=3)),$(r.nRootLPIters),$(round(r.presolTime,digits=3)),$(round(r.solveTime,digits=3)),$(r.exclude),\"$(r.reason)\""

function classifyStatus(scip::SCIP.SCIPData)
    status = SCIP.SCIPgetStatus(scip)
    if status == SCIP.SCIP_STATUS_OPTIMAL
        return :optimal
    elseif status == SCIP.SCIP_STATUS_INFEASIBLE
        return :infeasible
    elseif status == SCIP.SCIP_STATUS_UNBOUNDED
        return :unbounded
    elseif status == SCIP.SCIP_STATUS_NODELIMIT
        return :nodelimit   # expected outcome: root node processed, branching would continue
    elseif status == SCIP.SCIP_STATUS_TIMELIMIT
        return :timelimit
    else
        return :unknown
    end
end

# Solve only the root node of one instance.
function solveRoot(filePath::String, rootTimeLimit::Float64, presolve::Bool)::RootSolve
    # timed over setup + read + solve, like totalTime in the FPFW run
    startT = time()

    model = minimal_setup(time_limit=rootTimeLimit, node_limit=1, presolve=presolve)
    backend = JuMP.unsafe_backend(model)
    scip = backend.inner

    readOk = true
    try
        SCIP.SCIPreadProb(scip, filePath, C_NULL)
    catch
        readOk = false
    end

    if !readOk
        return RootSolve(false, Int32(0), Int32(0), Int32(0), Int32(0), :unknown, 0.0, Int64(0), 0.0, 0.0)
    end

    nVars = SCIP.SCIPgetNOrigVars(scip)
    nBin  = SCIP.SCIPgetNBinVars(scip)
    nInt  = SCIP.SCIPgetNIntVars(scip)
    nCont = SCIP.SCIPgetNContVars(scip)

    SCIP.SCIPsolve(scip)
    rootTime = time() - startT

    status = classifyStatus(scip)

    # SCIP's own clocks, without read and setup
    nRootLPIters = SCIP.SCIPgetNRootLPIterations(scip)
    presolTime = SCIP.SCIPgetPresolvingTime(scip)
    solveTime = SCIP.SCIPgetSolvingTime(scip)

    return RootSolve(true, nVars, nBin, nInt, nCont, status, rootTime, nRootLPIters, presolTime, solveTime)
end

function checkInstance(filePath::String, rootTimeLimit::Float64)::InstanceReport
    name = basename(filePath)

    r = solveRoot(filePath, rootTimeLimit, true)

    if !r.readOk
        return InstanceReport(name, Int32(0), Int32(0), Int32(0), Int32(0),
            :unknown, 0.0, Int64(0), 0.0, 0.0, true, "failed to read")
    end

    exclude = false
    reason = ""

    if r.nBin + r.nInt == 0
        exclude = true
        reason = "no binary/general-integer variables"
    elseif r.status == :optimal
        exclude = true
        reason = "solved at root node without a primal heuristic"
    elseif r.status == :infeasible
        exclude = true
        reason = "infeasible"
    elseif r.status == :unbounded
        exclude = true
        reason = "unbounded"
    elseif r.status == :timelimit
        exclude = true
        reason = "root LP/presolve did not finish within rootTimeLimit=$(rootTimeLimit)s"
    elseif r.rootTime > rootTimeLimit
        exclude = true
        reason = "total root-check time (read+setup+solve = $(round(r.rootTime, digits=1))s) exceeded rootTimeLimit=$(rootTimeLimit)s"
    end

    return InstanceReport(name, r.nVars, r.nBin, r.nInt, r.nCont, r.status, r.rootTime,
        r.nRootLPIters, r.presolTime, r.solveTime, exclude, reason)
end

function findInstanceFiles(instanceDir::String)
    files = filter(readdir(instanceDir)) do f
        endswith(f, ".mps") || endswith(f, ".lp") || endswith(f, ".mps.gz") || endswith(f, ".lp.gz")
    end
    sort!(files)
    return files
end

# Check all instances in a row, skipping those already in outCsv.
function runAll(instanceDir::String, outCsv::String, rootTimeLimit::Float64)
    files = findInstanceFiles(instanceDir)

    done = alreadyProcessed(outCsv)
    remaining = filter(f -> !(f in done), files)
    fileMode = isempty(done) ? "w" : "a"

    if !isempty(done)
        println("Resuming: $(length(done))/$(length(files)) already done, $(length(remaining)) remaining.")
    end

    open(outCsv, fileMode) do io
        if fileMode == "w"
            println(io, CSV_HEADER)
            flush(io)
        end

        for (i, f) in enumerate(remaining)
            k = length(done) + i
            path = joinpath(instanceDir, f)
            print("[$k/$(length(files))] $f ... ")
            flush(stdout)

            r = checkInstance(path, rootTimeLimit)

            println(r.exclude ? "EXCLUDE ($(r.reason))" : "keep")
            flush(stdout)

            println(io, csvRow(r))
            flush(io)
        end
    end

    dataLines = collect(eachline(outCsv))[2:end]
    totalExcluded = count(l -> !isempty(l) && split(l, ',')[11] == "true", dataLines)
    println("\nTotal instances checked: $(length(files))")
    println("Excluded: $totalExcluded")
    println("Kept: $(length(files) - totalExcluded)")
    println("Report written to $outCsv")
end

# instance names already in outCsv
function alreadyProcessed(outCsv::String)::Set{String}
    done = Set{String}()
    if isfile(outCsv)
        for (i, line) in enumerate(eachline(outCsv))
            i == 1 && continue   # header
            isempty(line) && continue
            name = split(line, ',')[1]
            push!(done, name)
        end
    end
    return done
end

# Check the taskIndex-th instance and write outDir/task_<taskIndex>.csv.
function runTask(instanceDir::String, outDir::String, rootTimeLimit::Float64, taskIndex::Int)
    files = findInstanceFiles(instanceDir)
    if taskIndex < 1 || taskIndex > length(files)
        error("taskIndex=$taskIndex out of range 1:$(length(files))")
    end
    f = files[taskIndex]
    path = joinpath(instanceDir, f)

    println("[task $taskIndex/$(length(files))] $f ...")
    flush(stdout)

    # untimed warm-up solve, like warmup.jl
    checkInstance(path, rootTimeLimit)

    # free the warm-up model before the second solve
    GC.gc()

    r = checkInstance(path, rootTimeLimit)

    mkpath(outDir)
    outPath = joinpath(outDir, "task_$(taskIndex).csv")
    open(outPath, "w") do io
        println(io, CSV_HEADER)
        println(io, csvRow(r))
    end

    println(r.exclude ? "EXCLUDE ($(r.reason))" : "keep")
    println("Task report written to $outPath")
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) < 1
        error("Usage: julia --project scripts/instance_filter/filter_instances.jl <instance_dir> [out.csv] [rootTimeLimit]\n" *
              "       julia --project scripts/instance_filter/filter_instances.jl <instance_dir> <outDir> <rootTimeLimit> task <taskIndex>")
    end
    instanceDir = ARGS[1]
    outArg = length(ARGS) >= 2 ? ARGS[2] : "filter_report.csv"
    rootTimeLimit = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 300.0
    mode = length(ARGS) >= 4 ? ARGS[4] : "run"

    if mode == "run"
        runAll(instanceDir, outArg, rootTimeLimit)
    elseif mode == "task"
        length(ARGS) >= 5 || error("task mode requires a 5th argument: taskIndex")
        runTask(instanceDir, outArg, rootTimeLimit, parse(Int, ARGS[5]))
    else
        error("Unknown mode: $mode. Choose from run, task")
    end
end