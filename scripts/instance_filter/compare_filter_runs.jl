# Compare repeated filter runs per instance: root time, time-limit hits, root LP iterations.
# Each run is a task folder from filter_array.sh or a merged CSV.
# Writes <outDir>/run<k>.csv for each folder and <outDir>/aggregated.csv.
# Usage: julia --project scripts/instance_filter/compare_filter_runs.jl <outDir> <run1> <run2> ...

struct Row
    nVars::String
    nBin::String
    nInt::String
    nCont::String
    status::String
    rootTime::Float64
    nRootLPIters::Int
end

# Data lines of one run: the merged CSV itself, or the second line of every task file in the folder.
function runLines(path::String)::Vector{String}
    isdir(path) || return collect(eachline(path))[2:end]
    taskFiles = filter(f -> startswith(f, "task_") && endswith(f, ".csv"), readdir(path))
    isempty(taskFiles) && error("No task_*.csv files found in $path")
    sort!(taskFiles, by = f -> parse(Int, f[6:end-4]))
    header = first(eachline(joinpath(path, taskFiles[1])))
    rows = [collect(eachline(joinpath(path, f)))[2] for f in taskFiles]
    return vcat([header], rows)
end

function readRun(path::String, mergedCsv::Union{String,Nothing})::Dict{String, Row}
    lines = runLines(path)
    if isdir(path)
        write(mergedCsv, join(lines, "\n") * "\n")
        println("Merged $(length(lines) - 1) task rows of $path -> $mergedCsv")
        lines = lines[2:end]
    end
    rows = Dict{String, Row}()
    for line in lines
        isempty(line) && continue
        parts = split(line, ',')
        rows[parts[1]] = Row(parts[2], parts[3], parts[4], parts[5], parts[6], parse(Float64, parts[7]), parse(Int, parts[8]))
    end
    return rows
end

function main()
    length(ARGS) >= 3 || error("Usage: julia --project scripts/instance_filter/compare_filter_runs.jl <outDir> <run1> <run2> ...")

    outDir = ARGS[1]
    runPaths = ARGS[2:end]
    n = length(runPaths)
    mkpath(outDir)

    reports = [readRun(p, joinpath(outDir, "run$k.csv")) for (k, p) in enumerate(runPaths)]

    allNames = sort(collect(keys(reports[1])))
    for r in reports[2:end]
        allNames == sort(collect(keys(r))) || @warn "Instance sets differ between runs, some names may be missing in the output"
    end

    outCsv = joinpath(outDir, "aggregated.csv")
    open(outCsv, "w") do io
        header = "name,nBin,nInt,nCont," *
                  join(["rootTime_run$k" for k in 1:n], ",") *
                  ",mean,min,max,nTimelimit," *
                  join(["iters_run$k" for k in 1:n], ",") *
                  ",itersMatch"
        println(io, header)

        for name in allNames
            times = Float64[]
            statuses = String[]
            iters = Union{Int,Missing}[]
            nBin = nInt = nCont = "?"
            for r in reports
                if haskey(r, name)
                    row = r[name]
                    push!(times, row.rootTime)
                    push!(statuses, row.status)
                    push!(iters, row.nRootLPIters)
                    nBin, nInt, nCont = row.nBin, row.nInt, row.nCont
                else
                    push!(times, NaN)
                    push!(statuses, "missing")
                    push!(iters, missing)
                end
            end

            validTimes = filter(!isnan, times)
            meanT = isempty(validTimes) ? NaN : sum(validTimes) / length(validTimes)
            minT = isempty(validTimes) ? NaN : minimum(validTimes)
            maxT = isempty(validTimes) ? NaN : maximum(validTimes)
            nTimelimit = count(==("timelimit"), statuses)

            validIters = collect(skipmissing(iters))
            itersMatch = length(unique(validIters)) <= 1

            timesStr = join([isnan(t) ? "NA" : string(round(t, digits=3)) for t in times], ",")
            itersStr = join([ismissing(v) ? "NA" : string(v) for v in iters], ",")
            println(io, "$name,$nBin,$nInt,$nCont,$timesStr,$(round(meanT,digits=3)),$(round(minT,digits=3)),$(round(maxT,digits=3)),$nTimelimit,$itersStr,$itersMatch")
        end
    end

    println("Compared $n runs across $(length(allNames)) instances -> $outCsv")
end

main()
