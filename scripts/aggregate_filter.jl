# Combines N repeated run<k>.csv files from merge_single.sh (same instances, run
# independently on the cluster N times) into one comparison table per instance, to see how much
# rootTime varies run-to-run before deciding on a final keep/exclude threshold.
#
# This does NOT make the final keep/exclude call itself -- it just lays out the raw
# numbers (all N rootTimes, mean, min, max, how many hit the 300s timelimit, all N
# root LP iteration counts, and whether those iteration counts agree across runs)
# so that decision can be made deliberately afterward. itersMatch=false pinpoints
# instances where repeats did genuinely different work, not just took different wall
# time -- worth a closer look before trusting the timing alone.
#
# Usage:
#   julia --project scripts/aggregate_filter.jl <outCsv> <run1.csv> <run2.csv> ... <runN.csv>
#
# Example:
#   julia --project scripts/aggregate_filter.jl ../compResult/filtering/exclusive/aggregated.csv \
#       ../compResult/filtering/exclusive/run1.csv ../compResult/filtering/exclusive/run2.csv \
#       ../compResult/filtering/exclusive/run3.csv

struct Row
    nVars::String
    nBin::String
    nInt::String
    nCont::String
    status::String
    rootTime::Float64
    nRootLPIters::Int
end

function readReport(path::String)::Dict{String, Row}
    rows = Dict{String, Row}()
    for (i, line) in enumerate(eachline(path))
        i == 1 && continue   # header
        isempty(line) && continue
        parts = split(line, ',')
        name = parts[1]
        rows[name] = Row(parts[2], parts[3], parts[4], parts[5], parts[6], parse(Float64, parts[7]), parse(Int, parts[8]))
    end
    return rows
end

function main()
    length(ARGS) >= 3 || error("Usage: julia --project scripts/aggregate_filter.jl <outCsv> <run1.csv> <run2.csv> ...")

    outCsv = ARGS[1]
    runPaths = ARGS[2:end]
    n = length(runPaths)

    reports = [readReport(p) for p in runPaths]

    allNames = sort(collect(keys(reports[1])))
    for r in reports[2:end]
        allNames == sort(collect(keys(r))) || @warn "Instance sets differ between run reports -- some names may be missing in the output"
    end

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

    println("Aggregated $n run reports across $(length(allNames)) instances -> $outCsv")
end

main()
