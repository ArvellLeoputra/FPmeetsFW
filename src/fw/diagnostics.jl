# Debug-only count of the vertices that make up the FW point, switched on with FPFW_ASDIAG=1.
# fpfw.jl prints them as one [asdiag] line per FW call.

activeSetStatsEnabled() = get(ENV, "FPFW_ASDIAG", "0") == "1"

# Vertices with a weight above this count towards the active set size
const MIN_VERTEX_WEIGHT = 1e-6

# Vanilla keeps no active set, so its vertex weights are tracked here, across calls
const VANILLA_VERTEX_WEIGHTS = Dict{UInt64, Float64}()

mutable struct ActiveSetStats
    removed::Int   # vertices removed from the active set
    lastSize::Int  # active set size after the previous step
end

# Key for a vertex in VANILLA_VERTEX_WEIGHTS, rounded so that tiny numerical differences give the same key
vertexKey(v) = hash(round.(Vector{Float64}(v); digits=8))

# Wraps the inner callback, e.g. stall detection, and updates the statistics after each FW step.
function activeSetTracker(inner, variant::Symbol, stats::ActiveSetStats)
    function trackActiveSet(state, args...)
        cont = inner === nothing ? true : inner(state, args...)
        st = state.step_type

        if st == FrankWolfe.ST_LAST || st == FrankWolfe.ST_POSTPROCESS
            return cont
        end

        if variant == :vanilla
            # vanilla applies the step after the callback, and not at all if it returns false
            gamma = Float64(state.gamma)
            if cont && gamma > 0
                for k in keys(VANILLA_VERTEX_WEIGHTS)
                    VANILLA_VERTEX_WEIGHTS[k] *= (1 - gamma)
                end
                key = vertexKey(state.v)
                VANILLA_VERTEX_WEIGHTS[key] = get(VANILLA_VERTEX_WEIGHTS, key, 0.0) + gamma
                n = length(VANILLA_VERTEX_WEIGHTS)
                # remove vertices with weight practically 0
                filter!(p -> p.second > 1e-12, VANILLA_VERTEX_WEIGHTS)
                stats.removed += n - length(VANILLA_VERTEX_WEIGHTS)
            end
        else
            n = length(args[1])
            if n < stats.lastSize
                stats.removed += stats.lastSize - n
            end
            stats.lastSize = n
        end
        return cont
    end
    return trackActiveSet
end
