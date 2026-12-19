# Frank-Wolfe setup and call for the projection step of the pump.

# Build the objective function, gradient, and distance function for the Frank-Wolfe projection
function buildFWFunctions(
    norm::Symbol,
    binIdx::Vector{Int},
    gIntIdx::Vector{Int},
    intIdx::Vector{Int},
    xRound::Vector{Float64}
)
    if norm == :manhattan
        return buildManhattanFunctions(binIdx, gIntIdx, intIdx, xRound)
    elseif norm == :euclidean
        return buildEuclideanFunctions(intIdx, xRound)
    else
        error("Unknown norm: $norm. Choose from :euclidean, :manhattan")
    end
end

# l1 distance over the extended space: binaries directly, general integers through one aux variable each
function buildManhattanFunctions(
    binIdx::Vector{Int},
    gIntIdx::Vector{Int},
    intIdx::Vector{Int},
    xRound::Vector{Float64}
)
    ncols = length(xRound)
    nGInt = length(gIntIdx)

    # |x_j - xRound_j| = (1 - 2 * xRound[j]) * x_j + xRound[j] for binaries x_j
    function f(xExt)
        binDist = sum((1.0 - 2.0 * xRound[i]) * xExt[i] + xRound[i] for i in binIdx; init = 0.0)
        gIntDist = sum(xExt[ncols + k] for k in 1:nGInt; init = 0.0)
        return binDist + gIntDist
    end

    function grad!(storage, xExt)
        storage[1:ncols] .= 0.0
        for i in binIdx
            storage[i] = 1.0 - 2.0 * xRound[i]
        end

        for k in 1:nGInt
            storage[ncols + k] = 1.0
        end
        return storage
    end

    dist = (x, y) -> sum(abs(x[i] - y[i]) for i in intIdx; init = 0.0)

    return f, grad!, dist
end

# Half the squared l2 distance over the integer variables
function buildEuclideanFunctions(intIdx::Vector{Int}, xRound::Vector{Float64})
    dist = (x, y) -> 0.5 * sum((x[i] - y[i])^2 for i in intIdx; init = 0.0)
    f = x -> dist(x, xRound)

    function grad!(storage, x)
        storage .= 0.0
        for i in intIdx
            storage[i] = x[i] - xRound[i]
        end
        return storage
    end

    return f, grad!, dist
end

# Adds the objective term to the distance: (1-alpha) * f(x) + alpha * weight * c'x
function buildOFPFunctions(
    f,
    grad!,
    alpha::Float64,
    weight::Float64,
    objCoeffs::Vector{Float64},
    ncols::Int32
)
    function fOFP(x)
        objTerm = 0.0
        # The objective term only covers the original columns, not manhattan's aux variables
        for j in 1:ncols
            objTerm += objCoeffs[j] * x[j]
        end
        return (1 - alpha) * f(x) + alpha * weight * objTerm
    end

    function gradOFP!(storage, x)
        grad!(storage, x)
        storage .*= (1 - alpha)
        for j in 1:ncols
            storage[j] += alpha * weight * objCoeffs[j]
        end
        return storage
    end

    return fOFP, gradOFP!
end

# Callback for runFW: stop a projection early once dual_gap hasn't improved by `minImprovement`.
function stallDetector(
    patience::Int,
    minImprovement::Float64;
    debug::Bool=false
)
    bestGap = Inf
    stallCount = 0
    function detectStall(state, args...)
        if state.dual_gap < bestGap * (1 - minImprovement)
            bestGap = state.dual_gap
            stallCount = 0
        else
            stallCount += 1
        end
        if debug && stallCount == patience
            @printf("    [stall] stopped at t=%d dual_gap=%.4g\n", state.t, state.dual_gap)
        end
        return stallCount < patience
    end
    return detectStall
end

# Call the FrankWolfe.jl function of the chosen variant
function callFWVariant(variant::Symbol, f, grad!, lmo, startPoint; kwargs...)
    if variant == :vanilla
        FrankWolfe.frank_wolfe(f, grad!, lmo, startPoint; kwargs...)
    elseif variant == :away
        FrankWolfe.away_frank_wolfe(f, grad!, lmo, startPoint; kwargs...)
    elseif variant == :blended_pairwise
        FrankWolfe.blended_pairwise_conditional_gradient(f, grad!, lmo, startPoint; kwargs...)
    elseif variant == :blended
        FrankWolfe.blended_conditional_gradient(f, grad!, lmo, startPoint; kwargs...)
    else
        error("Unknown FW variant: $variant. Choose from :vanilla, :away, :blended_pairwise, :blended")
    end
end

# Run one FW projection from x0 or the warm-started active set, within the time and iteration limits
function runFW(
    variant,
    f,
    grad!,
    lmo;
    x0,
    activeSet,
    warmStart,
    ls,
    remainingTime,
    fwMaxIterations,
    callback=nothing
)
    if warmStart && activeSet !== nothing && variant !== :vanilla
        startPoint = activeSet
    else
        startPoint = x0
    end

    callFWVariant(variant, f, grad!, lmo, startPoint,
        max_iteration = fwMaxIterations - 1,
        verbose = false,
        line_search = ls,
        epsilon = DEF_FW_TOLERANCE,
        callback = callback,
        timeout = remainingTime,
        trajectory = true
    )
end
