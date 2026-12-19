# Line searches for FW, including SafeAdaptive, a guarded version of FrankWolfe.Adaptive
# that avoids NaN steps and endless backtracking.

# Own type, so FrankWolfe.jl calls the perform_line_search below instead of Adaptive's.
struct SafeAdaptive{LS<:FrankWolfe.Adaptive} <: FrankWolfe.LineSearchMethod
    inner::LS
end

FrankWolfe.build_linesearch_workspace(ls::SafeAdaptive, x, gradient) =
    FrankWolfe.build_linesearch_workspace(ls.inner, x, gradient)

function FrankWolfe.perform_line_search(
    ls::SafeAdaptive,
    t,
    f,
    grad!,
    gradient,
    x,
    d,
    gamma_max,
    storage::FrankWolfe.AdaptiveWorkspace,
    memory_mode::FrankWolfe.MemoryEmphasis;
    should_upgrade::Val=Val{false}(),
)
    inner = ls.inner

    # up to fix 1, same as Adaptive in FrankWolfe.jl, linesearch.jl
    if norm(d) ≤ length(d) * eps(float(real(eltype(d))))
        if should_upgrade isa Val{true}
            return big(zero(promote_type(eltype(d), eltype(gradient))))
        else
            return zero(promote_type(eltype(d), eltype(gradient)))
        end
    end

    x_storage = storage.x
    if !isfinite(inner.L_est)
        epsilon_step = min(1e-3, gamma_max)
        gradient_stepsize_estimation = storage.gradient_storage
        x_storage = FrankWolfe.muladd_memory_mode(memory_mode, x_storage, x, epsilon_step, d)
        grad!(gradient_stepsize_estimation, x_storage)
        inner.L_est = norm(gradient - gradient_stepsize_estimation) / (epsilon_step * norm(d))
    end

    # ---- fix 1: replace a smoothness estimate of 0, NaN or Inf by 1 ----
    if inner.L_est == 0 || !isfinite(inner.L_est)
        inner.L_est = 1.0
    end

    gamma = FrankWolfe.perform_line_search(
        inner,
        t,
        f,
        grad!,
        gradient,
        x,
        d,
        gamma_max,
        storage,
        memory_mode;
        should_upgrade=should_upgrade
    )

    # ---- fix 2: if the step is still NaN, do not move and estimate again in the next call ----
    if isnan(gamma)
        inner.L_est = Inf
        return zero(gamma)
    end
    return gamma
end

Base.print(io::IO, ::SafeAdaptive) = print(io, "SafeAdaptive")

# Build the line search for the configured step size
function buildLineSearch(fwStepSize::Symbol, fixedStepSize::Float64=1.0)
    if fwStepSize == :unitary
        FrankWolfe.FixedStep(1.0)
    elseif fwStepSize == :fixed
        FrankWolfe.FixedStep(fixedStepSize)
    elseif fwStepSize == :agnostic
        FrankWolfe.Agnostic()
    elseif fwStepSize == :backtracking
        FrankWolfe.Backtracking()
    elseif fwStepSize == :secant
        FrankWolfe.Secant()
    elseif fwStepSize == :adaptive
        # Adaptive with guards against 0 or NaN
        SafeAdaptive(FrankWolfe.Adaptive())
    else
        error("Unknown line search: $fwStepSize. Choose from :unitary, :fixed, :agnostic, :backtracking, :secant, :adaptive")
    end
end
