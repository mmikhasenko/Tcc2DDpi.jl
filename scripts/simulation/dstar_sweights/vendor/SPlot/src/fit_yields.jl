"""
    YieldFitResult

Result returned by [`fit_yields`](@ref) for a fixed-shape extended likelihood
fit of component yields.
"""
struct YieldFitResult{T}
    yields::Vector{T}
    converged::Bool
    iterations::Int
    objective::T
    gradient::Vector{T}
end

function _yield_objective(yields::AbstractVector, pdf_values::AbstractMatrix, zero_threshold::Real)
    any(v -> !isfinite(v) || v < 0, yields) && return Inf
    value = sum(yields)
    @inbounds for event in axes(pdf_values, 1)
        total = 0.0
        for component in axes(pdf_values, 2)
            total += yields[component] * pdf_values[event, component]
        end
        (!isfinite(total) || total <= zero_threshold) && return Inf
        value -= log(total)
    end
    return value
end

function _yield_gradient_hessian(yields::AbstractVector, pdf_values::AbstractMatrix, zero_threshold::Real)
    n_components = size(pdf_values, 2)
    gradient = ones(Float64, n_components)
    hessian = zeros(Float64, n_components, n_components)
    @inbounds for event in axes(pdf_values, 1)
        total = 0.0
        for component in 1:n_components
            total += yields[component] * pdf_values[event, component]
        end
        denominator = max(total, zero_threshold)
        inv_denominator = inv(denominator)
        inv_denominator2 = inv_denominator * inv_denominator
        for i in 1:n_components
            pi = pdf_values[event, i]
            gradient[i] -= pi * inv_denominator
            for j in i:n_components
                contribution = pi * pdf_values[event, j] * inv_denominator2
                hessian[i, j] += contribution
                if i != j
                    hessian[j, i] += contribution
                end
            end
        end
    end
    return gradient, hessian
end

"""
    fit_yields(pdf_values; initial=nothing, max_iterations=100, tolerance=1e-8)

Fit only the component yields of an extended mixture model with fixed component
PDF values. This is useful for tests, toys, and for refining yields before
computing sWeights when the shape parameters are already fixed.

The minimized objective is:

```math
\\sum_i N_i - \\sum_n \\log\\left(\\sum_i N_i P_i(x_n)\\right).
```

For a full physics analysis, this should not replace the nominal mass fit. Use
the nominal fitted yields whenever shape and yield parameters were fitted
together.
"""
function fit_yields(
    pdf_values;
    initial = nothing,
    max_iterations::Integer = 100,
    tolerance::Real = 1e-8,
    zero_threshold::Real = DEFAULT_ZERO_THRESHOLD,
    pinv_rtol::Real = sqrt(eps(Float64)),
)
    values = component_matrix(pdf_values)
    n_events, n_components = size(values)
    n_events > 0 || throw(ArgumentError("pdf_values must contain at least one event"))
    n_components > 0 || throw(ArgumentError("pdf_values must contain at least one component"))
    all(isfinite, values) || throw(ArgumentError("component densities must be finite"))
    any(<(0), values) && throw(ArgumentError("component densities must be non-negative"))

    yields = if initial === nothing
        fill(n_events / n_components, n_components)
    else
        length(initial) == n_components || throw(DimensionMismatch("initial must have one entry per component"))
        Float64.(initial)
    end
    any(v -> !isfinite(v) || v <= 0, yields) && throw(ArgumentError("initial yields must be positive and finite"))

    objective = _yield_objective(yields, values, zero_threshold)
    gradient = fill(Inf, n_components)
    converged = false
    iterations = 0

    for iteration in 1:max_iterations
        iterations = iteration
        gradient, hessian = _yield_gradient_hessian(yields, values, zero_threshold)
        if maximum(abs, gradient) <= tolerance
            converged = true
            break
        end

        step = pinv(hessian; rtol = pinv_rtol) * gradient
        accepted = false
        for scale in (1.0, 0.5, 0.25, 0.1, 0.05, 0.01, 0.001)
            candidate = yields .- scale .* step
            candidate_objective = _yield_objective(candidate, values, zero_threshold)
            if isfinite(candidate_objective) && candidate_objective < objective
                yields = candidate
                objective = candidate_objective
                accepted = true
                break
            end
        end
        accepted || break
    end

    gradient, _ = _yield_gradient_hessian(yields, values, zero_threshold)
    converged = converged || maximum(abs, gradient) <= tolerance
    objective = _yield_objective(yields, values, zero_threshold)
    return YieldFitResult(yields, converged, iterations, objective, gradient)
end
