const DEFAULT_ZERO_THRESHOLD = 1e-12

"""
    SWeightResult

Result returned by [`sweights`](@ref).

# Fields
- `weights`: event-by-component sWeight matrix.
- `covariance`: yield covariance matrix `V`.
- `inverse_covariance`: inverse covariance accumulator `V⁻¹`.
- `yields`: fitted component yields used in the calculation.
- `names`: component names as symbols.
- `total_density`: per-event extended density `Σᵢ Nᵢ Pᵢ(xₙ)`.
- `diagnostics`: closure and numerical diagnostics.
- `solver`: inversion method used for `V⁻¹`.
"""
struct SWeightResult{T}
    weights::Matrix{T}
    covariance::Matrix{T}
    inverse_covariance::Matrix{T}
    yields::Vector{T}
    names::Vector{Symbol}
    total_density::Vector{T}
    diagnostics::NamedTuple
    solver::Symbol
end

function Base.getindex(result::SWeightResult, name::Symbol)
    idx = findfirst(==(name), result.names)
    idx === nothing && throw(KeyError(name))
    return view(result.weights, :, idx)
end

function Base.getindex(result::SWeightResult, name::AbstractString)
    return result[Symbol(name)]
end

function _normalize_names(names, n_components::Integer)
    if names === nothing
        return [Symbol("component", i) for i in 1:n_components]
    end
    length(names) == n_components || throw(ArgumentError("names must have one entry per component"))
    normalized = Symbol.(names)
    length(unique(normalized)) == n_components || throw(ArgumentError("component names must be unique"))
    return normalized
end

function _validate_inputs(yields::AbstractVector, pdf_values::AbstractMatrix)
    n_events, n_components = size(pdf_values)
    length(yields) == n_components || throw(DimensionMismatch("length(yields) must match the number of columns in pdf_values"))
    n_events > 0 || throw(ArgumentError("pdf_values must contain at least one event"))
    n_components > 0 || throw(ArgumentError("pdf_values must contain at least one component"))
    all(isfinite, yields) || throw(ArgumentError("yields must be finite"))
    any(<(0), yields) && throw(ArgumentError("yields must be non-negative"))
    all(isfinite, pdf_values) || throw(ArgumentError("component densities must be finite"))
    any(<(0), pdf_values) && throw(ArgumentError("component densities must be non-negative"))
    return n_events, n_components
end

function _build_v_inverse_and_total(
    yields::AbstractVector{<:Real},
    pdf_values::AbstractMatrix{<:Real};
    zero_threshold::Real = DEFAULT_ZERO_THRESHOLD,
)
    n_events, n_components = _validate_inputs(yields, pdf_values)
    yield_values = Float64.(yields)
    values = Matrix{Float64}(pdf_values)
    total = Vector{Float64}(undef, n_events)
    inverse_covariance = zeros(Float64, n_components, n_components)
    zero_total_events = 0

    @inbounds for event in 1:n_events
        f_total = 0.0
        for component in 1:n_components
            f_total += yield_values[component] * values[event, component]
        end
        total[event] = f_total
        if f_total <= zero_threshold
            zero_total_events += 1
            continue
        end
        inv_f2 = inv(f_total * f_total)
        for i in 1:n_components
            pi = values[event, i]
            for j in i:n_components
                contribution = pi * values[event, j] * inv_f2
                inverse_covariance[i, j] += contribution
                if i != j
                    inverse_covariance[j, i] += contribution
                end
            end
        end
    end
    return inverse_covariance, total, zero_total_events
end

"""
    build_v_inverse(yields, pdf_values; zero_threshold=1e-12)

Build the inverse yield covariance accumulator:

```math
(V^{-1})_{ij} = \\sum_n \\frac{P_i(x_n)P_j(x_n)}
{(\\sum_k N_k P_k(x_n))^2}.
```

`pdf_values` can be either an event-by-component matrix or a vector of tuples.
"""
function build_v_inverse(yields::AbstractVector{<:Real}, pdf_values; zero_threshold::Real = DEFAULT_ZERO_THRESHOLD)
    values = component_matrix(pdf_values)
    inverse_covariance, _, _ = _build_v_inverse_and_total(yields, values; zero_threshold)
    return inverse_covariance
end

function _invert_covariance(inverse_covariance::AbstractMatrix{<:Real}, solver::Symbol, pinv_rtol::Real)
    solver in (:auto, :cholesky, :inv, :pinv) || throw(ArgumentError("solver must be :auto, :cholesky, :inv, or :pinv"))

    if solver in (:auto, :cholesky)
        try
            factor = cholesky(Symmetric(inverse_covariance); check = true)
            return Matrix(inv(factor)), :cholesky
        catch err
            solver === :cholesky && rethrow(err)
        end
    end

    if solver in (:auto, :inv)
        try
            return inv(Matrix(inverse_covariance)), :inv
        catch err
            solver === :inv && rethrow(err)
        end
    end

    return pinv(Matrix(inverse_covariance); rtol = pinv_rtol), :pinv
end

function _score_sums(pdf_values::AbstractMatrix{<:Real}, total_density::AbstractVector{<:Real}, zero_threshold::Real)
    n_events, n_components = size(pdf_values)
    scores = zeros(Float64, n_components)
    @inbounds for event in 1:n_events
        total_density[event] <= zero_threshold && continue
        inv_total = inv(total_density[event])
        for component in 1:n_components
            scores[component] += pdf_values[event, component] * inv_total
        end
    end
    return scores
end

function _condition_number(matrix::AbstractMatrix)
    try
        return cond(matrix)
    catch
        return Inf
    end
end

function _diagnostics(
    weights::AbstractMatrix,
    yields::AbstractVector,
    pdf_values::AbstractMatrix,
    total_density::AbstractVector,
    inverse_covariance::AbstractMatrix,
    zero_total_events::Integer,
    zero_threshold::Real,
)
    yield_sums = vec(sum(weights; dims = 1))
    yield_residuals = yield_sums .- yields
    event_sums = vec(sum(weights; dims = 2))
    active = total_density .> zero_threshold
    event_sum_residuals = event_sums[active] .- 1
    score_sums = _score_sums(pdf_values, total_density, zero_threshold)
    return (;
        yield_sums,
        yield_residuals,
        maximum_abs_yield_residual = isempty(yield_residuals) ? 0.0 : maximum(abs, yield_residuals),
        event_sum_minimum = any(active) ? minimum(event_sums[active]) : NaN,
        event_sum_maximum = any(active) ? maximum(event_sums[active]) : NaN,
        maximum_abs_event_sum_residual = isempty(event_sum_residuals) ? 0.0 : maximum(abs, event_sum_residuals),
        score_sums,
        score_residuals = score_sums .- 1,
        maximum_abs_score_residual = isempty(score_sums) ? 0.0 : maximum(abs, score_sums .- 1),
        zero_total_events,
        condition_number = _condition_number(inverse_covariance),
    )
end

"""
    sweights(yields, pdf_values; names=nothing, solver=:auto, zero_threshold=1e-12)

Compute event-by-event sWeights for an extended mixture model.

`yields[i]` is the fitted yield `Nᵢ` of component `i`. `pdf_values[n, i]`
is the normalized component density `Pᵢ(xₙ)` for event `n`, without the yield
factor. The event variables can be one-, two-, or N-dimensional; only the
evaluated component densities enter the calculation.

The returned [`SWeightResult`](@ref) contains the weight matrix, covariance
matrix, input yields, component names, and diagnostics.

# Keywords
- `names`: optional component names, used for `result[:name]` lookup.
- `solver`: `:auto`, `:cholesky`, `:inv`, or `:pinv`.
- `pinv_rtol`: relative tolerance passed to `pinv` when needed.
- `zero_threshold`: events with total density below this value receive zero
  weights and are counted in diagnostics.
- `on_zero_total`: `:skip` or `:error`.
"""
function sweights(
    yields::AbstractVector{<:Real},
    pdf_values;
    names = nothing,
    solver::Symbol = :auto,
    pinv_rtol::Real = sqrt(eps(Float64)),
    zero_threshold::Real = DEFAULT_ZERO_THRESHOLD,
    on_zero_total::Symbol = :skip,
)
    on_zero_total in (:skip, :error) || throw(ArgumentError("on_zero_total must be :skip or :error"))
    values = component_matrix(pdf_values)
    n_events, n_components = _validate_inputs(yields, values)
    component_names = _normalize_names(names, n_components)
    yield_values = Float64.(yields)

    inverse_covariance, total_density, zero_total_events =
        _build_v_inverse_and_total(yield_values, values; zero_threshold)
    if zero_total_events > 0 && on_zero_total === :error
        throw(ArgumentError("$zero_total_events events have total density <= zero_threshold"))
    end

    covariance, used_solver = _invert_covariance(inverse_covariance, solver, pinv_rtol)
    covariance .= (covariance .+ transpose(covariance)) ./ 2

    weights = zeros(Float64, n_events, n_components)
    @inbounds for event in 1:n_events
        total_density[event] <= zero_threshold && continue
        inv_total = inv(total_density[event])
        for component in 1:n_components
            accumulator = 0.0
            for j in 1:n_components
                accumulator += covariance[component, j] * values[event, j]
            end
            weights[event, component] = accumulator * inv_total
        end
    end

    diagnostics = _diagnostics(
        weights,
        yield_values,
        values,
        total_density,
        inverse_covariance,
        zero_total_events,
        zero_threshold,
    )

    return SWeightResult(
        weights,
        covariance,
        inverse_covariance,
        yield_values,
        component_names,
        total_density,
        diagnostics,
        used_solver,
    )
end

"""
    sweights(yields, pdfs, observations; kwargs...)

Evaluate `pdfs` on `observations` with [`component_matrix`](@ref), then compute
sWeights. This is a convenience wrapper around `sweights(yields, pdf_values)`.
"""
function sweights(yields::AbstractVector{<:Real}, pdfs::Union{Tuple, AbstractVector}, observations; kwargs...)
    return sweights(yields, component_matrix(pdfs, observations); kwargs...)
end

const compute_sweights = sweights

"""
    sweight_diagnostics(result)

Return closure and numerical diagnostics from an [`SWeightResult`](@ref).
"""
sweight_diagnostics(result::SWeightResult) = result.diagnostics

"""
    validate_sweights(result; rtol=1e-6, atol=1e-6, check_event_sums=false, check_scores=false)

Check sWeight closure diagnostics. Yield closure and the maximum-likelihood
score sum rule are expected to hold when the supplied yields are the fitted
extended-ML yields for the supplied fixed shapes.
"""
function validate_sweights(
    result::SWeightResult;
    rtol::Real = 1e-6,
    atol::Real = 1e-6,
    check_event_sums::Bool = false,
    check_scores::Bool = false,
)
    yield_ok = all(isapprox.(result.diagnostics.yield_sums, result.yields; rtol, atol))
    event_ok = !check_event_sums ||
        result.diagnostics.maximum_abs_event_sum_residual <= atol + rtol
    score_ok = !check_scores ||
        result.diagnostics.maximum_abs_score_residual <= atol + rtol
    return yield_ok && event_ok && score_ok
end
