# API Reference

## Core

```julia
sweights(yields, pdf_values; names=nothing, solver=:auto)
```

Compute sWeights from fitted component yields and an event-by-component matrix
of normalized component densities.

```julia
sweights(yields, pdfs, observations; kwargs...)
```

Evaluate component functions with `component_matrix`, then call the matrix API.

```julia
compute_sweights(...)
```

Alias for `sweights`. This is provided to ease migration from X2VV-style code.

```julia
build_v_inverse(yields, pdf_values)
```

Return the `V⁻¹` accumulator matrix.

## Input Adapters

```julia
component_matrix(pdf_values::AbstractMatrix)
component_matrix(cache::AbstractVector{<:Tuple})
component_matrix(pdfs, x::AbstractVector)
component_matrix(pdfs, xs::Tuple)
component_matrix(pdfs, x::AbstractMatrix; event_axis=:rows)
```

All adapters return a `Matrix{Float64}` with rows as events and columns as
components.

## Results

`sweights` returns `SWeightResult`:

```julia
result.weights
result.covariance
result.inverse_covariance
result.yields
result.names
result.total_density
result.diagnostics
result.solver
```

Named component lookup:

```julia
result[:signal]
result["signal"]
```

## Yield-Only Fit

```julia
fit_yields(pdf_values; initial=nothing, max_iterations=100, tolerance=1e-8)
```

Fit only yields with fixed component densities. This is useful for toys and
fixed-shape refinement. It should not replace the nominal analysis fit when
shape and yield parameters are fitted together.

## Diagnostics

```julia
sweight_diagnostics(result)
validate_sweights(result; rtol=1e-6, atol=1e-6,
                  check_event_sums=false, check_scores=false)
```

Closure is expected when the supplied yields are the fitted extended-ML yields
for the supplied component densities.
