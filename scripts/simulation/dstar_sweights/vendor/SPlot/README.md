# SPlot.jl

Small Julia implementation of event-level sWeights for extended mixture models.

The package core has no plotting, table, fitting-framework, or HEP-model
dependencies. It only needs `LinearAlgebra`. Analyses are expected to fit their
own mass/control-variable model, evaluate normalized component densities for
each event, and pass those numbers to `SPlot.sweights`.

## Why This Package Exists

This package contains the generic numerical part of event-level sWeight
calculation and makes the same calculation work for 1D, 2D, 3D, or ND control
variables.

Dimensionality does not appear in the core formula. Once every component PDF has
been evaluated for every event, the calculation is always matrix-shaped:

```julia
pdf_values[event, component] = P_component(x_event)
```

## Quick Start

```julia
using SPlot

normal_pdf(x, μ, σ) = exp(-0.5 * ((x - μ) / σ)^2) / (σ * sqrt(2π))

x = [-1.0, 0.1, 0.3, 2.7, 3.2, 4.0]
pdf_values = component_matrix(
    (x -> normal_pdf(x, 0.0, 1.0),
     x -> normal_pdf(x, 3.0, 1.2)),
    x,
)

yields = [3.0, 3.0]
result = sweights(yields, pdf_values; names = [:signal, :background])

signal_weights = result[:signal]
background_weights = result[:background]
covariance = result.covariance
```

For real analyses, `yields` should come from the extended maximum-likelihood fit
of the control-variable model. If the shapes are already fixed and only yields
need to be refined, `fit_yields(pdf_values)` provides a small fixed-shape yield
fit.

## 2D, 3D, and ND Inputs

Use a tuple of coordinate vectors when component functions naturally take
multiple scalar arguments:

```julia
pdfs = (
    (m1, m2, m3) -> signal1(m1) * signal2(m2) * signal3(m3),
    (m1, m2, m3) -> background1(m1) * background2(m2) * background3(m3),
)

result = sweights(yields, pdfs, (m1_values, m2_values, m3_values))
```

Or build the component-density matrix yourself in analysis code:

```julia
pdf_values = zeros(length(events), length(components))
for event in eachindex(events), component in eachindex(components)
    pdf_values[event, component] = evaluate_component(component, events[event])
end

result = sweights(yields, pdf_values; names = component_names)
```

This is the recommended migration path for X2VV: keep `φφ`, `J/ψJ/ψ`, and
`c\bar{c}` model definitions in X2VV, but replace the duplicated sWeight
linear algebra with `SPlot.sweights`.

## Formula

For fitted yields `Nᵢ` and normalized component densities `Pᵢ(xₙ)`, define:

```math
F(x_n) = \sum_k N_k P_k(x_n)
```

The inverse yield covariance accumulator is:

```math
(V^{-1})_{ij} =
\sum_n \frac{P_i(x_n)P_j(x_n)}{F(x_n)^2}.
```

The sWeight for component `i` and event `n` is:

```math
w_i(x_n) =
\frac{\sum_j V_{ij}P_j(x_n)}{F(x_n)}.
```

When the yields satisfy the extended-ML score equations for the supplied
component densities, the diagnostic closure checks should hold:

```julia
sum(result.weights[:, i]) ≈ result.yields[i]
sum(result.weights[n, :]) ≈ 1
```

## Diagnostics

```julia
d = sweight_diagnostics(result)

d.yield_sums
d.yield_residuals
d.score_sums
d.zero_total_events
d.condition_number
```

`validate_sweights(result)` checks yield closure. Use
`check_scores=true` when the yields should satisfy the fixed-shape extended-ML
score rule.

## Important Assumption

sWeights unfold a target variable only when that target variable is independent
of the discriminating/control variables within each component. The package
computes the weights; validating that physics assumption remains analysis work.
