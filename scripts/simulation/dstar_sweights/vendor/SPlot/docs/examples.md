# Examples

## One-Dimensional Toy

```julia
using SPlot

normal_pdf(x, μ, σ) = exp(-0.5 * ((x - μ) / σ)^2) / (σ * sqrt(2π))

x = vcat(randn(1000), 3 .+ 1.5 .* randn(1000))
pdf_values = component_matrix(
    (x -> normal_pdf(x, 0, 1),
     x -> normal_pdf(x, 3, 1.5)),
    x,
)

fit = fit_yields(pdf_values)
result = sweights(fit.yields, pdf_values; names = [:signal, :background])

@show sum(result[:signal])
@show result.yields[1]
```

## Three-Dimensional Toy

```julia
pdfs = (
    (x, y, z) -> Sx(x) * Sy(y) * Sz(z),
    (x, y, z) -> Bx(x) * By(y) * Bz(z),
)

result = sweights([N_signal, N_background], pdfs, (x_values, y_values, z_values))
```

## Precomputed Components

This is the most explicit and usually the best analysis interface:

```julia
pdf_values = Matrix{Float64}(undef, nrow(data), length(component_names))

for event in 1:nrow(data)
    pdf_values[event, 1] = P_signal(data.m1[event], data.m2[event])
    pdf_values[event, 2] = P_mixed(data.m1[event], data.m2[event])
    pdf_values[event, 3] = P_background(data.m1[event], data.m2[event])
end

result = sweights(yields, pdf_values; names = component_names)
```
