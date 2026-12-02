# Migration Notes

## From X2VV

X2VV already has the right separation in several places:

- compute normalized component PDFs for each event,
- collect fitted yields,
- call a generic sWeight routine.

The new package should replace only the last step.

Old pattern:

```julia
cache = Vector{NTuple{4, Float64}}(...)
sw = SWeightsInternal.compute_sweights(yields, cache)
weights = sw.weights
```

New pattern:

```julia
using SPlot

cache = Vector{NTuple{4, Float64}}(...)
sw = compute_sweights(yields, cache; names = [:phiphi, :phi1kk2, :kk1phi2, :kkkk])
weights = sw.weights
covariance = sw.covariance
```

For the 3D X2VV model, keep all charmonium and `φφ` PDF construction in X2VV.
Build an `n_events x n_yields` matrix and pass it to `sweights`.

## What Should Not Move

Keep these outside `SPlot.jl`:

- plotting,
- ROOT or CSV IO,
- DataFrames schemas,
- particle-specific mass models,
- X2VV analysis pipelines,
- angular-fit utilities.

`SPlot.jl` should remain the small package that receives component densities and
returns weights plus diagnostics.
