# Historical calculations

For the nominal pole, scattering length and effective range, use
[S-413](../S-413-nominal-ere.jl) and its [derivation](../S-413-nominal-ere.md).
[S-414](../S-414-check-ere-grid.jl) checks the interpolation error.
Neither script requires an archive run.

The scripts below preserve earlier methods and paper-specific analyses.
Some depend on older APIs or an interactive session. Running them can overwrite
historical files in [results/nominal](../../results/nominal/).

## Earlier expansion studies

- [S-402](S-402-effective_range_with_fit.jl) fits the threshold parameters and normalization.
  [S-407](../S-407-fit-intervals.jl) now solves the linear least-squares problem over several intervals.
- [S-404](S-404-effective_range_cusps_in_R.jl) studies cusps as the integration radius changes.
  [S-414](../S-414-check-ere-grid.jl) quantifies the effect of interpolation on the nominal expansion.
- [S-409](S-409-higher-term-expansion.jl) extracts higher coefficients.
  [S-410](S-410-k-polynomial.jl) explores momentum-dependent normalization.
  [S-411](S-411-logsqrt_toy_model.jl) tests the expansion on a logarithmic toy model.
- The two S-412 scripts study [extrapolation of the nominal model](S-412-extrapolation_of_default_model.jl)
  and [grid spacing](S-412-impact_of_estep.jl).

The [unfinished drafts](unfinished/) include exploratory integration, helicity,
interference and alternative model calculations.
