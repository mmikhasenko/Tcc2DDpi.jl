# Historical calculations

For the nominal pole, scattering length and effective range, use
[S-413](../S-413-nominal-ere.jl) and its [derivation](../S-413-nominal-ere.md).
[S-414](../S-414-check-ere-grid.jl) checks the interpolation error.
Neither script requires an archive run.

The scripts below preserve earlier methods and paper-specific analyses.
Some depend on older APIs or an interactive session. Running them can overwrite
historical files in [results/nominal](../../results/nominal/).

## Published analyses and their consumers

| Calculation | Purpose and downstream use |
| --- | --- |
| [S-002](S-002-effectiverange.jl) | Real-threshold matching and [range limits](../../results/nominal/effective_range.json). [S-003](../S-003-plotinverseamplitude.jl) plots the [inverse amplitude](../../results/nominal/inverse_amplitude.json). |
| [S-007](S-007-polesearch.jl) | Scan the subtraction point to propagate uncertainties. [S-009](../S-009-plotcomplexplane.jl) uses the [pole scan](../../results/nominal/pole_default.json) and [width variations](../../results/nominal/pole_interpolation_stat_syst.json). The [pole regression](../../test/runtests.jl) retains the published reference. |
| [S-400](S-400-effectiverangecauchy.jl) | Compare models using energy-plane Cauchy integrals. [S-401](../S-401-plotcompositeness.jl) reads the [parameter table](../../results/nominal/effective-range-table.json) for compositeness. |

S-413 computes the central pole directly and expands in complex momentum.
It does not reproduce the uncertainty scans or the comparison across models.

## Earlier expansion studies

- [S-402](S-402-effective_range_with_fit.jl) fits the threshold parameters and normalization.
  [S-407](S-407-fit-intervals.jl) varies the fit interval.
- [S-404](S-404-effective_range_cusps_in_R.jl) studies cusps as the integration radius changes.
  [S-405](S-405-validate-effrange-expansion.jl) compares expansions with the models defined in S-400.
- [S-409](S-409-higher-term-expansion.jl) extracts higher coefficients.
  [S-410](S-410-k-polynomial.jl) explores momentum-dependent normalization.
  [S-411](S-411-logsqrt_toy_model.jl) tests the expansion on a logarithmic toy model.
- The two S-412 scripts study [extrapolation of the nominal model](S-412-extrapolation_of_default_model.jl)
  and [grid spacing](S-412-impact_of_estep.jl).

The [unfinished drafts](unfinished/) include exploratory integration, helicity,
interference and alternative model calculations.
