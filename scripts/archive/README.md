# Historical calculations

For the nominal pole, scattering length and effective range, use
[S-413](../S-413-nominal-ere.jl) and its [derivation](../S-413-nominal-ere.md).
[S-414](../S-414-check-ere-grid.jl) checks the interpolation error.
Neither script requires an archive run.

The scripts below preserve earlier methods and paper-specific analyses.
Some depend on older APIs or an interactive session. Running them can overwrite
files in [the results archive](../../results/archive/nominal/).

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

## Saved outputs

[Archived results](../../results/archive/) and [figures](../../plots/archive/)
retain the versions that preceded the current Julia calculations.
The active scripts write to [results/nominal](../../results/nominal/) and
[plots](../../plots/). The [pole regression](../../test/runtests.jl) reads
the archived reference so running S-007 cannot change the comparison.

| Study | Saved files |
| --- | --- |
| Real-threshold matching | [Parameters](../../results/archive/nominal/effective_range.json), [inverse amplitude](../../results/archive/nominal/inverse_amplitude.json) |
| Subtraction-point scan | [Published pole](../../results/archive/nominal/pole_default.json), [width variations](../../results/archive/nominal/pole_interpolation_stat_syst.json) |
| Energy-contour comparison | [Model table](../../results/archive/nominal/effective-range-table.json), [higher terms](../../results/archive/nominal/higher-term-table.json) |
| Real-energy fits | [Iterative fit](../../results/archive/nominal/fit-effective-range-default-model-intervals.json) |
| Interpolation studies | [Extrapolation](../../results/archive/nominal/effective-range-extrapolation.json) and radius scans in the [nominal archive](../../results/archive/nominal/) |
| Earlier cache formats | [X model](../../results/archive/nominal/X_model.json), [Dstar_p3](../../results/archive/Dstar_p3/) |

## Publications and analysis notes

- [EP News on the complex-plane analysis](https://ep-news.web.cern.ch/content/lhcb-discovers-double-charm-tetraquark)

- [LHCb analysis note (internal)](https://twiki.cern.ch/twiki/bin/viewauth/LHCbPhysics/X2DDstar)
- [LHCb-PAPER-2021-032](https://lhcbproject.web.cern.ch/Publications/LHCbProjectPublic/LHCb-PAPER-2021-032.html) and [Nature Physics article](https://www.nature.com/articles/s41567-022-01614-y)
- [LHCb-PAPER-2021-031](https://lhcbproject.web.cern.ch/Publications/LHCbProjectPublic/LHCb-PAPER-2021-031.html) and [Nature Communications article](https://www.nature.com/articles/s41467-022-30206-w)
- [Accurate computation of the effective-range parameters](https://arxiv.org/abs/2203.04622)

## Migrating earlier callers

Version 0.2 changes the meaning of the phase-space and dispersion arguments.
Replace `ρ_thr(channel, e)` with `ρ_thr(channel, e2m(e))`, and do the same for
`ρ_tb` and `dispersive`. For interpolation, replace
`interpolated(channel, cutoff; estep=step)` with
`interpolated(channel, e2m(cutoff); mstep=step/1000)` when the old values are MeV.
The draft PR's intermediate `e_step` keyword is also replaced by `mstep` in GeV.
Settings use `e_cutoff` and `e_step`, both in MeV. Convert them explicitly when
constructing an interpolator. `mstep` matches xDDPhaseSpace's keyword and units.

Replace pairs of `ChannelWithIntegrationMethod` wrappers with one
`interpolated(channel, cutoff; mstep)` per physical channel.
Older Tcc grids may store relative MeV offsets in `cutoff` or absolute
masses in `m_cutoff`. Use `restoregrid(entry)` to load either format.
