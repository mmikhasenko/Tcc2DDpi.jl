# Analysis of Tcc⁺ → D⁰D⁰π⁺ amplitude

X2DDpi continues the Tcc⁺ amplitude into the complex energy plane and extracts
the pole position, scattering length and effective range.

## Nominal analytic continuation

Read the central results from [ere-kstar.json](results/nominal/ere-kstar.json).
Each complex value has `re` and `im` components.

| Observable | JSON field | Definition |
| --- | --- | --- |
| Pole position | `Epole_MeV` | Sheet-II zero relative to the real D⁰D*⁺ threshold in MeV. The physical width is minus twice its imaginary part. |
| Scattering length | `a_fm` | Complex length in fm with the $+1/a$ convention |
| Effective range | `r_constant_fm` | Range in fm from the inverse amplitude with constant normalization |
| Effective range of the even function | `r_even_fm` | Range in fm after dividing out the momentum-dependent coefficient of $-ik$ |

Run from the repository root with Julia 1.12 or later.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. scripts/S-413-nominal-ere.jl
```

[S-413](scripts/S-413-nominal-ere.jl) uses the same [stored model](results/nominal/model.json)
and [central subtraction point](settings.json) for all three observables.
See the [pole search and threshold expansion](scripts/S-413-nominal-ere.md)
for the conventions, convergence checks and [grid study](results/nominal/ere-grid.json).

## Channel types

The main types exported are:

```julia
struct πDD <: AbstractxDD  # both isospin channels
struct γDD <: AbstractxDD
```

with a specific `decay_matrix_element_squared(d::AbstractxDD,s,σ3,σ2)` for every type.

## Mass and energy conventions

Phase space and dispersion use **absolute masses in GeV**. These routines
use the masses stored in each channel, so they also apply to channels with
masses different from the nominal Tcc system. X2DDpi reexports the channel types, phase-space densities, interpolation,
dispersion and discontinuity from [xDDPhaseSpace.jl](https://github.com/mmikhasenko/xDDPhaseSpace.jl) v0.5.0.

| API | Units |
| --- | --- |
| `ρ_thr(channel, m)`, `ρ_tb(channel, m)` | Absolute mass `m` in GeV |
| `interpolated(channel, m_cutoff; mstep=1e-5)` | Cutoff and grid spacing in GeV |
| `dispersive(ichannel, m)` | Absolute real or complex mass in GeV |
| `denominator_I/II(amp, e, δm)` | Offsets from D⁰D*⁺ threshold in MeV |
| `pole_position(amp, δm)` | Input and returned pole offsets in MeV |
| `charged_pole_mass(model)` | Complex D*⁺ mass in GeV from the lineshape, with a common threshold check |
| `k3b(e, M)`, `kNR(e)` | Energy offset in MeV and momentum in GeV. Use `M = charged_pole_mass(model)` or `Dx_pole_const_width` for standalone constant-width calculations. |
| Dalitz integration and projection arguments `s`, `σᵢ` | Squared masses in GeV² |

For ordinary numbers, `e2m(e) = mD⁰ + mDˣ⁺ + e/1000` and `m2e` is its
inverse. The amplitude converts at the boundary; its correction function
continues to receive energy in MeV. The phase-space/interpolation/dispersion
kernels do not use that reference threshold. For another mass system, construct
channels with its masses and call those kernels with absolute masses directly.
The Tcc amplitude and momentum helpers retain their Tcc conventions.
`WithThrE(e, reference_mass)` from xDDPhaseSpace can express a different
reference for conversion with `e2m`; convert it before mass-API calls. It is
not a general arithmetic or unit-tracking type.

```julia
using X2DDpi

channel = πDD((m1=mπ⁺, m2=mD⁰, m3=mD⁰),
    BW(m=mDˣ⁺, Γ=ΓDˣ⁺), BW(m=mDˣ⁺, Γ=ΓDˣ⁺))
e_cutoff, e_step = 4.0, 0.003  # MeV, as in settings.json
ichannel = interpolated(channel, e2m(e_cutoff); mstep=e_step/1000)
e = -0.3592  # MeV
ρ = ρ_thr(ichannel, e2m(e))
Σ = dispersive(ichannel, e2m(e))
D = denominator_I(Amplitude(ichannel), e, e)
```

The interpolator returns zero below the three-body threshold, uses a linear
mass grid below `m_cutoff`, and matches to a rescaled two-body phase space above
it. Complex masses bypass interpolation and evaluate the underlying channel.
The once-subtracted dispersion integral integrates over squared mass, with
subtraction at `s=0`. Its upper-rim imaginary part approaches `ρ_thr`; real
arguments use a `1e-9im` GeV regulator, equivalent to the former `1e-6im` MeV.

### Continuation and stored grids

Use one grid per physical channel. For pion and photon
channels, complex masses must satisfy `imag(m) ≤ 0`. The two isobar contributions
are integrated together by `ρ_thr` using separate contours.

The inverse amplitude and the density have different cuts. Below the real axis,
`denominator_II` subtracts `2im * ρ_thr` for each channel from `denominator_I`.
To cross an isolated complex branch cut of the density itself, use
`ρ_thr(channel, m) + discontinuity(channel, m)`. For distinct thresholds,
specify `:R12` or `:R13` as the third argument to `discontinuity`.

Grids store `cutoff` and `knots` in GeV. Use `restoregrid(entry)` to load
a stored Tcc grid without resampling.

### Validation

Julia 1.12 is the minimum supported version. The project pins xDDPhaseSpace directly from GitHub.

```sh
julia --project -e 'using Pkg; Pkg.instantiate()'
julia --project test/runtests.jl
```

The suite covers the mass/MeV boundary, channels with different masses,
serialization order and legacy caches, interpolation versus direct phase space,
and real/complex dispersion and amplitude continuation.

To refresh the published notebooks and documentation, see the [local site build instructions](website/README.md).

## Analysis scripts

Run individual calculations with `julia --project=. scripts/<filename>.jl`.

1. **Nominal model and observables**

   - [`S-000-model.jl`](scripts/S-000-model.jl) build the default model, cache the tables
   - [`S-001-computeasymptotics.jl`](scripts/S-001-computeasymptotics.jl) save ρInf
   - [S-002](scripts/S-002-effectiverange.jl) real-threshold matching and [range limits](results/nominal/effective_range.json)
   - [`S-003-plotinverseamplitude.jl`](scripts/S-003-plotinverseamplitude.jl) inverse amplitude from [S-002](scripts/S-002-effectiverange.jl)
   - [`S-004-plotwidthdependance.jl`](scripts/S-004-plotwidthdependance.jl) profile for different values Γ
   - [`S-005-DpDz_spectrum.jl`](scripts/S-005-DpDz_spectrum.jl) projection to D+D0
   - [`S-006-Dpi_spectrum.jl`](scripts/S-006-Dpi_spectrum.jl) projection to Dpi
   - [S-007](scripts/S-007-polesearch.jl) propagate the subtraction-point uncertainty in the [pole scan](results/nominal/pole_default.json) and evaluate [width variations](results/nominal/pole_interpolation_stat_syst.json)
   - [`S-008-polescang.jl`](scripts/S-008-polescang.jl) the width saturation curve
   - [`S-009-plotcomplexplane.jl`](scripts/S-009-plotcomplexplane.jl) complex plane with the [S-007 pole scan](scripts/S-007-polesearch.jl)
   - [`S-010-interference_matrix.jl`](scripts/S-010-interference_matrix.jl) contribution of the decay-chain interference
   - [`S-011-pimDpDp.jl`](scripts/S-011-pimDpDp.jl) why π⁻D⁺D⁺ is negligible
   - [`S-012-loopdiagrams.jl`](scripts/S-012-loopdiagrams.jl) plot loop diagrams for the supplemental material
   - [`S-013-Dxcomplexmass.jl`](scripts/S-013-Dxcomplexmass.jl) Tcc parameters in the model with complex D* mass

2. **Angular dependence**

   - [`S-100-dalitz_plots.jl`](scripts/S-100-dalitz_plots.jl) dalitz plot for different quantum numbers
   - [`S-101-angular_distribution.jl`](scripts/S-101-angular_distribution.jl) anglular distribution (sympy) along the D* band
   - [`S-102-profile_peakandtail.jl`](scripts/S-102-profile_peakandtail.jl) fraction of the tail in different models
   - [`S-103-DpionL.jl`](scripts/S-103-DpionL.jl) Sensiticity of the Dpi spectrum on quantum numbers

3. **Isospin dependence**

   - [`S-200-pole_vs_g1g2.jl`](scripts/S-200-pole_vs_g1g2.jl)

4. **Complex plane**

   - [`S-300-complexplaneongrid.jl`](scripts/S-300-complexplaneongrid.jl) Compute the values on the complex grid using the default model
   - [`S-301-DxD_model_without_interference.jl`](scripts/S-301-DxD_model_without_interference.jl) Compute the values on the complex grid using a simplified model
   - [`S-302-plotcomplexplane_3d_plotlyjs.jl`](scripts/S-302-plotcomplexplane_3d_plotlyjs.jl) Visualize the values
   - [`S-303-integration_domain.jl`](scripts/S-303-integration_domain.jl) Validate that no singularities happen in the integration domain.

5. **Scattering parameters and Cauchy integrals**

   - [`S-413-nominal-ere.jl`](scripts/S-413-nominal-ere.jl) nominal pole and complex-threshold expansion ([derivation](scripts/S-413-nominal-ere.md))
   - [`S-414-check-ere-grid.jl`](scripts/S-414-check-ere-grid.jl) interpolation check for the nominal expansion
   - [S-415](scripts/S-415-dstar-width.jl) compare nominal widths with P-wave DDπ and pole-matched γDD ([sheet conventions](scripts/S-415-dstar-width.md), [results](results/nominal/dstar-width-ddpi.json))
   - [S-416](scripts/S-416-triangle-singularity.jl) isolate the charged-pion triangle in the odd coefficients and the range difference ([derivation](scripts/S-416-triangle-singularity.md), [results](results/nominal/triangle-singularity.json), [figure](plots/triangle-singularity.png))
   - [S-417](scripts/S-417-ope-matching.jl) match one-pion exchange to the triangle and separate the effective range into threshold, exchange and residual contributions ([derivation](scripts/S-417-ope-matching.md), [results](results/nominal/ope-matching.json))
   - [S-418](scripts/S-418-dstar-partial-waves.jl) check the S- and D-wave fractions of a single D*⁺D⁰ decay chain ([derivation](scripts/S-418-dstar-partial-waves.md), [results](results/nominal/dstar-partial-waves.json))

   - [S-400](scripts/S-400-effectiverangecauchy.jl) compare five models on a fixed energy contour ([table](results/nominal/effective-range-table.json))
   - [`S-401-plotcompositeness.jl`](scripts/S-401-plotcompositeness.jl) compositeness from the [S-400 model comparison](scripts/S-400-effectiverangecauchy.jl)
   - [`S-403-effect-of-pion-exchange.jl`](scripts/S-403-effect-of-pion-exchange.jl) comparison of the (Dˣ⁺ + Dˣ⁺) model with the (one-Dˣ⁺) model.
   - [S-405](scripts/S-405-validate-effrange-expansion.jl) compare the S-400 approximations with the full amplitudes using the S-002 normalization on the real axis
   - [`N-406-symbolic-r.jl`](notebooks/N-406-symbolic-r.jl) evaluate effective range symbolically for two-body coupled channels.
   - [S-407](scripts/S-407-fit-intervals.jl) compare [real-axis fits](results/nominal/ere-interval-fits.json) across energy intervals for the pion and full models
   - [`S-408-second-threshold.jl`](scripts/S-408-second-threshold.jl) Effective range for the second threshold

6. **Additional plots**

   - [`S-900-howwidthismade.jl`](scripts/S-900-howwidthismade.jl) contributions to the width
   - [`N-902-triangle_singularity.jl`](notebooks/N-902-triangle_singularity.jl) Position of the triangle singularity in the complex energy plane

[Archive of earlier methods, results and publications](scripts/archive/README.md)
