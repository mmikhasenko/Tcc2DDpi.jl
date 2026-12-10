# X(3872) → D⁰ D̄⁰ π⁰ feeddown

Weighted fixed-mass simulation of the D⁰ D̄⁰ spectrum when the π⁰ is omitted.
The physics comes directly from `xDDPhaseSpace`; charged-track smearing and
D⁰ mass constraints reuse the [Tcc simulation](../simulation/README.md).

![Truth, smeared and mass-constrained feeddown](reference/feeddown.png)

Reference: 100,000 generated events, about 77,792 effective weighted events,
and zero failed D⁰ fits. The [reference summary](reference/sample_summary.json)
records its configuration, validation metrics and figure checksums. These
small previews are versioned; bulk event files and run plots are ignored.

## Quick start

Use the repository Julia environment with its sibling `xDDPhaseSpace.jl`
dependency available. On a fresh checkout, instantiate the project first
with `julia --project=. -e 'using Pkg; Pkg.instantiate()'`.

Run from the repository environment (entry points also work from other directories):

```sh
julia --project=. scripts/chic1_3872/generate.jl 100000 fixed_3872
julia --project=. scripts/chic1_3872/analyze.jl fixed_3872
julia --project=. test/testchic1_simulation.jl
```

## Physics and reconstruction

The parent mass is **3.872 GeV for every event**. There is no X lineshape,
parent-mass sampling or use of the Tcc spectral-function table. The 4 GeV
setting is the full mass-plot upper limit, not a parent mass cutoff. At
truth level the DD mass lies between 2m(D0) and 3.872−m(π0), approximately
3.72966–3.73702 GeV.

The model is `xDDPhaseSpace.πDD`, with particle ordering `(π0,D0,anti-D0)`
and two equal-sign `BW` propagators for D*0 and anti-D*0. It uses the same
covariant amplitude and interference as the Tcc model, with the repository's
neutral masses and constant D*0 width of 55.2 keV. These are inherited model
inputs, not a new fit. A symmetric two-band importance proposal samples the
Dalitz plot; **all analyses must retain the stored weights**. Normalization
is computed once at the fixed mass with `ρ_thr(channel, mass_in_GeV)`.
Absolute branching fractions and production rates are not predicted.

D0 → K−π+ and anti-D0 → K+π− are decayed isotropically. Production,
charged-track response and the independent D0 mass fits reuse the Tcc
simulation implementation and nominal settings. This response is an assumed
transfer from that study. The omitted π0 is retained only at truth level;
no calorimeter response is necessary for the DD feeddown. Every generated
event is retained, without acceptance, D* or parent selection.

## Files and outputs

| File | Purpose |
|---|---|
| [config.toml](config.toml) | Masses, seed, production and detector settings |
| [Simulation.jl](Simulation.jl) | Neutral channel, event generation and native reader |
| [generate.jl](generate.jl) | Generation entry point |
| [analyze.jl](analyze.jl) | Weighted feeddown and Dalitz plots |
| [export_root.py](export_root.py) | Optional ROOT TTree conversion and readback verification |
| [testchic1_simulation.jl](../../test/testchic1_simulation.jl) | Physics and reconstruction regression checks |

`config.toml` records the fixed mass, neutral pole parameters, seed,
production and response settings. The generator accepts an optional third
argument for another configuration and refuses existing output samples.
Bare sample names go to `results/chic1_3872/`; explicit paths work too.
Native `.bin` records are little-endian Float64 rows, described by the
adjacent JSON's branch list. Units are GeV, with four-vectors ordered
`px,py,pz,E`. The stream stores truth Dalitz invariants, weights, D0 truth,
raw and fitted vectors, π0 truth, fit flags and chi-squared values.

Analysis produces PNG/PDF feeddown plots, a weighted Dalitz plot, a mass
plot extending to 4 GeV, and JSON histograms under
`plots/chic1_3872/<sample>/`. Mass and rest-frame relative momentum are shown
at truth, raw and constrained levels. For raw candidates the momentum uses
the full unequal-mass Källén expression. Histograms contain sumw, sumw2,
and explicit underflow/overflow weights; densities divide by the total
sample weight, not just the visible bins. The focused panel resolves the
narrow physical feeddown region. A boost calculation independently checks
the invariant relative momentum.

## Validation

Run `julia --project=. test/testchic1_simulation.jl`: 909 checks passed in
the validated implementation. The shared Tcc regression suite
(`test/testsimulation.jl`) also passed its 828 checks after the sampler
was generalized.

The tests check the coherent plus sign, interchange symmetry, four-vector
conservation, Dalitz normalization against nested quadrature, fixed parent
mass, fit convergence, stream readback and seeded reproducibility.

![Weighted Dalitz plot with both neutral D* bands](reference/dalitz.png)

## Spin amplitude and validation

The inherited covariant model uses the leading axial-vector–vector–pseudoscalar
vertex for X → D* D and the derivative vector–pseudoscalar–pseudoscalar
vertex for D* → D π. There is no independent additional X → D* D D-wave
coupling. The parent is unpolarized; the overall decay orientation is sampled
isotropically after weighting the internal Dalitz variables.

With metric (+,−,−,−), define `q1 = p_D + p_pi` and
`Q1 = p_D − q1 (q1·p_D)/q1²`, and analogously `q2,Q2` for anti-D.
The current is `J = BW(q1²) Q1 + BW(q2²) Q2`, with a plus sign between
bands. The squared amplitude implemented in the package is

```
(f²/12) J_mu J_nu* (−g^{mu nu} + P^mu P^nu / P²)
 = (f²/12) [ A |BW1|² + B |BW2|² + 2 C Re(BW1 BW2*) ].
```

The factor 1/3 averages the three parent polarizations; the remaining
normalization cancels in the unit-area feeddown shape. The D* transverse
projector uses the actual pair invariant `q²` in its numerator, matching
`xDDPhaseSpace`, rather than replacing it with the pole mass squared.
The pion decay current could be used instead of the D current: it reverses
both currents together and leaves this squared amplitude unchanged.

Independent tests reconstruct both currents directly from generated
four-vectors, bypassing A/B/C. They compare the three spatial polarization
components in the parent rest frame against the package amplitude, and
then rebuild the currents in a boosted frame and contract the full parent
polarization projector. They also check transversality `q·Q = 0`.
These checks validate the implemented spin algebra and Lorentz invariance;
they do not fit alternative couplings or a production polarization model.

## ROOT export

Python is needed only for this optional export. Install `numpy` and `uproot`
in a separate environment, then run:

```sh
python scripts/chic1_3872/export_root.py results/chic1_3872/fixed_3872
```

This produces `fixed_3872.root` alongside the native files and refuses to
overwrite existing output. Like `nominal_m4.root`, it contains a `DecayTree`
TTree and a JSON `metadata` TObjString. Event IDs are int64, fit flags are
bool and physics quantities are double. All 36 native branches are retained.
Aliases `s12`, `s13` and `bach_true_*` match the Tcc conventions; the bachelor
here is the truth π0. Additional branches contain the parent truth vector,
D masses, fitted D transverse momenta, truth Dπ masses, and `DD_M_*` and
`DD_k_*` at truth/raw/fit levels. Both mass and momentum use GeV.

The 62-branch export does not invent the Tcc sample's individual-track,
covariance, selection or reconstructed-bachelor quantities. In particular,
`DD_M_fit` is the constrained DD feeddown mass; it is not called `M_fit`,
which denotes the reconstructed full parent in the Tcc file. The exporter
reopens the ROOT file and compares every branch value against its source
or derived value for all events.

## Understanding the momentum edge

For the configured masses, the two releases of kinetic energy are
`M_X − m_D − m_D* = 0.320 MeV` and `m_D* − m_D − m_pi = 7.0432 MeV`.
The first gives a D–D* recoil momentum `K = 24.9 MeV/c`; the second gives
`q = 42.6 MeV/c` for the D* decay in its rest frame.

To leading order in the heavy-D recoil, the final DD relative momentum is
`k* ≈ |K⃗ + q⃗/2|`. Its upper edge is therefore roughly
`24.9 + 42.6/2 = 46.2 MeV/c`. Exact relativistic kinematics for an on-shell
D* gives **2.70–45.29 MeV/c**. For an approximately isotropic decay,
`k*² ≈ K² + q²/4 + K q cos(theta)`, so the basic shape is a rising ramp,
`dN/dk* ∝ k*`, followed by the resonant edge. Spin factors, interference,
finite D* width and reconstruction modify that approximation.

This is not a hard three-body cutoff. The absolute truth endpoint is
`sqrt((M_X − m_pi)²/4 − m_D²) = 117.2 MeV/c`; off-shell configurations
populate the suppressed tail. In the reference sample, 3.0% of the truth
weight and 5.1% of the constrained weight lie above 50 MeV/c. The resonant
edge depends sensitively on the chosen fixed parent mass through
`K ∝ sqrt(M_X − m_D − m_D*)`.
