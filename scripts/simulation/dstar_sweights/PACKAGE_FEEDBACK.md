# Package interoperability feedback

Tested with Julia 1.12.7. Exact source-tree hashes for all registered dependencies are in `results/simulation/dstar_sweights/package_versions.json` and the committed-to-disk `Manifest.toml`. Source and test files were inspected before choosing adapters. No upstream submission or installed package modification was made.

## SPlot 0.1.0: continuous weights from a normalized mixture

Upstream: https://github.com/RUB-EP1/sPlot.jl, commit `436140b4237a8739d3064cc833cbb212a756e989`.

Observed interface: `sweights(yields, pdf_values)` and function/event adapters implement event-based observed information. `fit_yields` fits fixed-shape yields. No `MixtureModel` dependency or continuous expected-information constructor exists in the inspected source. This is a missing convenience capability, not a bug in the event-based implementation.

Minimal use case:

```julia
using Distributions
m = MixtureModel([truncated(Normal(0,.3),-2,2), Uniform(-2,2)], [.7,.3])
# Desired: w = continuous_sweights(m); w(0.1)
```

Expected behavior: integrate f_i*f_j/F over common support, invert the symmetric information matrix, and return a callable component-weight vector. Normalize component PDFs on the chosen interval, reject a singular matrix, retain negative weights, and expose conditioning/integration diagnostics. Never replace these weights by component posterior probabilities.

Implemented locally in `ContinuousSWeights.jl`, without changing SPlot. A possible upstream design is an optional Distributions/QuadGK extension exposing `continuous_sweights(model; interval, rtol, atol)`. The current local API takes interval positionally and exposes information/inverse matrices. Its strict conditioning cutoff is deliberately conservative; an upstream implementation should make the policy configurable and report quadrature error estimates.

Executed tests in `analyze.jl`: component orthogonality, sum-to-one across the interval, integration-tolerance stability, finite-interval normalization rejection, outside-domain errors, singular-component rejection, and agreement with upstream `sweights` on 200,000 independently sampled mixture events. The unmodified upstream test suite also passed. Numerical test results are saved in `validation.json`; no claim is made that these tests validate independence of the physical observables.

## DistributionsHEP 0.6.2: Chebyshev support behavior

Tree: `ef35f9f549df0330c5c5a9425a61b4d632c8d5e7`.

Reproducer (executed):

```julia
using Distributions, DistributionsHEP
b = Chebyshev([1.0,.4],140.0,150.0)
pdf(b,139.0) # throws DomainError from polynomial evaluation
pdf(truncated(b,140.0,150.0),139.0) # also throws
```

Expected behavior for a finite-support continuous PDF: zero outside support; CDF zero/one outside its endpoints; logpdf negative infinity. This matters when scanning or composing a distribution on a grid extending beyond its range. Truncation does not protect this particular underlying implementation because its PDF is evaluated before the wrapper's range factor.

A minimal zero-context proposal is supplied as `patches/chebyshev-support.patch` (apply with `git apply --unidiff-zero`). It guards PDF/CDF evaluation at the StandardChebyshev level and preserves existing logpdf delegation. The equivalent `ChebyshevSupportPatch.jl` was loaded **only in the separate package-check process**. Tests demonstrate zero PDF, negative-infinite logpdf, saturated CDF, correct truncated behavior and unchanged in-range values. The actual analysis uses NumericalDistributions instead; it does not depend on method overwrites. Additional upstream tests should cover NaN, endpoint behavior and nonpositive polynomial validation beyond this small patch's scope.

## DistributionsHEP 0.6.2: ExtendedMixtureModel conversion works

`MixtureModel(extended_model)` preserves shapes and normalizes yields. The continuous adapter therefore needs no separate implementation for extended models. An explicit interoperability example in SPlot's documentation would make the route discoverable:

```julia
w = continuous_sweights(MixtureModel(extended_model))
```

The local tests construct an extended model and verify its weights equal those of the corresponding normalized mixture. Absolute event yields are not required for the expected-information calculation used here.

## Distributions 0.25.135: replacing a component

Tree: `dd1b020fc5b1326f310510244d72c10e4eacd0e5`.

`components`, `component`, `probs`, `MixtureModel`, and `truncated` were sufficient. Heterogeneous components work through `Vector{ContinuousUnivariateDistribution}`. No package bug was found in the used mixture interfaces.

Useful convenience request: document reconstruction of a mixture after replacing one component while preserving fractions. The local `replace_component(model,i,new_component)` helper demonstrates this with a new mixture and copied prior vector. Tests check identical fractions, unchanged background object and unit normalization. An upstream helper would need a more general distribution-type signature than this deliberately univariate local implementation.

## NumericalDistributions 0.6.0: finite-range linear background

Tree: `a389c878ed68bc53fdeabe57365ac248f7543408`.

`NumericallyIntegrable(f,(a,b))` normalizes the positive line and has safe PDF/CDF support behavior. It works as a standard MixtureModel component and agrees with the in-range Chebyshev density to numerical precision (executed regression test). No additional custom probability-density type was needed.

Documentation suggestion: add a worked example combining a truncated analytic signal and a NumericallyIntegrable background, passing that mixture to the continuous sWeight interface. Emphasize that the fraction is defined on the common finite interval. This is an example request, not a demonstrated defect.

## Fitting, plotting and reproducibility

Optim 2.3.2 and distribution CDF differences fit **bin integrals**, not PDF values at bin centers. QuadGK 2.11.3 supplies expected information. Orthogonality integrals need an absolute tolerance because their target can be zero; a relative-only tolerance caused excessive work and was corrected before the final run. Plots 1.41.8 consumes saved Julia outputs without recomputing fits, weights or histograms. The renderer uses `theme(:boxed)` and fits show the full model plus signal with `fill=0, fillalpha=0.3`. The standard Julia distribution outputs integrate directly with these plots.

Registered package installations record immutable git-tree hashes but do not expose release commit IDs. An optional remote tag-to-commit lookup was not executed: automatic approval review failed because of a usage limit. This is a provenance limitation, not a physics blocker. The exact SPlot commit and all installed registry tree hashes are recorded; no unverified commit IDs are asserted.
