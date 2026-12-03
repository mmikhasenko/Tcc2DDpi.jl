# D* sWeights: one candidate per event

The procedure is deliberately simple: fit one Gaussian signal and one rising linear background to the digitized experimental components, fix their integrated fractions, replace the Gaussian peak parameters with the simulation calibration, then calculate sWeights. All components are normalized on 140–150 MeV. Real D* signal includes the image's blue and yellow curves; the smooth background includes green and red. The fraction is defined by component integrals, not peak heights.

## Candidate selection

For each original event, examine both mass differences. Keep the only candidate inside the fit range. If both lie inside, choose one uniformly at random. If neither does, contribute zero. Make this choice **once, before** the D* window or sWeight. Both comparisons use the same choice; never try the second candidate if the first fails the window. Production spectra have no factor of two, half-weight, or candidate summation. The separate low-mass projection averages the random choice, entering each of two eligible pairings with half the event weight (or the sole eligible pairing with full weight). Its MC variance groups both contributions from the same event.

Julia MersenneTwister seeds are 62026 for `nominal` and 62027 for `nominal_m4`. One uniform is drawn per original row and reused for all threshold/calibration comparisons. The constrained-discriminator check uses the same uniforms with eligibility recomputed from that discriminator. Candidate indices are saved, so downstream analyses do not have to repeat random selection.

The input simulations are reused unchanged. No generation, smearing or mass constraint is repeated. The discriminator uses existing unconstrained D and bachelor four-vectors, subtracting the measured D mass. Parent mass uses the existing D0-constrained reconstruction. No D* mass substitution or extra constraint is imposed.

## Run

From the repository root with Julia 1.12.7 and a Python environment:

```sh
julia --project=scripts/simulation/dstar_sweights -e 'using Pkg; Pkg.instantiate()'
python3 -m pip install -r scripts/simulation/dstar_sweights/requirements.txt
python3 scripts/simulation/dstar_sweights/prepare.py --input-dir ~/cernbox/tmp
julia --project=scripts/simulation/dstar_sweights scripts/simulation/dstar_sweights/analyze.jl
julia --project=scripts/simulation/dstar_sweights scripts/simulation/dstar_sweights/package_checks.jl
julia --project=scripts/simulation/dstar_sweights scripts/simulation/dstar_sweights/plot.jl
python3 scripts/simulation/dstar_sweights/export_root.py
python3 scripts/simulation/dstar_sweights/validate_artifacts.py
python3 scripts/simulation/dstar_sweights/report.py
python3 scripts/simulation/dstar_sweights/package.py
```

After installing dependencies, the same full workflow has one entry point:

```sh
PYTHON=/path/to/python julia --project=scripts/simulation/dstar_sweights scripts/simulation/dstar_sweights/run.jl ~/cernbox/tmp
```

The report requires XeLaTeX. Python handles image/ROOT transport, companion export, independent artifact checks and report assembly. Julia performs the fits, candidate choice, continuous weights, software validation, all numerical histogramming and **all figures**. `plot.jl` uses `theme(:boxed)`; every fit displays the full model, the signal with `fill=0, fillalpha=0.3`, and the background. Plots.jl's `fillalpha` is the canonical spelling of the requested opacity setting. The independent 200,000-event validation toy is not a physics simulation.

## Practical signal calibration and fixed model

One joint image fit describes the two digitized components with a Gaussian and a positive line, holding the integrated fractions fixed. It is a coarse image reconstruction; the Gaussian deliberately does not reproduce every tail. Digitized black marker/fit overlap is retained only in the raw extraction file, not treated as independent experimental counts or fitted in addition.

The resolution calibration uses **only `nominal_m4.root`, the sample generated up to 4 GeV**, with **mD + mDstar + 1 MeV < M_true(DDpi) < 4 GeV**. The nominal sample with the 4 MeV threshold-offset cutoff does not determine the resolution. Apply the same one-candidate rule before this generated-mass selection. The resulting Gaussian is used for both samples. It fits one Gaussian plus an empirical template of the selected pairing farther from D* at truth level. The template amplitude floats; discarded candidates do not enter. This truth label is a proxy in a coherent amplitude, not a resonance ancestry. The template shares events with the fitted histogram, so fit residuals are diagnostics, not formal independent-template likelihood tests.

This calibration is only a practical way to keep the sWeight signal shape on the right scale, not a separate precision resolution measurement. Only Gaussian mean/width are replaced in the experimental model; fractions, background and interval remain unchanged. No double-Gaussian alternative, blue-only fraction hypothesis, background-slope scan or fraction scan is retained. The +0.5 MeV calibration and constrained-discriminator checks also use the 4 GeV sample and preserve the same fractions and background. The quoted width is an effective Gaussian peak width, including physical lineshape effects, not a pure detector-resolution determination.

## Outputs

All generated outputs are in `results/simulation/dstar_sweights/`:

- `report.pdf`: readable scientific result; individual figures also have PNG/PDF versions.
- `experimental.json`, `calibration.json`, `models.json`: the experimental fit, simulation Gaussian calibrations and continuous model/weight grids.
- `results.json`: single-candidate mass spectra, event-level variances, mean weights, selection counts and calibration checks for both samples.
- `nominal_sweights.root`, `nominal_m4_sweights.root`: `SWeights` trees, one row per original event, with `selected_candidate` (0, 1 or 2), `selected_x_MeV`, `has_candidate`, `sweight`, original and combined weights, event ID and parent masses. The two input x values are retained for auditing eligibility; discarded candidates have no separate weight branches.
- `*_weights.bin`: N by 9 Float64 little-endian column-major transport arrays; JSON schemas list the columns. Input `.bin` arrays remain N by 11.
- `correlations.json`: Julia-computed selected-candidate 2D sums and event sumw2, with explicit edges and column-major shapes. Plotted D-pion mass uses the existing fitted D0 momenta; weights still use the raw discriminator.
- `validation.json`, `artifact_validation.json` and logs: software and export checks, including original-source SHA-256 verification.
- `source_and_results.tar.gz`: source, pinned environment, image, digitization, report, plots, numerical results and logs. Large ROOT companions are separate; original samples and transport arrays are excluded.

Production spectra use one selected candidate per event. The low-mass projection and candidate-choice mean are explicitly separate diagnostics that average over possible selections. A rerun overwrites the same stable result filenames.

## Normalization and validation

Original spectra integrate to one after division by total input simulation weight. Selected spectra contain at most one entry per event. The D* window is ±2 calibrated Gaussian widths on the already selected candidate; no re-selection occurs. The sWeight function is never extrapolated outside its fit range. Ineligible events carry zero contribution; eligible negative weights remain negative.

Bin variance is the sum of squared complete event contributions. Shape comparisons use the full signed integral only when positive. Mean-weight errors use the event-level delta method. These are conditional Monte Carlo uncertainties; they exclude calibration uncertainty. The random choice is part of the observed single-candidate procedure, not something corrected by a multiplicity factor.

The Julia analysis checks component orthogonality, sum-to-one, conditioning, integration stability, finite-interval normalization, singularity handling, ExtendedMixtureModel conversion and large-sample agreement with upstream SPlot. It also checks reproducible candidate selection and balanced choices when both candidates are eligible. Python independently verifies the selected candidate, weight products, ROOT alignment, unchanged input hashes and full histogram sums/variances.

D-pion and parent masses are correlated. Software closure does not establish an unbiased parent-mass distribution. The result measures how the specified procedure distorts the full signal, including below threshold. The experimental discriminator convention is not established by the supplied image; unconstrained momenta remain an explicit approximation.

## Reusable interface and packages

`ContinuousSWeights.jl` exposes `continuous_sweights(model, (140.0,150.0))` and `replace_component(model, 1, new_signal)`. The model is a standard Distributions.MixtureModel containing a truncated Normal and a NumericalDistributions finite-range line. For an ExtendedMixtureModel, first call `MixtureModel(extended_model)`.

See `PACKAGE_FEEDBACK.md` and `UPSTREAM.md` for inspected package versions, immutable source-tree hashes, the exact SPlot commit and a tested local Chebyshev support patch. That patch runs only in the separate package-check process; the physics analysis does not load it. No upstream submission or installed package modification was made.

## Source of truth

- `config.toml` owns masses, fit interval, calibration selection, random seeds and window definition. `configuration.json` is the frozen copy used for each run.
- `experimental.png` is the supplied image. `prepare.py` generates `digitized.csv` and `digitization.json` under results; they are not duplicated in the source directory. Use `--digitize-only` to repeat just that extraction.
- `analyze.jl` is the only production implementation of model fitting, candidate selection, weights and all 1D/2D histograms. Its JSON files and companion binary arrays are derived products.
- `plot.jl` only reads those results; it never fits or re-histograms events. `export_root.py` only serializes the saved event tuple. The independent Python histogram calculation in `validate_artifacts.py` is a cross-check, not an alternative production path.
- `report.tex.in` owns the report prose; `report.py` fills its numerical fields from the same JSON results. Generated report, figures, ROOT files and archives remain under the ignored results directory.

The former Matplotlib renderer and duplicate NPZ histograms have been removed. The source bundle contains one renderer and one production analysis, plus explicit inputs and the pinned environment.

## Low-mass comparison and random-choice uncertainty

`low_mass_projection.json` contains the pairing-averaged mass difference for the remaining 4 GeV sample events at or below threshold +1 MeV. The calibration figure compares it with the unchanged high-mass model; only the areas are normalized for that diagnostic, and the low-mass data are not fitted.

`candidate_choice.json` contains the exact conditional mean and variance of the 4 GeV sample spectrum over candidate choices. For two eligible pairings the variance is `(simulation_weight * (sweight1 - sweight2))^2 / 4`; it is zero for zero or one eligible pairing. The fixed event sample and calibrated model are held fixed. This is separate from finite-simulation uncertainty, not an additional term to blindly add to existing errors. Independent seed repetitions validate this calculation, with seeds and repetition count in `config.toml`. `candidate_choice.pdf` shows this spread and the recorded production choice. The report omits the former full-range, normalized-shape, mean-weight and correlation sections; those numerical diagnostic outputs remain available.

Report sections 5 and 6 show reconstructed parent mass only. Section 5 compares the two samples; section 6 shows the 4 GeV sample and its deviation from the candidate-choice mean. Generated-mass quantities remain available for numerical checks and the below-threshold yield summaries.
