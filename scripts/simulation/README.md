# Fast simulation of Tcc → D0 D0 π

This is an application of the repository's `X2DDpi` model, not part of its
public module. Generation, track smearing, mass-constrained reconstruction,
weighted analysis, plots and report assembly use Julia. The scientific PDF
additionally needs XeLaTeX. Python is used by optional ROOT export and direct CERNBox ROOT analysis tools;
it is not imported, installed or invoked by the core Julia simulation workflow.

## Run

From the repository root, using its existing Julia environment:

```sh
julia --project=. scripts/simulation/generate.jl 10000 example
julia --project=. scripts/simulation/analyze.jl example
julia --project=. scripts/simulation/build_report.jl example
julia --project=. test/testsimulation.jl
```

The entry points activate the repository environment themselves. They can
also be launched from another directory using absolute script paths. On a
fresh machine instantiate the existing project first. Its local
`xDDPhaseSpace.jl` dependency must be available as required by the repository
manifest; the retired simulation folder is not needed.

Use at least a few thousand events for the analysis: all eight selection
variants need populated samples. An empty variant raises a clear error.
100 bootstrap replicas are used. Julia random streams differ from the
original Python analysis; their bootstrap estimates need not match bitwise.

`generate.jl [events=10000] [sample=nominal] [config=nominal.toml]` produces a
native `.bin` plus a `.json` schema, configuration and validation summary.
It refuses to overwrite an existing sample. The callable
`FastSim.generate(n, config, stem; model, cache, overwrite=false)` supports
explicit model/cache paths and deliberate overwrites. The full amplitude,
coherent Dalitz model and detector settings are preserved from the original
study. In particular, the parent density is in **dM**, not d(M²); see the
scientific note for the Jacobian convention. The configured Dπ cut is
preserved exactly as implemented, not retuned during migration.

`analyze.jl [sample=nominal]` reads the native stream, computes weighted
statistics and selections, and writes `<sample>_analysis.json` plus figures.
It reads only the required columns. It includes the published-response
comparison, optional rapidity/production reweighting, Dalitz efficiency and
local HEPData comparisons. The latter are qualitative, not a calibration.
See [BRANCHES.md](BRANCHES.md) for units, truth/raw/fitted vectors, covariance
and selection definitions.

## Paths and configuration

Defaults are relative to the repository root, not the launch directory:

| Content | Location |
|---|---|
| Model input | `results/nominal/model.json` |
| Simulation settings | `scripts/simulation/nominal.toml` |
| Native samples and analysis JSON | `results/simulation/` |
| Run figures | `plots/simulation/<sample>/` |
| Recomputable sampling tables | `results/cache/simulation/` |
| Editable scientific note | `scripts/simulation/report/scientific_report.tex` |
| Reference summaries and external numerical inputs | `scripts/simulation/reference/` |
| Preserved reference figures | `plots/simulation/reference/` |
| Generated PDF, LaTeX and source archive | `results/simulation/report/` |
| LaTeX working files and logs | `results/cache/simulation/report/` |

Bare sample names resolve under `results/simulation`. An explicit path
containing a directory is relative to the caller (or absolute), allowing
large event files to go directly to a share. For example, use an absolute
share path as the second argument to generation and the first argument to
analysis. Figures still go under `plots/simulation/<sample>`; use distinct
sample basenames to avoid figure collisions. A configuration path supplied
on the command line is relative to the caller.

Generated results and caches are ignored by Git. Reference inputs, compact
historical summaries and the figures needed to reproduce the
note are tracked intentionally. Cache identity includes model contents,
physics source contents, grid/pole settings and Julia version. Deleting the
cache is safe: the tables are rebuilt. The cache contains no event samples.

## Scientific report

```sh
julia --project=. scripts/simulation/build_report.jl
```

With no argument this builds the preserved **25 November 2026 reference
study**, with the separately labelled 29 November extended-mass study and
1 December full-signal feeddown studies,
from tracked text, figures and summaries, without reading or
regenerating the million-event sample. With a sample argument it appends a
clearly labelled numerical summary and configuration of that run. The main
reference numerical results are never silently rewritten to claim that a small new run
reproduced its results.

The LaTeX file is the editable source: there is no Markdown-to-LaTeX
conversion, Python or Pandoc. Julia writes `run_summary.tex`, calls XeLaTeX
twice, rejects missing glyphs/overflowing boxes, and produces a portable
`report_sources.tar` using Julia's Tar standard library. Set `XELATEX` if the
compiler is not on PATH. The TeX installation needs the packages named in
the source preamble and TeX Gyre Termes fonts. The report retains the author,
original study date, AI-use disclosure, model equations, limitations and
references; the generated appendix records its build date and dataset.

## Optional validation studies

| Command | Purpose / outputs |
|---|---|
| `julia --project=. scripts/simulation/validate_theory.jl` | Independent fixed-mass Dalitz quadrature and mass-grid accuracy; JSON, projection table and figure |
| `julia --project=. scripts/simulation/control.jl [events=100000] [sample=dstar_control]` | Fixed-mass D* control, its original cuts, residual summary and plot |
| `julia --project=. scripts/simulation/systematics.jl [events=50000] [directory]` | Nominal plus eight common-seed detector variations, paired bootstrap differences and figures |
| `julia --project=. test/testsimulation.jl` | Kinematics, Jacobians, covariance positivity, fits, Dalitz normalization/symmetry, histogram conventions, cache invalidation and native-stream reproducibility |

The systematics command refuses existing sample outputs; choose a new
directory for another run. All variations retain the same physics random
stream, verified by matching truth masses, weights and event order before
paired statistics. The original shared nominal sample is not required.

Exploratory debugging scripts, virtual environments and bulk development
samples are intentionally not migrated. Historical conclusions and exact
numerical reference records are retained; these are not new Julia results.
`reference/provenance.json` and `reference/SOURCES.md` preserve the original
source record, including historical paths. Their numerical datasets are now
colocated in `reference/`; the model comes from the repository's results.

## Optional ROOT export (Python, outside the Julia dependency graph)

UnROOT is a reader, not a TTree writer. A separate Julia ROOT writer is
future work. If ROOT output is needed today, use a separate Python environment:

```sh
python3 -m venv /tmp/tcc-root-export
/tmp/tcc-root-export/bin/pip install numpy uproot
/tmp/tcc-root-export/bin/python scripts/simulation/export_root.py results/simulation/example
```

The exporter writes a `DecayTree` beside the native event files and checks
its branch schema and finite values. No Julia command invokes this optional
script. Keep both native files if you want to rerun the Julia analysis.

## Code organization

`FastSim.jl` includes the kinematics, reconstruction, sampling and generation
files. `Analysis.jl` owns native input and weighted statistics;
`plot_analysis.jl` and `comparisons.jl` contain the two groups of plots.
The executable scripts coordinate those pieces. Physics model code remains
in the existing package `src/`; there is no duplicate vendored model.

For an independent check of the stored event stream, run
`julia --project=. scripts/simulation/verify_events.jl example`.
It reads in chunks and checks four-momentum conservation, mass shells,
positive covariance matrices, converged fits, weights and selection flags.

## Migration verification

The migrated generator reproduces the first 200 original nominal-config
events byte-for-byte. The 828 automated checks passed, and a 5,000-event
native sample passed independent four-vector, covariance and selection
checks. Its Julia analysis and XeLaTeX report build were exercised from
outside the repository using a separate Julia depot. Optional ROOT export
was independently reopened and verified (5,000 entries, 219 branches).
The D-star control (5,000 events), independent theory check, and all nine
detector-variation samples (3,000 events each, 100 paired bootstrap replicas)
also completed successfully. Exact comparison hashes and numerical checks are recorded in
[reference/migration_validation.json](reference/migration_validation.json).

The original simulation directory and the nominal sample on the share
have not been deleted or regenerated. Bulk exploratory samples are not
part of this application; they are preserved in the retirement archive
described below.

## Efficient generation up to 4 GeV

```sh
julia --threads=4 scripts/simulation/generate_parallel.jl 1000000 nominal_m4
julia scripts/simulation/verify_events.jl nominal_m4
# Optional export; Python with numpy and uproot is needed only for this step:
python scripts/simulation/export_root.py results/simulation/nominal_m4
```

`wide_mass.toml` sets the upper parent mass to **4 GeV**, equivalent to
124.9142 MeV above the DD* threshold. It uses 0.002 MeV spacing through
4 MeV above threshold and 0.05 MeV in the tail. The CDF integrates each
interval with its own width. The final grid point is exactly the cutoff.
The historical `nominal.toml` remains unchanged.

The parallel entry point prepares the shared model and table once, then
runs independent seeded batches (100,000 events by default). It concatenates
batches in order, preserves unique event IDs, records batch seeds and timing,
and removes temporary batches after successfully writing the merged sample.
Arguments are event count, output stem, configuration path and batch size.
Keep the batch size fixed for reproducibility across thread counts.

The existing model uses a two-body continuation of its interpolated spectral
function above 4 MeV. The coherent three-body Dalitz amplitude and importance
weights are retained throughout the extended range. In a 20,000-proposal
check at the upper endpoint, mean Dalitz weight was about 1.035, with
standard error 0.003, and effective sample fraction about 85%. Thus the
continued spectral function is not exactly the full Dalitz integral there;
use stored event weights, as for the nominal sample. This extension does
not introduce a newly fitted high-mass model.

The checked million-event run on four threads took 72 seconds after Julia
startup (including model/table preparation, reconstruction and batch merge;
excluding ROOT export). It had 820,717 effective weighted events and no fit
failures. Full stored-event checks and independent ROOT readback passed.
The checked peak/tail interpolation error was below 0.18%; pilot diagnostics
are preserved in `reference/wide_mass_validation.json`.

## Retiring the original simulation folder

The migration is complete, including the breakup-momentum study added after
the first migration. Run it entirely in Julia on the native event stream:

```sh
julia scripts/simulation/breakup_momentum.jl nominal_m4
```

It writes linear/logarithmic plots and exact histogram JSON under
`plots/simulation/nominal_m4/breakup_momentum/`. An optional second argument
sets the output directory. The mass cutoff is read from the sample metadata;
the on-shell D–D* reference momentum is calculated automatically. It uses all
reconstructed events above threshold, chooses the Dπ combination closest to
D*, and separates contributions by generated mass. No ROOT reader or Python
is needed. Every weighted bin agrees exactly with the original ROOT-based
million-event plot.

An end-to-end retirement check explicitly denied all reads from the old
`Tcc.Sim` folder. From `/tmp`, with a separate Julia depot, the new application
generated and reconstructed 5,000 events, ran analysis and plotting, plotted
the million-event extended sample, and built the scientific PDF. All passed.
The existing sibling `../xDDPhaseSpace.jl` dependency must remain available;
it is independent of the retired folder. The earlier 828 regression tests,
control study, theory check and detector variations are recorded above.

Locations to retain:

- Working application, report source and tests: this repository.
- Extended native sample: `results/simulation/nominal_m4.bin` and `.json`.
- Shared ROOT samples: `~/cernbox/tmp/nominal.root` and `nominal_m4.root`.
- Generated scientific note: `results/simulation/report/scientific_report.pdf`.
- Historical archive: `~/cernbox/tmp/tcc_sim_retirement_2026-11-29.tar.gz`,
  with an adjacent SHA-256 checksum.

The archive preserves original source/configuration, reference inputs,
reports, plots, calibration and detector-variation samples, and study logs.
Every archived regular file was compared with its original using SHA-256.
Disposable Julia/Python environments, plotting caches and temporary build
files are excluded. Nothing in the active workflow reads this archive.
The extended-sample momentum figure and its selection, formula, cutoff and
weighted fractions are also included in the scientific report. Its figure
and histogram data are tracked, so the PDF rebuild needs no event file.
`reference/retirement_validation.json` records the checks and archive identity.
The original folder has not been deleted; it can now be closed or retired.

## D0 D0 feeddown from the full CERNBox signal

`scripts/simulation/dd_feeddown.py` reads `nominal.root` and
`nominal_m4.root` directly from `~/cernbox/tmp`. This optional ROOT analysis
requires Python with numpy, uproot and matplotlib:

```sh
python scripts/simulation/dd_feeddown.py
# Override locations with --input-dir and --output-dir.
```

It computes the momentum of either D0 in the D0 D0 rest frame, after omitting
the bachelor pion from Tcc -> D0 D0 pi. It retains **every stored signal event**
and its Dalitz weight, with no acceptance, Dpi or reconstructed-parent cut.
The nominal 4 MeV cutoff is relative to the D0 D*+ threshold; the extended
cutoff is an absolute parent mass of 4 GeV. Truth and mass-constrained
reconstruction are shown, with reconstructed contributions separated by
generated mass below/above the D0 D*+ threshold. This is the simulated
D0 D0 pi feeddown channel, not an added inclusive charm background.

Outputs under `plots/simulation/dd_feeddown/` are a PNG/PDF comparison,
JSON with full-range 2 MeV/c histograms (sumw and sumw2), metadata and checks,
and one NPZ per sample with event IDs, weights, truth/reconstructed k and
parent truth mass. Curves have unit area separately for each sample; they
compare shapes and do not assign an absolute production rate. Linear panels
zoom to 160 MeV/c; logarithmic panels and saved bins cover the full range.
The calculation is checked with an independent Lorentz boost, the
three-body invariant identity and conservation of total histogram weight.

The scientific report was revised section by section on 1 December 2026.
Its main text explains the purpose, method and interpretation of each study;
formulas, numerical settings and detailed checks remain in the appendices.
The report includes the full-signal D0 D0 momentum and threshold-split D-pion
mass-difference figures, with their histogram JSON in `reference/`. These
figures and summaries are sufficient to rebuild the report without reading
the CERNBox event files. The original 25 November numbers are preserved.

### Experimental-style D* sWeights

The standalone [D* sWeight analysis](dstar_sweights/README.md) reuses both CERNBox
samples without rerunning generation, smearing or D0 constraints. It reconstructs
an image-derived mixture, calibrates the D* peak, validates continuous sWeights,
and saves signed parent-mass spectra and event-aligned ROOT companions. Its report
is written to `results/simulation/dstar_sweights/report.pdf`; interpretation and
package-interface limitations are documented with the analysis. All sWeight figures
use Julia `theme(:boxed)`, with full fit models and filled signal components.
Its `config.toml` owns shared settings and `run.jl` rebuilds the study from inputs.

## Fixed-mass X(3872) neutral channel

The sibling [chic1_3872 application](../chic1_3872/README.md) generates
X(3872) → D0 anti-D0 π0 at 3.872 GeV using coherent same-sign neutral D*
bands and the same charged-track response and D0 mass fits. It produces
DD feeddown mass and relative-momentum spectra without an X lineshape.
