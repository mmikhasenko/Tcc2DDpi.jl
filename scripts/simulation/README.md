# Fast simulation of Tcc → D0 D0 π

This is an application of the repository's `X2DDpi` model, not part of its
public module. Generation, track smearing, mass-constrained reconstruction,
weighted analysis, plots and report assembly use Julia. The scientific PDF
additionally needs XeLaTeX. Python is **only** an optional ROOT export tool;
it is not imported, installed or invoked by the Julia workflow.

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
historical summaries and the six figures needed to reproduce the reference
note are tracked intentionally. Cache identity includes model contents,
physics source contents, grid/pole settings and Julia version. Deleting the
cache is safe: the tables are rebuilt. The cache contains no event samples.

## Scientific report

```sh
julia --project=. scripts/simulation/build_report.jl
```

With no argument this builds the preserved **25 November 2026 reference
study** from tracked text, figures and summaries, without reading or
regenerating the million-event sample. With a sample argument it appends a
clearly labelled numerical summary and configuration of that run. The main
reference study is never silently rewritten to claim that a small new run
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
part of this application; preserve any that are still wanted before
removing the old directory.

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
