# Workflow orchestration

[Documentation](../README.md)

Make owns developer commands, environment setup, Docker builds, checks, and
frontend tools. Nextflow owns scientific dependencies, per-type and per-gene
tasks, task caching, and publication. Python modules own the calculations.

## Entry points

`main.nf` is the shared entry point. It selects named workflows under
`workflows/` through `--mode`:

| Mode | Make target | Stages |
|---|---|---|
| `harmonization` | `make run` | Study preparation, harmonization, pseudobulk/optional single-cell merges, QC and provenance. |
| `analysis` | `make run-analysis` | DE/diagnostics, top-gene profiles and cell-type analysis/reports from existing merges. |
| `full` (default) | `make run-all` | Harmonization, downstream analyses and integration benchmarking. |

Analysis mode discovers the configured single-cell and pseudobulk merge files
under `OUTDIR`; it does not rebuild core processing. Full mode always creates the single-cell
merge required by its downstream branches, even when the optional merge is
disabled in configuration. Harmonization mode retains the existing merge setting.
For downstream targets, `STUDIES` determines which tissues to discover; there is
no separate tissue selector. Unknown modes and missing analysis inputs fail
before task submission.

In full mode, DE receives the pseudobulk merge channel from core and fans out
by tissue as each merge becomes available. `make run-de` maps `STUDIES` through
the study registry to determine tissues, then uses matching pseudobulk merges
available under `OUTDIR`. Tissue identity is checked against configured merge
prefixes.
After `run-all` or `run-de` finishes, Make renders a trajectory report for each
available tissue and a global report when at least two tissues are available.
These reports wait for the selected DE run to finish; model fits across tissues
do not depend on one another. The report step rediscovers merge inputs after
`run-all` creates them.

```mermaid
flowchart LR
    Core[Core harmonization and merges] --> DE[DE and diagnostics]
    Core --> Cell[Cell-type split and analysis]
    DE --> Genes[Profile model preparation and per-gene tasks]
    DE --> Reports[Cell-type reports]
    Cell --> Reports
    Core --> Clocks[Optional age clocks]
    Core --> Benchmark[Integration benchmark in full mode]
```

Per-process concurrency caps are centralized in `nextflow.config`. `maxForks`
limits simultaneous tasks of that process; it does not reserve CPUs or impose
a pipeline-wide limit. Current caps are:

| Process | Maximum concurrent tasks |
|---|---:|
| `RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION` | 30 |
| `PREPARE_GENE_PROFILE_MODEL` | 10 |
| `FIT_GENE_PROFILE` | 30 |
| `FIT_AGE_CLOCK` | 1 |
| `RUN_INTEGRATION_METHOD` | 1 |

Independent processes may overlap, subject to executor capacity. In particular,
the DE and gene-fit limits do not constrain their combined concurrency. CPU
requests are separate: the `differential_expression` profile requests one CPU
for each DE fit and passes that value to PyDESeq2. Processes without an explicit
CPU request use the resolved Nextflow/executor defaults.

Full mode includes integration benchmarking by default. Its methods run one at
a time under the per-process cap; other analysis branches can still run
concurrently. This does not impose a RAM limit or reserve the whole host for
benchmarking. For constrained production runs, explicitly skip it and run the
focused benchmark later:

```bash
make run-all RUN_BENCHMARK=false
make run-integration-benchmark
```

Analysis mode skips benchmarking by default; enable it with
`RUN_BENCHMARK=true`. Age clocks remain opt-in in either downstream mode with
`RUN_CLOCKS=true`. Harmonization mode invokes neither branch.
The corresponding Nextflow switches are `--run_benchmark true|false` and
`--run_clocks true|false`.

The standalone `.nf` entry scripts use these same named workflows. They accept
existing inputs for focused work; targeted report commands never acquire an
implicit prerequisite on the core workflow. Production runs are resumable;
test aliases run fresh. Production/test Make targets share recipes and derive
input and output paths from `OUTDIR`, unless an input path is explicitly supplied.

## Configuration preflight

Each scientific entry point validates its consumed settings before task fan-out.
`VALIDATE_CONFIGURATION` reuses the Python configuration validators, produces an
unchanged copy of `pipeline.json`, and supplies that file to downstream tasks.
In full/harmonization mode, the preflight also checks the study and input-source
registries and schemas; even RDS conversion waits for it. Clock runs validate
method IDs, search grids, worker counts, external-study IDs and calibration options
before fitting. Top-gene counts must be positive integers before dispatch. Eligibility that depends on actual samples is still assessed by
the scientific task.

A preflight failure is fatal. Independent scientific/report task failures retain
the existing partial-run policy after validation succeeds. Preflight itself neither rebuilds core nor refits scientific inputs. Focused
report commands continue to reuse prepared artifacts when they remain valid.
`make test-workflow CHECKS=preflight` uses the locked `.venv` and real validators to test
valid configuration, invalid analysis/clock settings and malformed core registries
without fitting or notebook execution. CI's unit and main-workflow stub tests cover
the validation rules and fatal dependency barrier separately.

## Dependencies and caching

Composed stages consume producer output channels. Gene ranking uses the current
run's DE results, and cell-type reports receive the current run's matching DE
files. Published output directories are not used to discover intermediate inputs
inside the composed graph. Standalone commands intentionally accept existing
published artifacts.

Gene profiles prepare one immutable PyDESeq2 model per selected cell type, then
calculate and render individual genes in separate tasks. A prepared model must
match the configuration, counts, samples, genes, design, and software version;
a mismatch fails the gene task rather than silently refitting. Profile context
waits for all DE fit tasks dispatched for that tissue to finish, then is
collected per tissue; a completed tissue can proceed while another tissue's DE
fits continue. If an ignored DE fit fails, its incomplete tissue group is
released when the DE result channel closes. Per-type profile context is
collected independently of cross-type DE reporting, so an aggregation failure
does not prevent successful types from producing gene profiles.

Clock fitting uses the blood pseudobulk when blood and other tissues are both
available; non-blood inputs are ignored, and a brain-only clock run fails before
fitting. Fits run per cell type, followed by independent method/comparison
reporting and cross-type aggregation of successful fits. Eligible skips remain
explicit records. Clock publication is confined to `ageing_clock/` so it does
not replace a cell-type directory shared with other analyses.

`make test-workflow CHECKS=resume`
checks that two genes share one preparation task, identical runs reuse all tasks,
and changing only the report template reruns rendering alone.

## Failure isolation

Independent analysis and report task failures do not stop sibling tasks or
unrelated branches. Successful outputs remain published, including completed cell-type analysis
files when their report fails. Dependent tasks that
lack an upstream result cannot run; aggregators use completed streams and
explicit expected inputs to describe partial results, including the case where
all cell-type analyses fail. Eligibility skips are distinct from unexpected
clock failures. Essential input/configuration errors and core processing failures
remain fatal.

Every Make workflow invocation goes through `scripts/run_workflow.py`. It writes:

- `<outdir>/provenance/workflows/<target>-<run-id>/trace.tsv`: task status and exit codes.
- The adjacent `nextflow.log` and `summary.json`: `complete`, `partial`, or `failed`, with failed tasks
  and declared application-level partial summaries.
- `<outdir>/workflow_summary.json`: an atomic copy of the latest invocation summary.

An analysis run with ignored task failures exits successfully and records
`partial`. Verification checks require `complete` and fail after the workflow
has finished; old published artifacts cannot make a partial current run pass.

The runner prints failed task names, exit codes, error messages and log paths
after completion. It also lists failed DE models from current per-type metadata
and the collector manifest, including their cell type, target covariate, sample
count and fitting error. This exposes model failures inside otherwise successful
tasks. Summaries retain these details in the additive `task_diagnostics` and
`analysis_failures` fields, with bounded task-log excerpts.

Inspect the latest saved run without executing tasks or modifying outputs:

```bash
make workflow-failures OUTDIR=output
```

For an older run, pass its archived summary:

```bash
python3 -m scripts.show_workflow_failures --summary output/provenance/workflows/<run>/summary.json
```

Older summaries without saved diagnostics can still be inspected while their
work directories exist. Console output lists up to ten failed tasks and models;
new JSON summaries retain the full diagnostic lists. Nextflow also supports inspecting its execution
history directly, using the run name or session ID from the relevant invocation:

```bash
nextflow log
nextflow log <run-name> -f name,status,exit,workdir -F 'status == "FAILED" || status == "ABORTED"'
```

The [Nextflow log reference](https://docs.seqera.io/nextflow/reference/cli/log/)
also documents the `stderr` field. In a task's work directory, `.command.err`
contains standard error, `.command.out` standard output and `.command.sh` the
executed task script. Nextflow sees task exits; the repository's model summary
adds scientific failures caught and recorded inside a task.

To publish successful DE results and continue combined reporting after an
individual fit fails, opt into partial collection:

```bash
make run-all ALLOW_PARTIAL_RESULTS=true
```

The failed fit remains marked `failed`, and the DE and workflow summaries remain
`partial`. No model design, inclusion filter or numerical fitting rule changes.
The default remains strict; verification rejects partial results. A run with no
completed DE models still fails collection even when partial results are allowed.

`make test-workflow CHECKS=failures` injects fitting failures, rendering failures, and
an all-failed cell-type branch into the production process definitions. It
asserts continued sibling work, retained scientific artifacts, and partial
summaries. `make test-workflow CHECKS=main-failures` additionally invokes the actual
`main.nf` entry point with one failed DE fit, DE report, or benchmark method per
case. It checks that unrelated branches finish, cell reports consume current DE
fits despite failed DE rendering, and queued benchmark methods continue after
the first failure. CI runs these checks without scientific inputs or Docker.

Failure-injection cases announce `[EXPECTED FAILURE TEST]` and describe the
deliberate failure before starting. Their raw Nextflow output and detailed
failure summaries are saved to the case's printed `console.log` path. A
`[PASS]` line appears only after the harness checks the expected task exits,
failure isolation and required outputs. An unexpected result prints `[FAIL]`,
shows the diagnostic log tail and fails the check. Invalid-configuration cases
use the same labels and verify that validation blocks scientific tasks.
These labels describe test expectations; saved workflow states and exit codes
retain their actual failed or partial values. Production error reporting is
unchanged.

## Integration tests and finalization

`make test-workflow CHECKS=modes` previews the production entry point with placeholder
inputs. It checks every mode, benchmark defaults and overrides, optional clocks,
single-cell merge requirements, and preflight failures without executing tasks.

`make run-all-test` exercises full mode with a fresh core run, then
checks its scientific artifacts. It fits synthetic DE independently for every
configured tissue and runs the same `ageing-trajectory-reports` command used by
production, discovering synthetic inputs and reading tissue labels from H5AD
metadata. The checker requires one report per configured tissue and a global
report when multiple tissues are configured. The current trace must contain the required
branches; selected gene requests must have matching fit/render tasks and published
artifacts, with one model preparation per type. These checks reuse the existing
run and do not launch additional calculations. It creates the synthetic pseudobulk once and
shares it across DE, clocks, top-gene profiles, and an additional planted-gene
profile. The benchmark and three cell-type reports use the real test merge.

`make run-analysis-test` uses analysis mode with benchmarking and clocks enabled
to run that same downstream graph against existing test
merges. Use it while changing orchestration without rebuilding the core.
`VERIFY_CELL_TYPES` selects its cell types; the verification clock defaults to
`elastic_net` with the small configured search grid.

The shared runner refreshes the workspace report index once after Nextflow
finishes, including partial and failed runs. This is deliberately an uncached
workspace inventory, so it can also show existing published reports. Use
`make render-report-index` to refresh it manually. Frontend release export and
builds remain separate explicit operations.

## Sequential clocks and resuming

Clock fitting uses one Nextflow task per cell type and `maxForks = 1`: fits do
not overlap, although their execution order is not guaranteed. Methods within a
fit use `clock_n_jobs` internal workers (20 by default). This is separate from
the task's Nextflow CPU request; the clock process does not currently request
the same number of CPUs explicitly. Report tasks and unrelated branches may
overlap fitting, and the fit cap does not reserve the whole machine for clocks.

Production Make targets pass `-resume`; test runs are fresh. Matching successful
fit/render tasks are reused when their inputs, scripts, image and workflow identity
match and their cached outputs remain available. Failed tasks are retried on a new
resumed invocation. Preserve both `.nextflow/cache/` and the work directory;
published files alone do not recreate the task cache. A template-only change can
rerun rendering while retaining fitting when the other fit inputs remain unchanged.

Bare `-resume` selects the most recent run, which may be a different target. After
intervening runs, use the original `session_id` from its archived workflow summary:

```bash
make run-age-clocks NF_RESUME="-resume <session-id>"
```

Reusing the same entry point and input paths is the reliable route to reuse.
A focused command reading a published merge can have different cache keys from
a composed run reading a producer's work-directory artifact.
