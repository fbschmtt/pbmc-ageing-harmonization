# Workflow orchestration

[Documentation](../README.md)

Make owns developer commands, environment setup, Docker builds, checks, and
frontend tools. Nextflow owns scientific dependencies, per-type and per-gene
tasks, task caching, and publication. Python modules own the calculations.

## Entry points

[main.nf](../../main.nf) composes the workflows. `make run` selects
`--mode harmonization` for study preparation, QC and pseudobulk merges.
`make run-all` and `make run-analysis` select `full` and `analysis` respectively.
`MERGE_SINGLE_CELL` controls the optional single-cell merge in harmonization mode.

| Decision | Full · `make run-all` | Analysis · `make run-analysis` | Focused targets |
|---|---|---|---|
| [Study selection and merges](../../modules/tissue_inputs.nf) | [Core](../../workflows/core.nf) ingests selected studies and produces both merges per tissue | Reads existing merges under `OUTDIR` | Downstream targets reuse published inputs |
| [Cell types](../../modules/cell_type_selection.nf) | `CELL_TYPES` limits single-cell analysis and its manifests | Same as full | [Cell-type entry](../../cell_type_analysis.nf) also accepts existing splits or split/analysis pairs |
| [DE input for cell reports](../../workflows/cell_type_analysis.nf) | Matching current fit, even if its DE report fails | Same as full | `make run-cell-type-analysis` looks for matching published DE |
| [Integration benchmark](../../integration_benchmark.nf) | On by default, uses current trained references | Opt in with `RUN_BENCHMARK=true`, uses published references | `make run-integration-benchmark` uses published references |
| [Age clocks](../../workflows/age_clocks.nf) | Opt in with `RUN_CLOCKS=true` | Same as full | `make run-age-clocks` uses available tissue merges separately |
| [Trajectory reports and residual graphs](../../make/workflows.mk) | Make renders after DE | Make renders after DE | `make run-de` also renders after fitting; `make run-residual-graphs` exports graphs independently |
| [Task reuse](#sequential-clocks-and-resuming) | Production resumes | Production resumes | Check `NF_RESUME` in the recipe. Test runs are fresh. |

For existing merges, `STUDIES` selects **tissues** through the registry.
It cannot remove other studies already in a tissue merge. `CELL_TYPES` leaves
DE and benchmark selection unchanged. Each tissue can start DE as its merge
arrives. The later trajectory step rediscovers merges and adds a global report
when at least two tissues are available.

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

On a constrained host, use `make run-all RUN_BENCHMARK=false` and run the
focused benchmark later. For a brain benchmark from existing merges, keep
`<outdir>/harmonization/reference/brain.pkl`. Missing required models are fatal.
Direct Nextflow switches are `--run_benchmark true|false` and `--run_clocks true|false`.

## Configuration preflight

Each scientific entry point validates its consumed settings before task fan-out.
`VALIDATE_CONFIGURATION` reuses the Python configuration validators, produces an
unchanged copy of `pipeline.json`, and supplies that file to downstream tasks.
In full/harmonization mode, the preflight also checks the study and input-source
registries and schemas; even RDS conversion waits for it. Clock runs validate
method IDs, search grids, worker counts, external-study IDs and calibration options
before fitting. Tissue merge prefixes must be unique even on case-insensitive
filesystems. An omitted prefix defaults to the tissue name followed by an
underscore. Top-gene counts must be positive integers before dispatch. Eligibility that depends on actual samples is still assessed by
the scientific task.

Preflight errors are fatal. The [preflight check](testing.md#workflow-contract-checks)
exercises the real validators without fitting models or running notebooks.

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

Clock fitting dispatches each available blood and brain pseudobulk separately,
with tissue-specific held-out studies. Fits run per cell type, followed by
method/comparison reporting and cross-type aggregation within each tissue.
Method eligibility skips and unexpected failures remain explicit records;
successful methods can still be published. `PUBLISH_AGE_CLOCK` publishes each
`ageing_clock/` directory once, with its reports on success or just the current
fit if rendering fails.

`make test-workflow CHECKS=resume`
checks that two genes share one preparation task, identical runs reuse all tasks,
and changing only the report template reruns rendering alone.

## Publication ownership

A task that publishes a directory owns its entire subtree. Tasks sharing a
directory must publish distinct files. Nextflow can still be copying an
upstream task's outputs when its downstream tasks finish.

- Single-cell analysis publishes the H5AD, metadata and tables. Rendering
  publishes the notebook, HTML and site assets. The manifest reads the
  complete report from the task work directory.
- A full DE run assembles each type's model, diagnostics and available reports
  before publication. `make render-de-reports` refreshes only diagnostics and
  report files. Use `CELL_TYPE=blood-cd14-monocyte` for one tissue or
  `CELL_TYPE=cd14-monocyte` for matching types across selected tissues.
- Gene selection rejects distinct gene IDs that map to one output name within
  a tissue and cell type. The error identifies both IDs and the shared name.

## Failure isolation

Independent analysis and report task failures do not stop sibling tasks or
unrelated branches. Successful outputs remain published, including completed cell-type analysis
files when their report fails. Dependent tasks that
lack an upstream result cannot run; aggregators use completed streams and
explicit expected inputs to describe partial results, including the case where
all cell-type analyses fail. Eligibility skips are distinct from unexpected
clock failures. Essential input/configuration errors and core processing failures
remain fatal.

The main production and composed test workflow targets use
`scripts/run_workflow.py` to invoke Nextflow. It writes:

- `<outdir>/provenance/workflows/<target>-<run-id>/trace.tsv`: task status and exit codes.
- The adjacent `nextflow.log` and `summary.json`: `complete`, `partial`, or `failed`, with failed tasks
  and declared application-level partial summaries.
- `<outdir>/workflow_summary.json`: an atomic copy of the latest invocation summary.

An analysis run with ignored task failures exits successfully and records
`partial`. Verification checks require `complete` and fail after the workflow
has finished; old published artifacts cannot make a partial current run pass.

Use [troubleshooting](troubleshooting.md) to inspect current or archived
runs, including DE model errors inside successful tasks. See
[DE model status and partial collection](../analysis/differential-expression.md#model-status-and-partial-results)
for `ALLOW_PARTIAL_RESULTS` and [workflow checks](testing.md#workflow-contract-checks)
for targeted failure injection.

## Integration tests and finalization

[Composed tests](testing.md#running-and-verification) run the downstream graph
with synthetic DE inputs and real fixture merges for single-cell reports and
benchmarks. `VERIFY_CELL_TYPES` selects reports. The clock check defaults to
`elastic_net` with a small search grid.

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
