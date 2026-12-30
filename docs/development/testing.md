# Testing the workflows

[Documentation](../README.md) · [Code-to-test map](test-map.md)

## Choosing validation scope

Start with the [code-to-test map](test-map.md). Include callers of shared
helpers, then stop once the relevant checks pass. Broaden after a change,
failure or unresolved coverage gap.

| Change | Start with | When to go further |
|---|---|---|
| Documentation | `make docs-check` | Test the checker itself if its implementation changed. |
| Python | Targeted unit tests and `make lint` | Add a focused workflow for runtime behavior outside unit coverage. |
| Modes, defaults or Make routing | Orchestration unit tests, `make test-workflow CHECKS=modes`, `make docs-check` | Exercise affected branches when inputs, dependencies or outputs change. |
| Task dependencies, publication or failure handling | [Stub checks](#workflow-contract-checks) | Run the relevant scientific branch if stubs cannot exercise the change. |
| Frontend | Affected Vitest files | Add browser coverage for interactions or shared release behavior. |

Before an expensive run, state the coverage gap and reuse existing fixtures
and artifacts where possible. `make run-all-test` and `make run-analysis-test`
execute multiple scientific branches. Reserve `make verify` for explicit
requests, releases or cross-branch changes that require combined validation.

## Focused unit tests

Both [local and Docker targets](README.md#local-development) accept
`PYTEST_ARGS` for files, nodes and pytest options. Omitting it runs the full
unit suite. These tests use small inputs or mocks and require no study downloads
or AIFI binaries.

```bash
make test-unit-local PYTEST_ARGS="tests/test_workflow_orchestration.py -k local_checks"
make test-unit PYTEST_ARGS="tests/test_config.py tests/test_cell_type_manifest.py"
```

For frontend logic, select its adjacent Vitest file:

```bash
make site-test-unit SITE_TEST_FILE=src/app/navigation.test.ts
```

For changed interactions, add a matching browser journey using
`make site-test-browser-focus SITE_BROWSER_FILTER=<journey-fragment>`, or a
related navigation/release group. See the [frontend test map](test-map.md#frontend-and-export).
Use `make site-test site-test-browser` when shared release contracts or changes
across views need full coverage.

## Reusable fixtures

- [tests/conftest.py](../../tests/conftest.py) provides `literal_ids` for
  serialization tests and `two_study_counts` for repeated sample IDs across
  studies, measured zeros and absent genes. Request them by name in pytest.
- [workflow_test_support.py](../../scripts/workflow_test_support.py) provides
  `prepare_project` and `stage_merges`. Pass the same tissue tuple to both.
  Set `manifest_writer=True` for cell-type stubs and `references=("brain",)`
  when the case needs a trained reference. These files are placeholders.
- Add a case to `TISSUE_CASES` for shared cell labels, tissue routing or missing
  inputs. Use `FAILURE_CASES` for a deliberately failed task with successful
  siblings. [The main harness](../../scripts/check_main_workflow_failures.py)
  isolates each case and checks task exits and published artifacts.
- For publication changes, seed a previous output in the test directory.
  [The report-index regression](../../tests/test_report_index.py) exercises a
  failed rerun and subsequent recovery with an independent DE link.

## Workflow contract checks

Use `make test-workflow CHECKS=main-selection` for one group or pass a
comma-separated list. Omitting `CHECKS` runs all groups. Each uses local
Nextflow and the locked `.venv` without Docker or external study data. Logs
and artifacts remain under `output/tests/`.

| Command | What it exercises | What it cannot establish |
|---|---|---|
| `make workflow-lint` | Syntax/structure of production and test entry points. Inspect warnings as well as the exit status; Nextflow can exit successfully with deprecation warnings. | Runtime inputs, calculations or output publication. |
| `make test-workflow CHECKS=modes` | Production `main.nf` graph previews: harmonization/analysis/full branches, boolean overrides, benchmark defaults, required merges and preflight rejection. | Task execution, scientific results or notebook rendering. |
| `make test-workflow CHECKS=preflight` | Real Python validators in the locked `.venv`: unchanged valid config reaches a tiny consumer; invalid analysis/clock settings or core registries are fatal before scientific tasks, including conversion. | Scientific calculations or data-dependent eligibility. Requires the local dev environment. |
| `make test-workflow CHECKS=selection` | Valid cell-type subsets and production preflight rejection of empty, unknown, duplicate or unmatched inputs. | Cell-type fitting or rendering. |
| `make test-workflow CHECKS=tissues` | One shared cell-type workflow dispatches blood and brain together, pairing each tissue's labels, model files, reports and manifest. | Real CellTypist inference or cell-type analysis. |
| `make test-workflow CHECKS=benchmark` | The shared benchmark workflow dispatches all configured methods for blood and brain, aggregates them independently, and publishes tissue-specific stub reports. | CellTypist predictions or scientific integration results. |
| `make test-workflow CHECKS=publication` | Checks actual copy destinations during fresh and resumed analysis stubs, detects overlapping directory or file owners, and verifies that standalone DE refreshes preserve raw tables. | The correctness of calculations inside those tasks. |
| `make test-workflow CHECKS=failures` | Failed fits/renders and an all-failed cell-type branch: siblings continue, scientific artifacts survive, partial summaries remain visible; mixed blood/brain clock inputs produce separate tissue outputs. | Real scientific/task input compatibility beyond stub outputs. |
| `make test-workflow CHECKS=main-failures` | Fatal preflight, queued benchmark siblings, partial-run rejection | Stub tasks only |
| `make test-workflow CHECKS=main-handoffs` | DE fit or render failure, current DE input to cell reports, independent gene and clock outputs | No scientific fitting |
| `make test-workflow CHECKS=main-selection` | Blood-only, brain-only, mixed and invalid selections with both merges present | Placeholder labels |
| `make test-workflow CHECKS=main-benchmark` | Both tissues benchmarked in analysis mode, missing trained model rejected | No integration fitting |
| `make test-workflow CHECKS=resume` | Production gene-profile graph with stubs: shared preparation, identical-run reuse and render-only invalidation. | Scientific fitting or automatic cache reuse across different entry points. |
| `make test-workflow CHECKS=shards` | Shard validation and fan-out with small generated inputs: disjoint samples/cells, compatible genes, and rejection before ingestion when constraints fail. | Full study harmonization or report quality. |

Some checks deliberately fail stub tasks or reject invalid configuration.
They print `[EXPECTED FAILURE TEST]` before the case and `[PASS]` only when
its assertions succeed. Raw error output is retained at the printed
`console.log` path. An unexpected outcome prints `[FAIL]` with diagnostics
and causes Make to fail. A recorded partial/failed workflow inside one of these
cases is the expected fixture outcome, not the verdict for `make verify`.

## Focused scientific checks

Use these when a changed calculation, task input contract, or report template
requires actual execution. Check existing artifacts first. Missing inputs
justify creating only the missing prerequisite, not rebuilding the whole graph.
The default single cell-type selection is `cd14-monocyte`.

| Changed behavior | Focused check | Inputs and selection |
|---|---|---|
| Study adapter, harmonization or core task contract | `make run-test STUDIES=<affected-study>` | Existing small fixture and required annotation models. Create a missing fixture with `make test-data STUDIES=<affected-study>`. |
| Local cell-type calculations | `make run-cell-type-test CELL_TYPE=cd14-monocyte` | Reuse its existing `split.h5ad`. If splitting changed, use `make run-cell-type-analysis-test CELL_TYPES=cd14-monocyte` against the existing merge. |
| Cell-type report template | `make render-cell-type-test CELL_TYPE=cd14-monocyte` | Reuse its existing split and analysis; no need to refit local analysis or core. |
| DE report template or prepared diagnostic consumption | `make render-de-reports-test CELL_TYPE=cd14-monocyte` | Existing DE tables and abundance input. Diagnostics reuse valid prepared calculations; missing/invalid diagnostics are regenerated. |
| DE/trajectory fitting or inclusion rules | `make run-de-synthetic-test check-synthetic-de-results check-synthetic-de-reports` | Generates its synthetic input independently of core. If the DE-to-cell-report contract changes, also rerender the ordinary cell-type report to check that those artifacts reach it. |
| Gene-profile calculation/report | `make run-gene-profile-synthetic-test` | One planted gene with output checks. For ranking/fan-out changes, use `make profile-top-age-genes-test` with existing synthetic DE outputs; for count-default routing in both entry points, use `make test-workflow CHECKS=profile-count`. |
| Clock calculation/report | `make run-age-clock-synthetic-test check-age-clock-synthetic-test AGE_CLOCK_METHODS=elastic_net AGE_CLOCK_ALPHAS=0.1 AGE_CLOCK_L1_RATIOS=0.5 AGE_CLOCK_N_JOBS=1` | One type and small search grid. Select the affected method when changing a different clock. |
| Integration benchmark calculation/report | `make run-integration-benchmark-test check-integration-benchmark-test` | Existing test single-cell merge; executes configured integration methods without other scientific branches. |
| Scientific artifact-to-site contract | `make site-test-workflow` | Existing test workflow outputs. Builds an isolated export; no scientific fitting or replacement of local site data. |

`make run-cell-type-analysis-test` validates its newly published manifest after
Nextflow returns. It rejects stale success, ignored task failures, missing
requested types, and missing/corrupt report images. Other focused report targets
still require inspection of their task exit codes and expected deliverables;
starting Nextflow successfully is not proof of a passing run.

Notebook wrapper unit tests mock the toolchain. For a notebook-template change,
execute the affected render and inspect its HTML/prepared artifacts. For
scientific changes, a syntactically valid notebook or stub output is not enough.
Use synthetic DE to obtain positive fitting coverage with production inclusion
filters; the ordinary small study merge may legitimately yield no DE fits.

## Running and verification

Use `make run-analysis-test` with existing test merges or `make run-all-test`
for a fresh core run as well. Both check artifacts and the task inventory.
The downstream graph shares synthetic pseudobulks across DE, clocks and gene
profiles. Real fixture merges supply the single-cell reports and benchmark.
Check [fixture setup](README.md#workflow-environment) first.

`make verify` adds Python checks, Nextflow lint, documentation and frontend
tests, then runs the composed suite and a browser check against its outputs.
Its `VERIFY_STUDIES` default adds Fullard, Catching, Mathys and Rohani for brain coverage.
The suite checks tissue-specific residual-distance matrices, ranked cross-study
pairs and the global trajectory report. Workflow contract checks run separately.

The composed workflow runs artifact and task-inventory validators. To rerun
the read-only inventory check against a completed run:

```bash
make check-workflow-inventory OUTDIR=output/test
```

For `run-analysis-test`, add `PIPELINE_MODE=analysis`. Keep the task work
directories because this check reads their exit codes and selected gene records.

Match the original `STUDIES`, `VERIFY_CELL_TYPES` and clock selection.
See [troubleshooting](troubleshooting.md) for missing tasks or stale artifacts.
Keep experiments under `output/experiments/<name>/` with an explicit `OUTDIR`.

## DE test fixtures

The Nextflow `test` profile used by `make run-de-test` enables a test-only mode
that bypasses only the minimum-cell cutoff. It keeps the adult-age, metadata, and model-estimability
checks, so the small fixture can exercise PyDESeq2 without changing the
production inclusion rules. DE test-mode runs are labeled `test_only`; their
DE metadata, result CSVs, and DE reports carry a warning that the results are
for software validation and must not be treated as biological evidence. Use
`make run-de` for the configured analysis rules.

The small core fixture may produce no DE fits because bypassing a cell cutoff
does not add independent samples or fix a rank-deficient design.
`make run-de-synthetic-test` instead generates a deterministic, test-only
pseudobulk fixture with balanced age support, planted covariate and
study-specific age signals, gene-availability gaps, and technical-label
contrasts. [The synthetic DE validator](../../scripts/check_synthetic_de.py)
checks the expected signals and report artifacts. Extra cells within a sample
cannot substitute for independent samples.
