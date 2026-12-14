# Improvement plan

Start with the shared workflow rules. The remaining items can be tackled
independently. Keep each change small enough to verify against existing fixtures.

| Priority | Work | Completion criterion |
| --- | --- | --- |
| P1 | 1. Consolidate workflow rules | Standalone and composed runs agree on study selection and merge discovery. |
| P2 | 2. Split large scientific functions | Extracted steps pass independent tests and preserve scientific results. |
| P2 | 3. Reduce report complexity | The focused report renders the same content from prepared inputs. |
| P2 | 4. Investigate remaining risks | Evidence guides any changes to cohort rules, provenance or resource limits. |

## Working locally

- Read [AGENTS.md](AGENTS.md), the [test map](docs/development/test-map.md)
  and the [testing guide](docs/development/testing.md). Use `rg` to trace
  producers, consumers, validators, tests, Make targets and docs before changing
  a shared identifier, path or schema.
- Use small generated fixtures. Keep real inputs and models local. Store
  exploratory diagnostics under `output/experiments/<name>/`.
- Run the checks listed for the item, plus `make lint` for Python changes and
  `make docs-check` for documentation or Make changes. Record the results and any
  remaining gaps. Keep scientific defaults, output paths and resume behavior
  stable. Ask before changing scientific or workflow semantics beyond the fix.

## 1. Consolidate shared workflow rules

Compare study selection and merge discovery in
`modules/tissue_inputs.nf` and [list_study_merge_inputs.py](scripts/list_study_merge_inputs.py).
Use the same fixture cases for both implementations, including unknown studies,
a custom merge prefix and an unavailable tissue. Keep a single implementation
within each language. Check [run_workflow.py](scripts/run_workflow.py) and the
report index for hard-coded blood/brain paths. Preserve existing published
paths and blood-only clock eligibility. For routing changes run
`make test-unit PYTEST_ARGS=tests/test_workflow_orchestration.py`,
`make test-workflow CHECKS=modes` and `make docs-check`. For changes to
workflow wiring, run `make test-workflow CHECKS=failures`. Choose the matching
[main-entry checks](docs/development/testing.md#workflow-contract-checks)
for selection, benchmark routing, failure propagation or DE handoffs.

## 2. Split large scientific functions incrementally

Start with [fit_age_clocks](src/pbmc_pipeline/age_clock.py#L928). Extract one
step at a time, beginning with candidate ranking and fold summaries. Preserve
tie-breaking, seeds, training/held-out membership and calibration exclusions.
Use a small typed return value for each extracted step. Keep the public
function and manifest schema stable.

Apply the same approach to [gene profiling](scripts/profile_gene.py#L1100)
and [per-type DE](src/pbmc_pipeline/differential_expression.py#L999) in separate
changes. Compare fixed-fixture IDs, selected parameters, output columns and
numerical results before and after. Run the corresponding `test_age_clock.py`,
`test_gene_profile.py` or `test_differential_expression.py` via `make test-unit`.
For changed DE fitting inputs, also follow the synthetic DE checks in the testing guide.

## 3. Reduce report complexity

Start with [the DE report](reports/differential_expression_report.py).
Move execution monitoring into a reusable helper, then extract one plotting
family per change. Keep calculations in analysis stages and pass prepared
tables to plotting helpers. Preserve headings, figure order, captions and
empty-data behavior. Test helpers directly, then render one existing
`cd14-monocyte` report using the focused instructions in the testing guide.
Check the HTML and notebook without rebuilding core inputs.

## 4. Investigate remaining risks before changing behavior

- **Cohort rules.** Compare sample filters in DE, clocks and gene profiles.
  Document differences with tests for boundary ages, missing covariates and
  insufficient cells. Confirm scientific intent before merging any rules.
- **Provenance.** Trace one published report back to its input, configuration,
  code revision and run. Identify missing links before extending manifests.
  Test a reused output directory with a partial rerun and valid cached tasks.
- **Memory.** Use existing Nextflow traces to identify overlapping high-memory
  tasks. Record peak usage and dataset size before proposing changes to
  [nextflow.config](nextflow.config). Keep concurrency defaults until measurements
  justify a change.
