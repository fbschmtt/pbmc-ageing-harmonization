# Repository guidance

See the [documentation index](docs/README.md); these rules take precedence over guide examples.

## Working style

- Preserve existing user changes in a dirty worktree.
- Proceed with routine implementation, behavior-preserving refactors and fixes
  to documented contracts. Ask before assuming a material change to sample
  eligibility, statistical methods, interpretation, workflow or output semantics.
- Before changing a shared identifier, CLI, path or artifact contract, use `rg`
  to map producers, consumers, tests, Make targets and docs. Update them together
  and preserve provenance. If a check reveals a missed caller, rescan before fixing.
- Treat biological IDs as opaque strings across serialization and joins.
  Test round trips with leading zeros and literal IDs such as `NA`.
- Keep exploratory inputs, diagnostics, and reports under
  `output/experiments/<name>/` so they remain accessible in the shared workspace.

## Environments and dependencies

- Use `make install` for Python development dependencies in the repository-local
  `.venv`; do not install Python or system packages globally.
- `requirements.lock` defines the exact runtime/report environment;
  `requirements.dev.lock` extends it for development. Do not resolve an ad-hoc environment.
- Build and run Docker through Make; preserve its build-context-derived image tags.

## Architectural boundaries

- Put scientific calculations in analysis modules and explicit workflow stages.
  Report templates consume prepared artifacts through the shared notebook runner.
- Export site data from named, versioned artifacts and manifests; do not infer
  content from notebook headings, cell positions, HTML, or source-code comments.
- Keep independent analysis/report failures isolated: allow siblings to finish,
  retain successful outputs, and record partial runs. Keep essential input/configuration
  and core-processing failures fatal. Verification may reject partial results after completion.
- Compare [entry points](docs/development/orchestration.md#entry-points) when
  changing input discovery, selection, model lookup or publication. Share helpers
  and test both routes where standalone and composed workflows differ.

## Validation

- For bugs, first reproduce the failure with a small regression test. Prefer
  [synthetic fixtures](docs/development/testing.md#reusable-fixtures). Confirm
  the test fails for the expected reason and passes after the fix.
- Run the smallest tests that cover the changed behavior. Use the
  [code-to-test map](docs/development/test-map.md) to select files and contracts,
  and the [testing guide](docs/development/testing.md#choosing-validation-scope)
  to decide whether integration coverage is needed. Python changes normally use
  `make lint` and `make test-unit PYTEST_ARGS="tests/test_<area>.py"`; narrow to a
  test node or add related files when appropriate. For quick iterations, use
  [local checks](docs/development/README.md#local-development) with the same
  `PYTEST_ARGS`. Documentation-only edits need just `make docs-check`.
- Entry-point modes and Make routing use focused orchestration unit tests,
  `make test-workflow CHECKS=modes`, and `make docs-check`. Do not rerun calculations
  or reports unless the change also affects task inputs, dependencies, or outputs.
- Broaden validation only for an identified coverage gap, a failure, or a new
  change. Stop once the relevant checks pass. Before starting a costly workflow,
  state which changed contract it will exercise and why narrower checks cannot.
  Reserve `make verify` for an explicit request, release validation, or changes
  spanning multiple scientific branches that focused checks cannot cover.
- Keep production `make run` resumable. Do not add `-resume` to `make verify` or `make run-test`.
- Reuse generated fixtures, splits, and analysis artifacts for focused report checks;
  default to `cd14-monocyte`. Do not add a core-workflow prerequisite to
  `run-cell-type-analysis-test`.
- Use synthetic DE checks for positive fitting coverage with production inclusion
  filters, and check that their artifacts reach the ordinary cell-type reports.
- For producer/consumer wiring, publication ownership, or failure-policy changes,
  run `make test-workflow CHECKS=failures`. Add `main-failures` for main-entry
  failure propagation, `main-handoffs` for DE handoffs, `main-selection` for
  tissue selection or `main-benchmark` for benchmark routing as applicable.
  Add scientific execution only for runtime changes the stubs cannot check.
- Keep configuration preflight fatal and ahead of scientific fan-out, including
  conversion. For changes to validation or its gates, use focused preflight/config
  unit tests and `make test-workflow CHECKS=preflight`; use the main stub failure check
  when the dependency barrier changes.
- For DE publication or staging changes, run `make test-workflow CHECKS=publication`
  and the focused scientific workflow when calculations or inputs also change.
- Verify task `.exitcode`, expected selections and published outputs against
  the current trace and manifests. Test a reused output directory when changing
  publication or report discovery so stale files cannot mask failures.
- For frontend changes, choose affected Vitest files with `make site-test-unit
  SITE_TEST_FILE=<path>` and, for browser behavior, a matching
  `make site-test-browser-focus SITE_BROWSER_FILTER=<journey>` or browser group.
  Use `make site-test site-test-browser` for shared release/data contracts or
  cross-view changes needing full coverage. Use `make site-test-workflow` for
  existing workflow outputs; do not replace the local site export just to test.
  `make site-build` validates it; `make site-export` replaces it.
- Run `make docs-check` after documentation or Make-target changes. Report checks
  run, their outcomes, and any relevant broader validation not performed.

## Study adapter evidence

- Keep source-backed field mappings concise; do not comment every mapping.
- Mark inferred values or transformations with an adjacent `# inferred:` comment,
  especially genome version and frozen/thawed status, and record the same
  assumption in study-configuration provenance. Do not present inferred metadata
  as reported facts.
