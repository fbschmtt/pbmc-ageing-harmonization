# Development and Make targets

[Documentation](../README.md)

## Local development

Install the repository-local development environment and run the fast checks:

```bash
make install
make lint test-unit docs-check
```

Python 3.12 matches the pinned environment. Runtime and report dependencies are
defined by `requirements.lock`; development tools are added by
`requirements.dev.lock`. Keep the virtual environment in the repository's
`.venv` and use Make rather than installing project dependencies globally.

## Workflow environment

Make builds and selects the locked Docker images. Nextflow schedules scientific
tasks and caches successful production tasks; test aliases run fresh. The
default test study selection is `aida25,cima,terekhova26`. Override it with
`STUDIES=<comma-separated-list>`; `STUDIES=all` selects all available fixtures.
`make test-data` creates missing 200-cell fixtures under `test_data/` and does
not alter `input_data/`. Set `TEST_DATA_OVERWRITE=true` to refresh them.

## Choose a check

Use the [code-to-test map](test-map.md) to locate focused checks and the
[testing guide](testing.md) to choose validation scope. Documentation-only
changes need `make docs-check`. Workflow contracts are grouped under
`make test-workflow CHECKS=<name>` and kept outside `make verify` to avoid
repeated Nextflow startup. `make verify` is the full code, frontend and composed
test-workflow check; reserve it for release validation or changes that cross
several branches.

Use `make help` for current public Make entry points. Production workflow modes,
caching, tissue dispatch, and failure handling are documented in
[workflow orchestration](orchestration.md). Study adapters and source evidence
are covered in [adding a study](studies.md).
