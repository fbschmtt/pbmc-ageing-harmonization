# Development and Make targets

[Documentation](../README.md)

## Local development

For quick iterations with Python 3.12, use the repository's `.venv`.
The local targets use the same installation rule as `make install`, so the
first run installs the pinned dependencies from `requirements.dev.lock`.

```bash
make lint-local
make test-unit-local PYTEST_ARGS="tests/test_shards.py -k overlap"
```

For final checks use `make lint` and `make test-unit` with the same
`PYTEST_ARGS` in the locked Docker image. Run `make docs-check` for docs or
Make changes. Use `make help` to list targets.

## Where defaults belong

Track analysis choices that affect sample selection, statistical methods,
interpretation or scientific output in `config/pipeline.json`, with shared
validation and provenance. All entry points should resolve the same configured
default; avoid copying its value into Make, Nextflow and Python. Preserve a
focused-run override when useful: an unset, empty or `auto` Make variable uses
the tracked setting, while an explicit value takes precedence for that run.
Validate effective values before scientific fan-out and record them in the
appropriate run artifacts.

Keep execution and developer controls in Make or Nextflow: output paths,
executor profiles, image tags, worker counts, resume flags, explicit run
selections, and test-only fixtures and reduced grids. Some existing age-clock
settings remain in Make while their direct and composed entry points are reviewed;
do not assume their relocation is behavior preserving without checking all routes.

## Workflow environment

Make builds and selects the locked Docker images. Nextflow schedules scientific
tasks and caches successful production tasks; test aliases run fresh. The
default test study selection is `aida25,cima,terekhova26`. Override it with
`STUDIES=<comma-separated-list>`; `STUDIES=all` selects all available fixtures.
`make test-data` creates missing 200-cell fixtures under `test_data/` and does
not alter `input_data/`. Set `TEST_DATA_OVERWRITE=true` to refresh them.

## Development guides

- [Entry points and caching](orchestration.md#entry-points)
- [Choose tests by code area](test-map.md) and [run focused checks](testing.md)
- [Troubleshooting](troubleshooting.md)
- [Adding a study](studies.md)
