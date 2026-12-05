# Input data

This directory holds immutable study inputs and shared analysis resources.
Expected paths and provenance are declared in `config/studies.json` and
`config/input_sources.json`; files themselves are ignored by Git.

The current development workspace may contain downsampled expression objects
at their production paths. They are for adapter development, not production
analysis. Generated smoke-test fixtures are separate and live under
`test_data/`; conversions are generated under `cache/`.

See the [input acquisition guide](../docs/inputs/README.md) and
[input catalog](../docs/inputs/files.md) for source links, exact paths,
integrity checks, manual access steps, and metadata notes. `input_data/go/`
contains pipeline-wide enrichment resources acquired with
`make download-gene-set-inputs`.
