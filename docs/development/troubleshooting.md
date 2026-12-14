# Troubleshooting a local run

[Documentation](../README.md) · [Entry points](orchestration.md#entry-points) · [Artifact dependencies](../reference/outputs.md#artifact-dependencies)

Start with the output directory from the command you ran. These checks read
existing results without scheduling tasks.

```bash
make workflow-failures OUTDIR=output/test
python3 -m scripts.show_workflow_failures --summary "output/test/provenance/workflows/<run>/summary.json"
```

The first command reads the latest invocation. Replace `<run>` in the second
with an archived directory name. The summary retains the full task and model
diagnostics even when the console truncates the list.
Open its adjacent `trace.tsv` and `nextflow.log`. Follow the trace's `workdir`
to `.command.sh`, `.command.err`, `.command.out` and `.exitcode`. If the console
reports an unexpected empty input, search the log for the first
`Session aborted` cause. Shutdown can trigger secondary channel errors.

| Symptom | Check first | Next step |
|---|---|---|
| Exit zero, missing branch | Compare the summary's command and task names with the [entry-point matrix](orchestration.md#entry-points). | Check the selected tissues, merge filenames and benchmark switch. For a composed **test** run, use the [inventory check](testing.md#running-and-verification) with the original selections. |
| Partial run, no obvious task error | Inspect `failed_tasks`, `partial_artifacts` and `analysis_failures` in the summary. DE can record a model error inside a successful task. | Look up the cell type and covariate in `run_metadata.json`. Check [model statuses](../analysis/differential-expression.md#model-status-and-partial-results) before retrying. |
| Old report still exists | Compare the current producer's files with the publication and the tissue manifest's failed entries. | After a successful rerun updates the manifest, use `make render-report-index OUTDIR=output/test` to refresh links. This command does not regenerate reports. |
| Cache miss | Compare the entry point, input paths, image tag and session ID with the previous invocation. | Keep the original work directory and cache. See [resuming a specific session](orchestration.md#sequential-clocks-and-resuming). Test targets run fresh. |
| Unexpected Docker rebuild | Inspect `make -n lint` and the file list in [image_context_hash.py](../../scripts/image_context_hash.py). Docker can reuse layers even when Make invokes a build. | Check for changed files in that image's build context. Use [local checks](README.md#local-development) during development. |
| Missing fixture or model | Check `test_data/`, `aifi_models/` and the selected output directory's `harmonization/reference/`. | Follow [input acquisition](../inputs/README.md). Generate only missing fixtures with `make test-data STUDIES=<study>`. Brain benchmarking during analysis reuses the trained model from core. |
| Standalone succeeds, composed run fails | Compare published inputs with the producer paths in the composed trace. | Check tissue prefixes and join keys. Run the matching [workflow check](testing.md#workflow-contract-checks) before repeating a scientific run. |
