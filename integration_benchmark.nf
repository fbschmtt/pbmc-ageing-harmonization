nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION } from './modules/configuration'
include { discoverTissueMerges; tissuesForStudies; existingBenchmarkInputs } from './modules/tissue_inputs'

include { INTEGRATION_BENCHMARK } from './workflows/integration_benchmark'

workflow {
    def root = file(params.project_dir)
    def pipeline_file = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def pipeline = new groovy.json.JsonSlurper().parse(pipeline_file)
    def selected_tissues = tissuesForStudies(root, pipeline, params.studies)
    VALIDATE_CONFIGURATION(channel.value(pipeline_file), ['processing', 'integration_benchmark'], [:], [])
    def merges = discoverTissueMerges(root, params.outdir, pipeline, 'single_cell_merged.h5ad', selected_tissues)
    def benchmark_inputs = existingBenchmarkInputs(root, params.outdir, pipeline, merges)
    INTEGRATION_BENCHMARK(
        channel.fromList(benchmark_inputs),
        VALIDATE_CONFIGURATION.out.config,
        pipeline.integration_benchmark.methods,
        channel.value(file(root.resolve('reports/integration_benchmark_report.py'), checkIfExists: true)),
    )
}
