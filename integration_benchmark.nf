nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION } from './modules/configuration'
include { discoverTissueMerges; tissuesForStudies } from './modules/tissue_inputs'

include { INTEGRATION_BENCHMARK } from './workflows/integration_benchmark'

workflow {
    def root = file(params.project_dir)
    def pipeline_file = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def pipeline = new groovy.json.JsonSlurper().parse(pipeline_file)
    def selected_tissues = tissuesForStudies(root, pipeline, params.studies)
    VALIDATE_CONFIGURATION(channel.value(pipeline_file), ['processing', 'integration_benchmark'], [:], [])
    def benchmark_inputs = discoverTissueMerges(root, params.outdir, pipeline, 'single_cell_merged.h5ad', selected_tissues)
        .findAll { tissue, _input -> pipeline.integration_benchmark.tissues.containsKey(tissue) }
        .collect { tissue, input ->
            def benchmark_tissue = pipeline.integration_benchmark.tissues[tissue]
            def reference = pipeline.annotation_references[benchmark_tissue.reference]
            def model_path = reference.kind == 'pretrained'
                ? root.resolve(pipeline.models[reference.model_keys[benchmark_tissue.prediction_label]] as String)
                : root.resolve("${params.outdir}/harmonization/reference/${benchmark_tissue.reference}.pkl")
            tuple(tissue, input, file(model_path, checkIfExists: true))
        }
    if (!benchmark_inputs) error 'No configured integration benchmark has an available single-cell merge'
    INTEGRATION_BENCHMARK(
        channel.fromList(benchmark_inputs),
        VALIDATE_CONFIGURATION.out.config,
        pipeline.integration_benchmark.methods,
        channel.value(file(root.resolve('reports/integration_benchmark_report.py'), checkIfExists: true)),
    )
}
