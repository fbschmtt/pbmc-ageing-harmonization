nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION } from './modules/configuration'

include { INTEGRATION_BENCHMARK } from './workflows/integration_benchmark'

workflow {
    def root = file(params.project_dir)
    if (!params.merged_input) error 'Provide --merged_input'
    def pipeline_file = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def pipeline = new groovy.json.JsonSlurper().parse(pipeline_file)
    def tissue = params.tissue ?: pipeline.default_tissue ?: 'blood'
    def benchmark_tissue = pipeline.integration_benchmark.tissues[tissue]
    if (!benchmark_tissue) error "No integration benchmark configured for tissue '${tissue}'"
    def reference = pipeline.annotation_references[benchmark_tissue.reference]
    def model_path = reference.kind == 'pretrained'
        ? root.resolve(pipeline.models[reference.model_keys[benchmark_tissue.prediction_label]] as String)
        : root.resolve("${params.outdir}/harmonization/reference/${benchmark_tissue.reference}.pkl")
    VALIDATE_CONFIGURATION(channel.value(pipeline_file), ['processing', 'integration_benchmark'], [:], [])
    INTEGRATION_BENCHMARK(
        channel.value(tuple(tissue, file(params.merged_input, checkIfExists: true), file(model_path, checkIfExists: true))),
        VALIDATE_CONFIGURATION.out.config,
        pipeline.integration_benchmark.methods,
        channel.value(file(root.resolve('reports/integration_benchmark_report.py'), checkIfExists: true)),
    )
}
