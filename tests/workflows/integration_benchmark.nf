nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION } from '../../modules/configuration'
include { INTEGRATION_BENCHMARK } from '../../workflows/integration_benchmark'

workflow {
    def root = file(params.project_dir)
    def pipeline_file = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def pipeline = new groovy.json.JsonSlurper().parse(pipeline_file)
    VALIDATE_CONFIGURATION(channel.value(pipeline_file), ['processing', 'integration_benchmark'], [:], [])
    def placeholder = file(root.resolve('README.md'), checkIfExists: true)
    def benchmark_inputs = channel.of(
        tuple('blood', placeholder, file(root.resolve(pipeline.models.aifi_l2), checkIfExists: true)),
        tuple('brain', placeholder, file(root.resolve(pipeline.models.aifi_l2), checkIfExists: true)),
    )
    INTEGRATION_BENCHMARK(
        benchmark_inputs,
        VALIDATE_CONFIGURATION.out.config,
        pipeline.integration_benchmark.methods,
        channel.value(file(root.resolve('reports/integration_benchmark_report.py'), checkIfExists: true)),
    )
}
