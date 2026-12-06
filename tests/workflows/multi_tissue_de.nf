nextflow.enable.dsl = 2

include { GENERATE_SYNTHETIC_PSEUDOBULK } from '../../modules/synthetic_inputs'
include { DIFFERENTIAL_EXPRESSION } from '../../workflows/differential_expression'

workflow {
    def root = file(params.project_dir)
    def config = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def synthetic_inputs = channel.fromList(['blood', 'brain'])
        .combine(channel.value(config))
    GENERATE_SYNTHETIC_PSEUDOBULK(synthetic_inputs)
    DIFFERENTIAL_EXPRESSION(
        GENERATE_SYNTHETIC_PSEUDOBULK.out.pseudobulk,
        channel.value(config),
        channel.value(file(root.resolve('reports/differential_expression_report.py'), checkIfExists: true)),
        channel.value(file("${projectDir}/fixtures", checkIfExists: true)),
        false,
        true,
        true,
    )
}
