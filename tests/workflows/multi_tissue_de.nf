nextflow.enable.dsl = 2

include { DIFFERENTIAL_EXPRESSION } from '../../workflows/differential_expression'

workflow {
    def root = file(params.project_dir)
    def fixture = file("${projectDir}/fixtures/pseudobulk.txt", checkIfExists: true)
    def pseudobulk_inputs = channel.of(
        tuple('blood', fixture),
        tuple('brain', fixture),
    )
    DIFFERENTIAL_EXPRESSION(
        pseudobulk_inputs,
        channel.value(file(root.resolve('config/pipeline.json'), checkIfExists: true)),
        channel.value(file(root.resolve('reports/differential_expression_report.py'), checkIfExists: true)),
        channel.value(file("${projectDir}/fixtures", checkIfExists: true)),
        false,
        true,
        true,
    )
}
