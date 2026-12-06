nextflow.enable.dsl = 2

include { DIFFERENTIAL_EXPRESSION } from '../../workflows/differential_expression'

include { GENE_PROFILES } from '../../workflows/gene_profiles'
include { AGE_CLOCKS } from '../../workflows/age_clocks'
include { CELL_TYPE_ANALYSIS } from '../../workflows/cell_type_analysis'

workflow {
    def root = file(params.project_dir)
    def fixture_file = file("${projectDir}/fixtures/pseudobulk.txt", checkIfExists: true)
    // Include a brain input to verify that mixed-tissue clock runs select blood.
    def fixture = channel.of(tuple('blood', fixture_file), tuple('brain', fixture_file))
    def blood_fixture = channel.value(tuple('blood', fixture_file))
    def config = channel.value(file(root.resolve('config/pipeline.json'), checkIfExists: true))
    DIFFERENTIAL_EXPRESSION(
        blood_fixture, config,
        channel.value(file(root.resolve('reports/differential_expression_report.py'), checkIfExists: true)),
        channel.value(file("${projectDir}/fixtures", checkIfExists: true)), false, true, true,
    )
    GENE_PROFILES(
        blood_fixture, config,
        channel.of(
            tuple('blood', 'test-type', 'Test type', 'TEST_GENE', 'test-gene'),
            tuple('blood', 'failed-type', 'Failed type', 'TEST_GENE', 'test-gene'),
        ),
        channel.of(tuple('blood', file("${projectDir}/fixtures", checkIfExists: true))),
        channel.value(file(root.resolve('scripts/profile_gene.py'), checkIfExists: true)),
        channel.value(file(root.resolve('reports/gene_profile_report.py'), checkIfExists: true)),
    )
    AGE_CLOCKS(fixture, config, '', root)
    CELL_TYPE_ANALYSIS(
        channel.value(tuple('blood', fixture_file)), config,
        channel.value(file(root.resolve('reports/cell_type_report.py'), checkIfExists: true)),
        channel.value(tuple('blood', 'harmonized_celltype', '', [])),
        channel.value(tuple('blood', [file("${projectDir}/fixtures/model.txt", checkIfExists: true)])),
        channel.empty(),
    )
}
