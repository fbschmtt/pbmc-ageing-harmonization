nextflow.enable.dsl = 2

include { CELL_TYPE_ANALYSIS } from '../../workflows/cell_type_analysis'
include { tissueSlugPrefix; namespaceCellTypeSelection } from '../../modules/cell_type_selection'

workflow {
    def root = file(params.project_dir)
    def fixture = file("${projectDir}/fixtures/pseudobulk.txt", checkIfExists: true)
    def model = file("${projectDir}/fixtures/model.txt", checkIfExists: true)
    def deResult = file("${projectDir}/fixtures/de_result", checkIfExists: true)
    def pipeline = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def inputs = channel.of(
        tuple('blood', fixture),
        tuple('brain', fixture),
    )
    def specs = channel.of(
        tuple('blood', 'harmonized_celltype', tissueSlugPrefix('blood'), namespaceCellTypeSelection('blood', ['test-type'])),
        tuple('brain', 'harmonized_celltype', tissueSlugPrefix('brain'), []),
        tuple('unselected', 'harmonized_celltype', tissueSlugPrefix('unselected'), ['missing-type']),
    )
    def models = channel.of(
        tuple('blood', [model]),
        tuple('brain', [model]),
    )
    CELL_TYPE_ANALYSIS(
        inputs,
        channel.value(pipeline),
        channel.value(file(root.resolve('reports/cell_type_report.py'), checkIfExists: true)),
        specs,
        models,
        // Exercise both a matched per-type DE row and an unmatched tissue.
        channel.of(tuple('blood', 'test-type', deResult)),
    )
}
