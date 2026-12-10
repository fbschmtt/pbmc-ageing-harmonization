nextflow.enable.dsl = 2

include {
    RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION
    ANALYSE_CELL_TYPE_DE_DIAGNOSTICS
    RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS
    PUBLISH_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_ASSETS
} from '../../modules/differential_expression'

workflow {
    def pipeline_config_path = file("${launchDir}/config/pipeline.json", checkIfExists: true)
    def pipeline_config = channel.value(pipeline_config_path)
    def fixture = file("${projectDir}/fixtures/pseudobulk.txt", checkIfExists: true)
    def go_fixture = channel.value(file("${projectDir}/fixtures", checkIfExists: true))
    def template = channel.value(file("${launchDir}/reports/differential_expression_report.py", checkIfExists: true))
    RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION(
        channel.of(tuple(groupKey('blood', 1), 'blood', fixture, pipeline_config_path,
            'test-type', 'Test type', false, true)),
    )
    def results = RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION.out.results
        .map { _group_key, tissue, slug, directory -> tuple(tissue, slug, directory) }
    ANALYSE_CELL_TYPE_DE_DIAGNOSTICS(
        results, pipeline_config, go_fixture,
    )
    def report_inputs = results.join(ANALYSE_CELL_TYPE_DE_DIAGNOSTICS.out.diagnostics, by: [0, 1])
    RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS(report_inputs, pipeline_config, template)
    PUBLISH_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_ASSETS(
        report_inputs.join(RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS.out.reports, by: [0, 1])
            .map { tissue, slug, result_dir, diagnostics, reports ->
                tuple(tissue, slug, result_dir, diagnostics, true, reports)
            },
    )
}
