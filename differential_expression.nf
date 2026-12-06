nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION } from './modules/configuration'
include { GENERATE_SYNTHETIC_PSEUDOBULK } from './modules/synthetic_inputs'
include { discoverTissueMerges; tissuesForStudies } from './modules/tissue_inputs'

include {
    RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS
    ANALYSE_CELL_TYPE_DE_DIAGNOSTICS
} from './modules/differential_expression'

include { DIFFERENTIAL_EXPRESSION } from './workflows/differential_expression'

workflow {
    def root = file(params.project_dir)
    def pipeline_file = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def settings = new groovy.json.JsonSlurper().parse(pipeline_file)
    def selected_tissues = tissuesForStudies(root, settings, params.studies)
    VALIDATE_CONFIGURATION(channel.value(pipeline_file), ['differential_expression', 'cell_type_analysis'], [:], [])
    def pipeline_config = VALIDATE_CONFIGURATION.out.config
    def de_report_template = channel.value(
        file(root.resolve('reports/differential_expression_report.py'), checkIfExists: true)
    )
    def go_enrichment_data = channel.value(
        file(root.resolve('input_data/go'), checkIfExists: true)
    )
    if (params.per_type_de_dir) {
        def report_glob = params.de_cell_type
            ? "${params.per_type_de_dir}/${params.de_cell_type}/differential_expression"
            : "${params.per_type_de_dir}/*/differential_expression"
        def report_inputs = channel.fromPath(
            report_glob,
            type: 'dir',
            checkIfExists: true,
        ).map { result_dir ->
            def name = result_dir.parent.name
            def matching_tissues = settings.tissues.keySet().collect { tissue -> tissue.toString() }
                .findAll { tissue -> name.startsWith("${tissue}-") }
                .sort { left, right -> right.size() <=> left.size() }
            if (!matching_tissues) error "Per-type directory lacks a configured tissue prefix: ${name}"
            def tissue = matching_tissues.first()
            if (!(tissue in selected_tissues)) return null
            def slug = name.substring(tissue.size() + 1)
            tuple(tissue, slug, result_dir)
        }.filter { record -> record != null }
        ANALYSE_CELL_TYPE_DE_DIAGNOSTICS(report_inputs, pipeline_config, go_enrichment_data)
        RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS(
            report_inputs.join(ANALYSE_CELL_TYPE_DE_DIAGNOSTICS.out.diagnostics, by: [0, 1]),
            pipeline_config,
            de_report_template,
        )
    } else {
        def pseudobulk_inputs
        if (params.synthetic_de_test) {
            def configured_tissues = selected_tissues
            def synthetic_inputs = channel.fromList(configured_tissues).combine(pipeline_config)
            GENERATE_SYNTHETIC_PSEUDOBULK(synthetic_inputs)
            pseudobulk_inputs = GENERATE_SYNTHETIC_PSEUDOBULK.out.pseudobulk
        } else {
            def records = discoverTissueMerges(root, params.outdir, settings, 'pseudobulk_merged.h5ad', selected_tissues)
            pseudobulk_inputs = channel.fromList(records)
        }
        def de_test_mode = params.de_test_mode as boolean
        def synthetic_test_data = params.de_synthetic_test_data as boolean
        def allow_partial_results = params.allow_partial_results as boolean
        DIFFERENTIAL_EXPRESSION(
            pseudobulk_inputs, pipeline_config, de_report_template,
            go_enrichment_data, de_test_mode, synthetic_test_data, allow_partial_results,
        )
    }
}
