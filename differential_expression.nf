nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION } from './modules/configuration'
include { GENERATE_SYNTHETIC_PSEUDOBULK } from './modules/synthetic_inputs'
include { discoverTissueMerges; tissuesForStudies; tissueFromSlug } from './modules/tissue_inputs'

include {
    RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS
    ANALYSE_CELL_TYPE_DE_DIAGNOSTICS
    PUBLISH_DE_REPORT_REFRESH
    removePublishedDEReportFiles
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
        def requested = params.de_cell_type?.toString()
        def qualified = requested && settings.tissues.keySet().any { tissue -> requested.startsWith("${tissue}-") }
        def targets = qualified ? [requested] : selected_tissues.collect { tissue -> "${tissue}-${requested}".toString() }
        def report_inputs = channel.fromPath(
            "${params.per_type_de_dir}/*/differential_expression", type: 'dir', checkIfExists: true,
        ).map { result_dir ->
            def name = result_dir.parent.name
            if (requested && !(name in targets)) return null
            def tissue = tissueFromSlug(name, settings)
            if (!(tissue in selected_tissues)) return null
            def slug = name.substring(tissue.size() + 1)
            tuple(tissue, slug, result_dir)
        }.ifEmpty { error "No DE results for ${requested ?: 'selected studies'} under ${params.per_type_de_dir}" }
        ANALYSE_CELL_TYPE_DE_DIAGNOSTICS(report_inputs, pipeline_config, go_enrichment_data)
        def diagnostics = ANALYSE_CELL_TYPE_DE_DIAGNOSTICS.out.diagnostics
        RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS(
            report_inputs.join(diagnostics, by: [0, 1]), pipeline_config, de_report_template,
        )
        PUBLISH_DE_REPORT_REFRESH(
            diagnostics.join(RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS.out.reports,
                by: [0, 1], remainder: true)
                .map { tissue, slug, files, reports ->
                    if (reports == null) removePublishedDEReportFiles(tissue, slug)
                    tuple(tissue, slug, files, reports ?: [])
                },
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
