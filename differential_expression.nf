nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION } from './modules/configuration'
include { GENERATE_SYNTHETIC_PSEUDOBULK } from './modules/synthetic_inputs'

include {
    RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS
    ANALYSE_CELL_TYPE_DE_DIAGNOSTICS
} from './modules/differential_expression'

include { DIFFERENTIAL_EXPRESSION } from './workflows/differential_expression'

workflow {
    def root = file(params.project_dir)
    def pipeline_file = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def settings = new groovy.json.JsonSlurper().parse(pipeline_file)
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
            def tissue = params.tissue ?: settings.default_tissue ?: 'blood'
            def name = result_dir.parent.name
            def prefix = "${tissue}-"
            def slug = name.startsWith(prefix) ? name.substring(prefix.length()) : name
            tuple(tissue, slug, result_dir)
        }
        ANALYSE_CELL_TYPE_DE_DIAGNOSTICS(report_inputs, pipeline_config, go_enrichment_data)
        RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS(
            report_inputs.join(ANALYSE_CELL_TYPE_DE_DIAGNOSTICS.out.diagnostics, by: [0, 1]),
            pipeline_config,
            de_report_template,
        )
    } else {
        def pseudobulk_inputs
        if (params.synthetic_tissues) {
            def requested_text = params.synthetic_tissues.toString().trim()
            def configured_tissues = settings.tissues.keySet().collect { tissue -> tissue.toString() }
            def selected_tissues = requested_text.split(',').collect { tissue -> tissue.trim() }
                .findAll { tissue -> tissue }
            def duplicates = selected_tissues.groupBy { tissue -> tissue }
                .findAll { _tissue, values -> values.size() > 1 }.keySet()
            def unknown = selected_tissues.findAll { tissue -> tissue !in configured_tissues }
            if (duplicates) error "Duplicate synthetic tissues requested: ${duplicates.sort()}"
            if (unknown) error "Unknown synthetic tissues: ${unknown.sort()}. Configured tissues: ${configured_tissues.sort()}"
            if (!selected_tissues) error '--synthetic_tissues must be a comma-separated tissue list'
            def synthetic_inputs = channel.fromList(selected_tissues).combine(pipeline_config)
            GENERATE_SYNTHETIC_PSEUDOBULK(synthetic_inputs)
            pseudobulk_inputs = GENERATE_SYNTHETIC_PSEUDOBULK.out.pseudobulk
        } else if (params.pseudobulk_input) {
            def tissue = params.tissue ?: settings.default_tissue ?: 'blood'
            pseudobulk_inputs = channel.value(tuple(tissue,
                file(params.pseudobulk_input, checkIfExists: true)))
        } else {
            def requested_text = params.tissues?.toString()?.trim() ?: 'all'
            def configured_tissues = settings.tissues.keySet().collect { tissue -> tissue.toString() }
            def selected_tissues = requested_text == 'all'
                ? configured_tissues
                : requested_text.split(',').collect { tissue -> tissue.trim() }.findAll { tissue -> tissue }
            def duplicates = selected_tissues.groupBy { tissue -> tissue }
                .findAll { _tissue, values -> values.size() > 1 }.keySet()
            def unknown = selected_tissues.findAll { tissue -> tissue !in configured_tissues }
            if (duplicates) error "Duplicate tissues requested: ${duplicates.sort()}"
            if (unknown) error "Unknown tissues: ${unknown.sort()}. Configured tissues: ${configured_tissues.sort()}"
            if (!selected_tissues) error '--tissues must be all or a comma-separated tissue list'
            def merged_root = file(root.resolve(params.outdir as String)).resolve('harmonization/merged')
            def records = []
            def missing = []
            selected_tissues.each { tissue ->
                def specification = settings.tissues[tissue]
                def prefix = specification.merge_artifact_prefix != null
                    ? specification.merge_artifact_prefix.toString()
                    : "${tissue}_"
                def path = merged_root.resolve("${prefix}pseudobulk_merged.h5ad")
                if (!path.exists() && tissue == 'blood' && prefix == 'blood_') {
                    def legacy_path = merged_root.resolve('pseudobulk_merged.h5ad')
                    if (legacy_path.exists()) path = legacy_path
                }
                if (path.exists()) records << tuple(tissue, file(path, checkIfExists: true))
                else missing << path
            }
            if (requested_text != 'all' && missing) {
                error "Missing pseudobulk merges for requested tissues:\n  ${missing.join('\n  ')}"
            }
            missing.each { path -> log.warn "Skipping tissue without a pseudobulk merge: ${path}" }
            if (!records) error "No pseudobulk merges are available for tissues '${requested_text}'"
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
