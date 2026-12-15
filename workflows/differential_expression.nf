nextflow.enable.dsl = 2

include {
    LIST_PSEUDOBULK_CELL_TYPES
    RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION
    WRITE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_MANIFEST
    PUBLISH_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_ASSETS
    RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS
    ANALYSE_CELL_TYPE_DE_DIAGNOSTICS
    removePublishedDEReportFiles
} from '../modules/differential_expression'

workflow DIFFERENTIAL_EXPRESSION {
    take:
    pseudobulk_inputs // (tissue, pseudobulk H5AD)
    pipeline_config
    de_report_template
    go_enrichment_data
    de_test_mode
    synthetic_test_data
    allow_partial_results

    main:
    LIST_PSEUDOBULK_CELL_TYPES(pseudobulk_inputs, pipeline_config)
    def cell_types = LIST_PSEUDOBULK_CELL_TYPES.out.cell_types.flatMap { tissue, cell_type_file ->
        def records = cell_type_file.readLines().findAll { line -> line.trim() }.collect { line ->
            def fields = line.trim().split('\\t', 2)
            if (fields.size() != 2 || !fields[0] || !fields[1]) {
                error "Invalid pseudobulk cell-type index row for ${tissue}: ${line.inspect()}"
            }
            tuple(fields[0], fields[1])
        }
        if (!records) error "No cell types were listed for tissue ${tissue}"
        def group_key = groupKey(tissue, records.size())
        records.collect { slug, cell_type -> tuple(tissue, group_key, slug, cell_type) }
    }
    def fit_inputs = pseudobulk_inputs.combine(cell_types, by: 0)
        .combine(pipeline_config)
        .map { tissue, pseudobulk, group_key, slug, cell_type, config ->
            tuple(group_key, tissue, pseudobulk, config, slug, cell_type,
                de_test_mode, synthetic_test_data)
        }
    RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION(
        fit_inputs,
    )
    def grouped_results = RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION.out.results
        // Complete tissue groups can feed downstream profiles independently;
        // flush partial groups at channel close when an ignored DE fit failed.
        .groupTuple(by: 0, remainder: true)
        .map { group_key, tissues, slugs, result_dirs ->
            def tissue = group_key.getGroupTarget()
            if (tissues.any { result_tissue -> result_tissue != tissue }) {
                error "Grouped DE results contain multiple tissues for ${tissue}"
            }
            tuple(tissue, slugs, result_dirs)
        }
    def manifest_inputs = pseudobulk_inputs.combine(grouped_results, by: 0)
        .combine(pipeline_config)
        .map { tissue, pseudobulk, _slugs, result_dirs, config ->
            tuple(tissue, pseudobulk, config, result_dirs,
                de_test_mode, synthetic_test_data, allow_partial_results)
        }
    WRITE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_MANIFEST(
        manifest_inputs,
    )
    def report_results = RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION.out.results
        .map { _group_key, tissue, slug, result_dir -> tuple(tissue, slug, result_dir) }
    ANALYSE_CELL_TYPE_DE_DIAGNOSTICS(
        report_results,
        pipeline_config,
        go_enrichment_data,
    )
    def report_inputs = report_results.join(
        ANALYSE_CELL_TYPE_DE_DIAGNOSTICS.out.diagnostics, by: [0, 1],
    )
    RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS(
        report_inputs,
        pipeline_config,
        de_report_template,
    )
    def publication_inputs = report_inputs.join(
        RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS.out.reports,
        by: [0, 1], remainder: true,
    ).filter { row -> row[0] != null && row[2] != null }
        .map { tissue, slug, result_dir, diagnostics, reports ->
            def has_report = reports != null
            if (!has_report) removePublishedDEReportFiles(tissue, slug)
            tuple(tissue, slug, result_dir, diagnostics, has_report, has_report ? reports : diagnostics)
        }
    PUBLISH_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_ASSETS(publication_inputs)

    emit:
    models = report_results
    models_by_tissue = grouped_results
    per_type = WRITE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_MANIFEST.out.per_type
    combined = WRITE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_MANIFEST.out.results
    reports = RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS.out.reports
}
