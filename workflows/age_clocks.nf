nextflow.enable.dsl = 2

include { LIST_CLOCK_CELL_TYPES; FIT_AGE_CLOCK; RENDER_AGE_CLOCK; PUBLISH_AGE_CLOCK; AGGREGATE_AGE_CLOCKS } from '../modules/age_clocks'

workflow AGE_CLOCKS {
    take:
    pseudobulk_input
    pipeline_config
    selection
    root

    main:
    def clock_inputs = pseudobulk_input.toList().flatMap { records ->
        def unsupported = records.findAll { tissue, _input -> !(tissue in ['blood', 'brain']) }
        if (unsupported) error "Unsupported age-clock tissues: ${unsupported.collect { record -> record[0] }}"
        def selected = records.findAll { tissue, _input ->
            !selection || (selection.startsWith('brain-') ? tissue == 'brain' : tissue == 'blood')
        }
        if (!selected) error "No pseudobulk input matches clock selection '${selection}'"
        if (selected.collect { record -> record[0] }.unique().size() != selected.size()) error 'Duplicate age-clock pseudobulk tissue inputs'
        selected
    }
    LIST_CLOCK_CELL_TYPES(
        clock_inputs, pipeline_config, selection,
        channel.value(file(root.resolve('scripts/list_clock_cell_types.py'), checkIfExists: true)),
    )
    def types = LIST_CLOCK_CELL_TYPES.out.types.flatMap { tissue, type_file ->
        type_file.readLines().findAll { line -> line.trim() }.collect { line ->
            def fields = line.trim().split('\t', 2)
            tuple(tissue, fields[0], fields[1])
        }
    }
    def clock_script = channel.value(file(root.resolve('scripts/clock_task.py'), checkIfExists: true))
    def fit_inputs = clock_inputs.combine(types, by: 0)
        .map { tissue, input, slug, cell_type -> tuple(tissue, input, slug, cell_type, input.toString()) }
    FIT_AGE_CLOCK(fit_inputs, pipeline_config, clock_script)
    RENDER_AGE_CLOCK(
        FIT_AGE_CLOCK.out.model,
        channel.value(file(root.resolve('reports/age_clock_report.py'), checkIfExists: true)),
        channel.value(file(root.resolve('reports/age_clock_comparison_report.py'), checkIfExists: true)),
    )
    // A failed render leaves the successful fit available, without stale reports.
    def publication = FIT_AGE_CLOCK.out.model.join(RENDER_AGE_CLOCK.out.bundle, remainder: true)
        .map { slug, model, rendered -> tuple(slug, rendered ?: model) }
    PUBLISH_AGE_CLOCK(publication)
    def aggregate_inputs = LIST_CLOCK_CELL_TYPES.out.expected.toList().map { records -> [records: records] }
        .combine(FIT_AGE_CLOCK.out.model.toList().map { records -> [records: records] })
        .combine(FIT_AGE_CLOCK.out.status.toList().map { records -> [records: records] })
        .flatMap { expected_box, model_box, status_box ->
            expected_box.records.collect { tissue, expected ->
                def models = model_box.records
                def statuses = status_box.records
                def tissue_models = models.findAll { slug, _model -> tissue == 'brain' ? slug.startsWith('brain-') : !slug.startsWith('brain-') }
                def tissue_statuses = statuses.findAll { status_tissue, _status -> status_tissue == tissue }.collect { _tissue, status -> status }
                tuple(tissue, tissue_models.collect { record -> record[0] }, tissue_models.collect { record -> record[1] }, tissue_statuses,
                    new groovy.json.JsonSlurper().parse(expected))
            }
        }
    AGGREGATE_AGE_CLOCKS(
        aggregate_inputs, false, clock_script,
        channel.value(file(root.resolve('reports/age_clock_cross_type_report.py'), checkIfExists: true)),
    )

    emit:
    models = FIT_AGE_CLOCK.out.model
    reports = RENDER_AGE_CLOCK.out.reports
    summary = AGGREGATE_AGE_CLOCKS.out.summary
}
