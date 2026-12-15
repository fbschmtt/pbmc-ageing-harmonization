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
        def blood_records = records.findAll { record -> record[0].toString() == 'blood' }
        if (blood_records.size() != 1) {
            error "Age-clock fitting currently requires exactly one blood pseudobulk input; found ${blood_records.size()}. Brain-only clock fitting is unsupported."
        }
        blood_records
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
    AGGREGATE_AGE_CLOCKS(
        FIT_AGE_CLOCK.out.model.toList().map { records -> tuple(records.collect { record -> record[0] }, records.collect { record -> record[1] }) },
        FIT_AGE_CLOCK.out.status.toList(),
        LIST_CLOCK_CELL_TYPES.out.expected.toList().map { records ->
            records.collectMany { _tissue, expected -> new groovy.json.JsonSlurper().parse(expected) }
        },
        false, clock_script,
        channel.value(file(root.resolve('reports/age_clock_cross_type_report.py'), checkIfExists: true)),
    )

    emit:
    models = FIT_AGE_CLOCK.out.model
    reports = RENDER_AGE_CLOCK.out.reports
    summary = AGGREGATE_AGE_CLOCKS.out.summary
}
