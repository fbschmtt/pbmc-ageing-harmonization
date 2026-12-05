nextflow.enable.dsl = 2

include { SPLIT_CELL_TYPES; ANALYSE_CELL_TYPE; RENDER_CELL_TYPE_REPORT; WRITE_CELL_TYPE_MANIFEST } from '../modules/cell_type_analysis'
include { selectCellTypes; tissueSlugPrefix } from '../modules/cell_type_selection'

workflow CELL_TYPE_ANALYSIS {
    take:
    merged_inputs // (tissue, merged H5AD)
    pipeline_config
    report_template
    tissue_specs // (tissue, split_by, slug_prefix, selected_slugs)
    models // (tissue, model paths)
    de_results

    main:
    def split_inputs = merged_inputs.join(tissue_specs, by: 0)
        .combine(pipeline_config)
        .map { tissue, merged_input, split_by, slug_prefix, _selected, config ->
            tuple(tissue, merged_input, config, split_by, slug_prefix)
        }
    SPLIT_CELL_TYPES(split_inputs)
    def split_entries = SPLIT_CELL_TYPES.out.split.flatMap { tissue, primitives, _manifest ->
        primitives.collect { primitive -> tuple(tissue, primitive.baseName, primitive) }
    }
    def all_split_entries = split_entries.toList().map { entries -> [entries: entries] }
    def all_tissue_specs = tissue_specs.toList().map { entries -> [entries: entries] }
    def selected_entries = all_split_entries.combine(all_tissue_specs).flatMap { entry_box, spec_box ->
        def entries = entry_box.entries
        def selected = []
        spec_box.entries.each { tissue, split_by, _prefix, selected_slugs ->
            def tissue_entries = entries.findAll { entry -> entry[0] == tissue }
            if (!tissue_entries) return
            def selection = selectCellTypes(
                tissue_entries.collect { entry -> [entry[1], entry[2]] }, selected_slugs, true,
            )
            if (selection.error) error(selection.error)
            selection.entries.each { entry -> selected << tuple(tissue, entry[0], entry[1], split_by) }
        }
        selected
    }
    def analysis_inputs = selected_entries.combine(pipeline_config)
        .map { tissue, slug, primitive, split_by, config -> tuple(tissue, slug, primitive, split_by, config) }
    ANALYSE_CELL_TYPE(analysis_inputs)
    def current_de = de_results.toList().map { records ->
        [by_tissue_and_slug: records.collectEntries { tissue, slug, directory ->
            def prefix = tissueSlugPrefix(tissue)
            def base_slug = slug.startsWith(prefix) ? slug.substring(prefix.length()) : slug
            [("${tissue}::${base_slug}"): directory.resolve('merged.csv')]
        }]
    }
    def reports_with_config = selected_entries.join(ANALYSE_CELL_TYPE.out.analysis, by: [0, 1])
        .combine(current_de).combine(pipeline_config).combine(report_template)
        .map { tissue, slug, primitive, _split_by, analysis_dir, de_box, config, template ->
            def prefix = tissueSlugPrefix(tissue)
            def base_slug = slug.startsWith(prefix) ? slug.substring(prefix.length()) : slug
            def merged_de = de_box.by_tissue_and_slug["${tissue}::${base_slug}"]
            def available = merged_de != null && merged_de.exists()
            tuple(tissue, slug, primitive, analysis_dir, available, available ? merged_de : config, config, template)
        }
    RENDER_CELL_TYPE_REPORT(reports_with_config)

    def merged_box = merged_inputs.toList().map { entries -> [entries: entries] }
    def split_box = SPLIT_CELL_TYPES.out.split.toList().map { entries -> [entries: entries] }
    def selected_box = selected_entries.toList().map { entries -> [entries: entries] }
    def analysed_box = ANALYSE_CELL_TYPE.out.analysis.toList().map { entries -> [entries: entries] }
    def report_box = RENDER_CELL_TYPE_REPORT.out.toList().map { entries -> [entries: entries] }
    def model_box = models.toList().map { entries -> [entries: entries] }
    def manifest_inputs = merged_box.combine(split_box).combine(selected_box).combine(analysed_box)
        .combine(report_box).combine(model_box).combine(pipeline_config)
        .flatMap { merged, splits, selected, analysed, reports, model_records, config ->
            merged.entries.collect { tissue, merged_input ->
                def split = splits.entries.find { entry -> entry[0] == tissue }
                def model_record = model_records.entries.find { entry -> entry[0] == tissue }
                if (split == null || model_record == null) {
                    error("Missing split or annotation-model record for tissue ${tissue}")
                }
                def selected_for_tissue = selected.entries.findAll { entry -> entry[0] == tissue }
                def analysed_for_tissue = analysed.entries.findAll { entry -> entry[0] == tissue }
                def reports_for_tissue = reports.entries.findAll { entry -> entry[0] == tissue }
                tuple(
                    tissue,
                    reports_for_tissue.collect { entry -> entry[2] },
                    split[2],
                    analysed_for_tissue.collect { entry -> entry[1].toString() },
                    selected_for_tissue.collect { entry -> entry[1].toString() },
                    merged_input,
                    config,
                    model_record[1],
                )
            }
        }
    WRITE_CELL_TYPE_MANIFEST(manifest_inputs)

    emit:
    reports = RENDER_CELL_TYPE_REPORT.out
    manifest = WRITE_CELL_TYPE_MANIFEST.out
}
