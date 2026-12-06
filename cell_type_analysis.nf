nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION } from './modules/configuration'
include { discoverTissueMerges; tissuesForStudies; tissueFromSlug } from './modules/tissue_inputs'

include { CELL_TYPE_ANALYSIS } from './workflows/cell_type_analysis'

include { parseCellTypeSelection; selectCellTypes; pairCellTypeInputs; tissueSlugPrefix; selectCellTypesAcrossTissues } from './modules/cell_type_selection'

include {
    SPLIT_CELL_TYPES
    ANALYSE_EXISTING_CELL_TYPE_SPLITS
    RENDER_CELL_TYPE_REPORTS
} from './modules/cell_type_analysis'

workflow {
    def selected_slugs = parseCellTypeSelection(params.cell_types)
    if (params.split_only && selected_slugs) {
        error '--cell_types and --split_only cannot be used together'
    }
    def root = file(params.project_dir)
    def pipeline_config_file = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def pipeline = new groovy.json.JsonSlurper().parse(pipeline_config_file)
    def selected_tissues = tissuesForStudies(root, pipeline, params.studies)
    def report_template = channel.value(file(root.resolve('reports/cell_type_report.py'), checkIfExists: true))

    def report_inputs = null
    def analysis_inputs = null
    def merged_input = null
    def models = null
    def merged_records = []
    if (params.cell_type_analysis_input) {
        if (!params.cell_type_input) {
            error '--cell_type_analysis_input requires --cell_type_input'
        }
        if (params.split_only) {
            error '--cell_type_analysis_input and --split_only cannot be used together'
        }
        def primitives = channel.fromPath(params.cell_type_input, checkIfExists: true)
            .map { primitive -> tuple(primitive.parent.name, primitive) }
        def analyses = channel.fromPath(
            params.cell_type_analysis_input, type: 'dir', checkIfExists: true,
        ).map { analysis_dir -> tuple(analysis_dir.parent.name, analysis_dir) }
        report_inputs = primitives.map { slug, path -> tuple('split', slug, path) }
            .mix(analyses.map { slug, path -> tuple('analysis', slug, path) })
            .collect(flat: false)
            .flatMap { entries ->
                def selection = pairCellTypeInputs(entries, [])
                if (selection.error) error(selection.error)
                def chosen = selectCellTypesAcrossTissues(selection.entries, selected_slugs)
                if (chosen.error) error(chosen.error)
                chosen.entries.collect { slug, primitive, analysis_dir ->
                    def tissue = tissueFromSlug(slug, pipeline)
                    if (!(tissue in selected_tissues)) return null
                    tuple(tissue, slug, primitive, analysis_dir)
                }
            }.filter { record -> record != null }
    } else if (params.cell_type_input) {
        if (params.split_only) {
            error '--cell_type_input and --split_only cannot be used together'
        }
        def primitives = channel.fromPath(params.cell_type_input, checkIfExists: true)
            .map { primitive -> tuple(primitive.parent.name, primitive) }
            .collect(flat: false)
            .flatMap { entries ->
                def selection = selectCellTypes(entries, [])
                if (selection.error) error(selection.error)
                def chosen = selectCellTypesAcrossTissues(selection.entries, selected_slugs)
                if (chosen.error) error(chosen.error)
                chosen.entries.collect { slug, primitive ->
                    def tissue = tissueFromSlug(slug, pipeline)
                    if (!(tissue in selected_tissues)) return null
                    tuple(tissue, slug, primitive)
                }
            }.filter { record -> record != null }
        analysis_inputs = primitives
    } else {
        merged_records = discoverTissueMerges(root, params.outdir, pipeline, 'single_cell_merged.h5ad', selected_tissues)
        if (selected_slugs) {
            def qualified_tissues = pipeline.tissues.keySet().collect { tissue -> tissue.toString() }
                .findAll { tissue -> selected_slugs.any { slug -> slug.startsWith("${tissue}-") } }
            if (qualified_tissues) {
                merged_records = merged_records.findAll { tissue, _input -> tissue in qualified_tissues }
            }
        }
        merged_input = channel.fromList(merged_records)
        if (!params.split_only) {
            def model_records = []
            merged_records.each { current_tissue, _input ->
                def reference_entry = pipeline.annotation_references.find { name, reference ->
                    (reference.tissue ?: name) == current_tissue
                }
                def reference = reference_entry?.value
                def model_paths = []
                if (reference?.kind == 'pretrained') {
                    def model_levels = reference.cell_type_model_levels ?: reference.model_keys.keySet()
                    model_paths = model_levels.collect { level ->
                        file(root.resolve(pipeline.models[reference.model_keys[level]] as String), checkIfExists: true)
                    }
                } else if (reference?.kind == 'train' && reference_entry) {
                    def model_path = file(params.outdir).resolve("harmonization/reference/${reference_entry.key}.pkl")
                    if (model_path.isFile()) model_paths = [file(model_path, checkIfExists: true)]
                }
                model_records << tuple(current_tissue, model_paths)
            }
            models = channel.fromList(model_records)
        }
    }
    def selected_inputs = report_inputs != null ? report_inputs : analysis_inputs
    def config_input = selected_inputs != null
        ? selected_inputs.toList().map { _inputs -> pipeline_config_file }
        : channel.value(pipeline_config_file)
    VALIDATE_CONFIGURATION(config_input, ['processing', 'cell_type_analysis'], [:], [])
    def pipeline_config = VALIDATE_CONFIGURATION.out.config
    if (analysis_inputs != null) {
        def tissue_records = pipeline.tissues.collect { tissue, specification ->
            tuple(tissue.toString(), specification.cell_type_column)
        }
        ANALYSE_EXISTING_CELL_TYPE_SPLITS(analysis_inputs, pipeline_config, channel.fromList(tissue_records))
        report_inputs = ANALYSE_EXISTING_CELL_TYPE_SPLITS.out.map { tissue, slug, primitive, analysis_dir ->
            tuple(tissue, slug, primitive, analysis_dir)
        }
    }
    if (merged_input != null) {
        if (params.split_only) {
            def split_inputs = merged_input.combine(pipeline_config).map { current_tissue, input, config ->
                def specification = pipeline.tissues[current_tissue]
                tuple(current_tissue, input, config, specification.cell_type_column, tissueSlugPrefix(current_tissue))
            }
            SPLIT_CELL_TYPES(split_inputs)
        } else {
            def de_records = merged_records.collectMany { current_tissue, _input ->
                def prefix = tissueSlugPrefix(current_tissue)
                def directories = file(params.outdir).resolve('analysis/per_type').listFiles()
                    ?.findAll { directory -> directory.isDirectory() && directory.name.startsWith(prefix) }
                    ?.collect { directory -> directory.resolve('differential_expression') }
                    ?.findAll { directory -> directory.isDirectory() } ?: []
                directories.collect { directory ->
                    tuple(current_tissue, directory.parent.name.substring(prefix.length()), directory)
                }
            }
            def tissue_specs = channel.fromList(merged_records.collect { current_tissue, _input ->
                def specification = pipeline.tissues[current_tissue]
                def prefix = tissueSlugPrefix(current_tissue)
                def qualified = selected_slugs.collect { slug -> slug.startsWith(prefix) ? slug : "${prefix}${slug}" }
                tuple(current_tissue, specification.cell_type_column, prefix, qualified)
            })
            CELL_TYPE_ANALYSIS(merged_input, pipeline_config, report_template, tissue_specs, models, channel.fromList(de_records))
        }
    }

    if (report_inputs != null) {
        def report_inputs_with_de = report_inputs.map { tissue, slug, primitive, analysis_dir ->
            def merged_de = file(
                "${params.outdir}/analysis/per_type/${slug}/differential_expression/merged.csv",
                checkIfExists: false,
            )
            def has_merged_de = merged_de.exists()
            def dependency = has_merged_de ? merged_de : pipeline_config_file
            def analysis_files = analysis_dir instanceof List ? analysis_dir
                : (analysis_dir.isDirectory() ? files("${analysis_dir}/*", checkIfExists: true) : [analysis_dir])
            tuple(tissue, slug, primitive, analysis_files, has_merged_de, dependency)
        }
        RENDER_CELL_TYPE_REPORTS(
            report_inputs_with_de,
            pipeline_config,
            report_template,
        )

    }
}
