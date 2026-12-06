nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION } from './modules/configuration'

include { CELL_TYPE_ANALYSIS } from './workflows/cell_type_analysis'

include { parseCellTypeSelection; selectCellTypes; pairCellTypeInputs; tissueSlugPrefix; namespaceCellTypeSelection } from './modules/cell_type_selection'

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
    def tissue = params.tissue ?: pipeline.default_tissue ?: 'blood'
    def slug_prefix = tissueSlugPrefix(tissue)
    selected_slugs = namespaceCellTypeSelection(tissue, selected_slugs)
    def tissue_spec = pipeline.tissues[tissue]
    if (!tissue_spec) error "Unknown tissue '${tissue}' in pipeline configuration"
    def reference_entry = pipeline.annotation_references.find { name, reference ->
        (reference.tissue ?: name) == tissue
    }
    def reference = reference_entry?.value

    def report_template = channel.value(file(root.resolve('reports/cell_type_report.py'), checkIfExists: true))

    def report_inputs = null
    def analysis_inputs = null
    def merged_input = null
    def models = null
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
                def selection = pairCellTypeInputs(entries, selected_slugs)
                if (selection.error) error(selection.error)
                selection.entries
            }
    } else if (params.cell_type_input) {
        if (params.split_only) {
            error '--cell_type_input and --split_only cannot be used together'
        }
        def primitives = channel.fromPath(params.cell_type_input, checkIfExists: true)
            .map { primitive -> tuple(primitive.parent.name, primitive) }
            .collect(flat: false)
            .flatMap { entries ->
                def selection = selectCellTypes(entries, selected_slugs)
                if (selection.error) error(selection.error)
                selection.entries
            }
        analysis_inputs = primitives
    } else {
        if (!params.merged_input) {
            error 'Provide --merged_input, for example output/harmonization/merged/blood_single_cell_merged.h5ad'
        }
        merged_input = channel.value(tuple(tissue, file(params.merged_input, checkIfExists: true)))
        if (!params.split_only) {
            def model_paths = []
            if (reference?.kind == 'pretrained') {
                def model_levels = reference.cell_type_model_levels ?: reference.model_keys.keySet()
                model_paths = model_levels.collect { level ->
                    def model_key = reference.model_keys[level]
                    file(root.resolve(pipeline.models[model_key] as String), checkIfExists: true)
                }
            } else if (reference?.kind == 'train' && reference_entry) {
                def model_path = file(params.outdir).resolve("harmonization/reference/${reference_entry.key}.pkl")
                if (model_path.isFile()) model_paths = [file(model_path, checkIfExists: true)]
            }
            models = channel.value(tuple(tissue, model_paths))
        }
    }
    def selected_inputs = report_inputs != null ? report_inputs : analysis_inputs
    def config_input = selected_inputs != null
        ? selected_inputs.toList().map { _inputs -> pipeline_config_file }
        : channel.value(pipeline_config_file)
    VALIDATE_CONFIGURATION(config_input, ['processing', 'cell_type_analysis'], [:], [])
    def pipeline_config = VALIDATE_CONFIGURATION.out.config
    if (analysis_inputs != null) {
        ANALYSE_EXISTING_CELL_TYPE_SPLITS(analysis_inputs, pipeline_config, tissue, tissue_spec.cell_type_column)
        report_inputs = ANALYSE_EXISTING_CELL_TYPE_SPLITS.out
    }
    if (merged_input != null) {
        if (params.split_only) {
            def split_inputs = merged_input.combine(pipeline_config).map { current_tissue, input, config ->
                tuple(current_tissue, input, config, tissue_spec.cell_type_column, slug_prefix)
            }
            SPLIT_CELL_TYPES(split_inputs)
        } else {
            def de_directories = channel.fromPath(
                "${params.outdir}/analysis/per_type/*/differential_expression", type: 'dir', checkIfExists: false,
            )
            def de_results = de_directories.toList().map { directories ->
                tuple(tissue, directories.collect { directory -> directory.parent.name }, directories)
            }
            def tissue_specs = channel.value(tuple(
                tissue, tissue_spec.cell_type_column, slug_prefix, selected_slugs,
            ))
            CELL_TYPE_ANALYSIS(merged_input, pipeline_config, report_template, tissue_specs, models, de_results)
        }
    }

    if (report_inputs != null) {
        def report_inputs_with_de = report_inputs.map { slug, primitive, analysis_dir ->
            def merged_de = file(
                "${params.outdir}/analysis/per_type/${slug}/differential_expression/merged.csv",
                checkIfExists: false,
            )
            def has_merged_de = merged_de.exists()
            def dependency = has_merged_de ? merged_de : pipeline_config_file
            def analysis_files = analysis_dir instanceof List ? analysis_dir
                : (analysis_dir.isDirectory() ? files("${analysis_dir}/*", checkIfExists: true) : [analysis_dir])
            tuple(slug, primitive, analysis_files, has_merged_de, dependency)
        }
        RENDER_CELL_TYPE_REPORTS(
            report_inputs_with_de,
            pipeline_config,
            report_template,
            tissue,
        )

    }
}
