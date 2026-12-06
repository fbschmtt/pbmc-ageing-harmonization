nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION; clockOptions; profileCountError } from './modules/configuration'

include { CORE } from './workflows/core'
include { DIFFERENTIAL_EXPRESSION } from './workflows/differential_expression'
include { CELL_TYPE_ANALYSIS } from './workflows/cell_type_analysis'
include { INTEGRATION_BENCHMARK } from './workflows/integration_benchmark'
include { TOP_GENE_PROFILES } from './workflows/gene_profiles'
include { AGE_CLOCKS } from './workflows/age_clocks'
include { GENERATE_SYNTHETIC_PSEUDOBULK } from './modules/synthetic_inputs'
include { parseCellTypeSelection; tissueSlugPrefix } from './modules/cell_type_selection'
include { discoverTissueMerges; tissuesForStudies } from './modules/tissue_inputs'

workflow {
    def mode = params.mode.toString()
    if (!(mode in ['harmonization', 'analysis', 'full'])) {
        error "Unknown --mode '${mode}'. Choose harmonization, analysis, or full."
    }
    if (mode != 'harmonization') {
        def problem = profileCountError(params.top_age_gene_count)
        if (problem) error(problem)
    }
    def switches = [:]
    [run_benchmark: mode == 'full', run_clocks: false, merge_single_cell: false,
     synthetic_analysis: false, allow_partial_results: false].each { name, default_value ->
        def value = params[name]
        if (value != null && !(value.toString() in ['true', 'false'])) {
            error "--${name} must be true or false."
        }
        // CLI values such as `--run_clocks false` can arrive as strings.
        switches[name] = value == null ? default_value : value.toString().toBoolean()
    }
    def root = file(params.project_dir)
    def pipeline_file = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def settings = new groovy.json.JsonSlurper().parse(pipeline_file)
    def sections = mode == 'harmonization' ? ['processing'] : ['processing', 'cell_type_analysis', 'differential_expression']
    if (mode != 'harmonization' && switches.run_benchmark) sections << 'integration_benchmark'
    if (mode != 'harmonization' && switches.run_clocks) sections << 'age_clock'
    def registries = mode == 'analysis' ? [] : [settings.studies_config, settings.obs_schema,
        settings.input_sources, 'config/studies.schema.json', 'config/input_sources.schema.json']
        .collect { name -> file(root.resolve(name as String), checkIfExists: true) }
    VALIDATE_CONFIGURATION(channel.value(pipeline_file), sections,
        mode != 'harmonization' && switches.run_clocks ? clockOptions(params) : [:], registries)
    def config = VALIDATE_CONFIGURATION.out.config
    def single_cell = null
    def pseudobulks = null
    def reference_models = channel.empty()
    if (mode == 'analysis') {
        def selected_tissues = tissuesForStudies(root, settings, params.studies)
        def single_records = discoverTissueMerges(root, params.outdir, settings, 'single_cell_merged.h5ad', selected_tissues)
        def pseudo_records = discoverTissueMerges(root, params.outdir, settings, 'pseudobulk_merged.h5ad', selected_tissues)
        single_cell = channel.fromList(single_records)
        pseudobulks = channel.fromList(pseudo_records)
    } else {
        CORE(root, mode == 'full' || switches.merge_single_cell, config)
        single_cell = CORE.out.single_cell
        pseudobulks = CORE.out.pseudobulks
        reference_models = CORE.out.reference
    }
    if (mode != 'harmonization') {
        def de_inputs = pseudobulks
        if (switches.synthetic_analysis) {
            def synthetic_tissue_inputs = channel.fromList(
                settings.tissues.keySet().collect { tissue -> tissue.toString() },
            ).combine(config)
            GENERATE_SYNTHETIC_PSEUDOBULK(synthetic_tissue_inputs)
            de_inputs = GENERATE_SYNTHETIC_PSEUDOBULK.out.pseudobulk
        }
        DIFFERENTIAL_EXPRESSION(
            de_inputs, config,
            channel.value(file(root.resolve('reports/differential_expression_report.py'), checkIfExists: true)),
            channel.value(file(root.resolve('input_data/go'), checkIfExists: true)),
            false, switches.synthetic_analysis, switches.allow_partial_results,
        )
        TOP_GENE_PROFILES(
            de_inputs, config, DIFFERENTIAL_EXPRESSION.out.models,
            DIFFERENTIAL_EXPRESSION.out.models_by_tissue,
            params.top_age_gene_count as int, root,
        )
        def requested_cell_types = parseCellTypeSelection(params.cell_types)
        def configured_tissues = settings.tissues.keySet().collect { tissue -> tissue.toString() }
        def tissue_spec_records = settings.tissues.collect { tissue, specification ->
            def slug_prefix = tissueSlugPrefix(tissue)
            def tissue_selection = requested_cell_types.findAll { slug ->
                slug.startsWith(slug_prefix) || !configured_tissues.any { other -> slug.startsWith("${other}-") }
            }.collect { slug -> slug.startsWith(slug_prefix) ? slug : "${slug_prefix}${slug}" }
            tuple(
                tissue,
                specification.cell_type_column,
                slug_prefix,
                tissue_selection,
            )
        }
        if (requested_cell_types) {
            tissue_spec_records = tissue_spec_records.findAll { record -> record[3] }
        }
        def tissue_specs = channel.fromList(tissue_spec_records)
        def cell_type_models = channel.empty()
        settings.annotation_references.each { reference_name, reference ->
            def tissue = reference.tissue ?: reference_name
            if (reference.kind == 'pretrained') {
                def model_levels = reference.cell_type_model_levels ?: reference.model_keys.keySet()
                def model_paths = model_levels.collect { level ->
                    def model_key = reference.model_keys[level]
                    file(root.resolve(settings.models[model_key] as String), checkIfExists: true)
                }
                cell_type_models = cell_type_models.mix(channel.value(tuple(tissue, model_paths)))
            } else if (mode == 'analysis') {
                cell_type_models = cell_type_models.mix(channel.value(tuple(tissue, [])))
            } else {
                cell_type_models = cell_type_models.mix(reference_models
                    .filter { name, _model, _report -> name == reference_name }
                    .map { _name, model, _report -> tuple(tissue, [model]) })
            }
        }
        CELL_TYPE_ANALYSIS(
            single_cell,
            config,
            channel.value(file(root.resolve('reports/cell_type_report.py'), checkIfExists: true)),
            tissue_specs,
            cell_type_models,
            DIFFERENTIAL_EXPRESSION.out.models,
        )
        if (switches.run_clocks) {
            // Age clocks are blood-only; AGE_CLOCKS selects blood from the
            // available pseudobulk inputs and ignores other tissues.
            def clock_inputs = switches.synthetic_analysis ? de_inputs : pseudobulks
            AGE_CLOCKS(clock_inputs, config, params.clock_cell_type ?: '', root)
        }
        if (switches.run_benchmark) {
            def benchmark_settings = settings.integration_benchmark.tissues
            def benchmark_model_records = channel.empty()
            benchmark_settings.each { tissue, benchmark_spec ->
                def reference = settings.annotation_references[benchmark_spec.reference]
                if (reference.kind == 'pretrained') {
                    def model_path = root.resolve(settings.models[reference.model_keys[benchmark_spec.prediction_label]] as String)
                    benchmark_model_records = benchmark_model_records.mix(
                        channel.value(tuple(tissue, file(model_path, checkIfExists: true)))
                    )
                } else {
                    benchmark_model_records = benchmark_model_records.mix(
                        reference_models
                            .filter { name, _model, _report -> name == benchmark_spec.reference }
                            .map { _name, model, _report -> tuple(tissue, model) }
                    )
                }
            }
            def benchmark_inputs = single_cell
                .filter { tissue, _input -> benchmark_settings.containsKey(tissue) }
                .join(benchmark_model_records, by: 0)
                .map { tissue, input, model -> tuple(tissue, input, model) }
            INTEGRATION_BENCHMARK(
                benchmark_inputs, config,
                settings.integration_benchmark.methods,
                channel.value(file(root.resolve('reports/integration_benchmark_report.py'), checkIfExists: true)),
            )
        }
    }
}
