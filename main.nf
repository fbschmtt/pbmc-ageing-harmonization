nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION; clockOptions; profileCountError } from './modules/configuration'

include { CORE } from './workflows/core'
include { DIFFERENTIAL_EXPRESSION } from './workflows/differential_expression'
include { CELL_TYPE_ANALYSIS } from './workflows/cell_type_analysis'
include { INTEGRATION_BENCHMARK } from './workflows/integration_benchmark'
include { TOP_GENE_PROFILES } from './workflows/gene_profiles'
include { AGE_CLOCKS } from './workflows/age_clocks'
include { GENERATE_SYNTHETIC_PSEUDOBULK } from './modules/synthetic_inputs'
include { parseCellTypeSelection; cellTypeSpecs; selectCellTypeMerges } from './modules/cell_type_selection'
include { discoverTissueMerges; tissuesForStudies; benchmarkModelPath; existingBenchmarkInputs } from './modules/tissue_inputs'

workflow {
    def mode = params.mode.toString()
    if (!(mode in ['harmonization', 'analysis', 'full'])) {
        error "Unknown --mode '${mode}'. Choose harmonization, analysis, or full."
    }
    if (mode != 'harmonization' && params.top_age_gene_count != null) {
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
    def top_age_gene_count = params.top_age_gene_count != null ? params.top_age_gene_count : settings.differential_expression?.top_age_gene_count
    // Nextflow rejects null value channels before preflight can report a missing setting.
    // The configuration validator rejects this placeholder before any task can use it.
    if (top_age_gene_count == null) top_age_gene_count = 0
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
    def single_records = []
    if (mode == 'analysis') {
        def selected_tissues = tissuesForStudies(root, settings, params.studies)
        single_records = discoverTissueMerges(root, params.outdir, settings, 'single_cell_merged.h5ad', selected_tissues)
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
            top_age_gene_count, root,
        )
        def requested_cell_types = parseCellTypeSelection(params.cell_types)
        def tissue_spec_records = cellTypeSpecs(settings.tissues, requested_cell_types)
        def cell_tissues = tissue_spec_records.collect { record -> record[0] }
        def cell_merges = null
        if (mode == 'analysis') {
            // Validate known inputs synchronously. An ifEmpty handler can mask
            // the actual input error when Nextflow closes channels on abort.
            cell_merges = channel.fromList(selectCellTypeMerges(single_records, tissue_spec_records, requested_cell_types))
        } else {
            cell_merges = single_cell.filter { tissue, _input -> tissue in cell_tissues }
                .ifEmpty { error "No single-cell merges for requested cell types: ${requested_cell_types}" }
        }
        def tissue_specs = channel.fromList(tissue_spec_records)
        def cell_type_models = channel.empty()
        settings.annotation_references.each { reference_name, reference ->
            def tissue = reference.tissue ?: reference_name
            if (!(tissue in cell_tissues)) return
            if (mode == 'analysis' && !single_records.any { record -> record[0] == tissue }) return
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
            cell_merges,
            config,
            channel.value(file(root.resolve('reports/cell_type_report.py'), checkIfExists: true)),
            tissue_specs,
            cell_type_models,
            DIFFERENTIAL_EXPRESSION.out.models,
        )
        if (switches.run_clocks) {
            def clock_inputs = switches.synthetic_analysis ? de_inputs : pseudobulks
            AGE_CLOCKS(clock_inputs, config, params.clock_cell_type ?: '', root)
        }
        if (switches.run_benchmark) {
            def benchmark_settings = settings.integration_benchmark.tissues
            def benchmark_inputs = null
            if (mode == 'analysis') {
                benchmark_inputs = channel.fromList(existingBenchmarkInputs(root, params.outdir, settings, single_records))
            } else {
                // Trained references must come from this run's core tasks, never a previous publication.
                def eligible = single_cell.filter { tissue, _input -> benchmark_settings.containsKey(tissue) }
                def pretrained = eligible.filter { tissue, _input ->
                    settings.annotation_references[benchmark_settings[tissue].reference].kind == 'pretrained'
                }.map { tissue, input ->
                    tuple(tissue, input, benchmarkModelPath(root, params.outdir, settings, tissue))
                }
                def trained = eligible.filter { tissue, _input ->
                    settings.annotation_references[benchmark_settings[tissue].reference].kind == 'train'
                }.map { tissue, input -> tuple(benchmark_settings[tissue].reference, tissue, input) }
                    .join(reference_models, by: 0)
                    .map { _name, tissue, input, model, _report -> tuple(tissue, input, model) }
                benchmark_inputs = pretrained.mix(trained)
            }
            INTEGRATION_BENCHMARK(
                benchmark_inputs, config,
                settings.integration_benchmark.methods,
                channel.value(file(root.resolve('reports/integration_benchmark_report.py'), checkIfExists: true)),
            )
        }
    }
}
