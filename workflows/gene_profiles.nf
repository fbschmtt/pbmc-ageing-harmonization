nextflow.enable.dsl = 2

include { COLLECT_PROFILE_DE_CONTEXT; SELECT_PROFILE_GENES; PREPARE_GENE_PROFILE_MODEL; FIT_GENE_PROFILE; RENDER_GENE_PROFILE } from '../modules/gene_profiles'

workflow GENE_PROFILES {
    take:
    pseudobulk_input
    pipeline_config
    requests
    per_type_de
    profile_script
    report_template

    main:
    // Also guard direct requests and the extra verification gene, which can
    // arrive outside a ranked selection. Keep the stream open per tissue.
    def owners = [:]
    def profile_records = requests.filter { tissue, slug, cell_type, gene, gene_slug ->
        def destination = "${tissue}-${slug}/${gene_slug}".toString()
        def owner = tuple(cell_type, gene)
        def previous = owners.putIfAbsent(destination, owner)
        if (previous != null && previous != owner) {
            error "Conflicting gene profiles for ${destination}: ${previous} and ${owner}"
        }
        previous == null
    }
    def model_requests = profile_records.map { tissue, slug, cell_type, _gene, _gene_slug ->
        tuple(tissue, slug, cell_type)
    }.unique()
    def model_inputs = pseudobulk_input.combine(model_requests, by: 0)
        .map { tissue, pseudobulk, slug, cell_type -> tuple(tissue, slug, pseudobulk, cell_type) }
    PREPARE_GENE_PROFILE_MODEL(model_inputs, pipeline_config, profile_script)
    def fit_requests = pseudobulk_input.combine(profile_records, by: 0)
        .map { tissue, pseudobulk, slug, cell_type, gene, gene_slug ->
            tuple(tissue, slug, pseudobulk, cell_type, gene, gene_slug)
        }
        .combine(PREPARE_GENE_PROFILE_MODEL.out.model, by: [0, 1])
        .combine(per_type_de, by: 0)
        .map { tissue, slug, pseudobulk, cell_type, gene, gene_slug, model_dir, de_context ->
            tuple(tissue, slug, pseudobulk, cell_type, gene, gene_slug, model_dir, de_context)
        }
    FIT_GENE_PROFILE(
        fit_requests, pipeline_config, profile_script,
    )
    RENDER_GENE_PROFILE(FIT_GENE_PROFILE.out.profile, profile_script, report_template)

    emit:
    data = FIT_GENE_PROFILE.out.profile
    reports = RENDER_GENE_PROFILE.out.reports
}

workflow TOP_GENE_PROFILES {
    take:
    pseudobulk_input
    pipeline_config
    de_results
    grouped_de_results
    top_n
    root

    main:
    // The DE workflow emits each completed tissue group as soon as its fits
    // finish, and flushes incomplete groups after ignored fit failures.
    def de_by_tissue = grouped_de_results.map { tissue, slugs, directories ->
        tuple(tissue, slugs, directories)
    }
    COLLECT_PROFILE_DE_CONTEXT(de_by_tissue, pipeline_config)
    SELECT_PROFILE_GENES(de_results, top_n, channel.value([
        file(root.resolve('scripts/select_gene_profiles.py'), checkIfExists: true),
        file(root.resolve('scripts/profile_top_age_genes.py'), checkIfExists: true),
    ]))
    def selected_requests = SELECT_PROFILE_GENES.out.selection.flatMap { tissue, slug, selection ->
        selection.readLines().findAll { line -> line.trim() }.collect { line ->
            def fields = line.split('\t', -1)
            if (fields.size() != 2) error "Invalid gene selection row: ${line}"
            def gene_slug = fields[1].toLowerCase().replaceAll(/[^a-z0-9]+/, '-').replaceAll(/^-|-$/, '') ?: 'unnamed'
            tuple(tissue, slug, fields[0], fields[1], gene_slug)
        }
    }
    def requests = params.verify_gene_profile
        ? selected_requests.mix(channel.of(tuple(
            'blood', 'cd14-monocyte', 'CD14 monocyte',
            'SYNTH_AGE_MARKER_1', 'synth-age-marker-1',
        ))).unique()
        : selected_requests
    GENE_PROFILES(
        pseudobulk_input, pipeline_config, requests, COLLECT_PROFILE_DE_CONTEXT.out.context,
        channel.value(file(root.resolve('scripts/profile_gene.py'), checkIfExists: true)),
        channel.value(file(root.resolve('reports/gene_profile_report.py'), checkIfExists: true)),
    )

    emit:
    data = GENE_PROFILES.out.data
    reports = GENE_PROFILES.out.reports
}
