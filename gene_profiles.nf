nextflow.enable.dsl = 2

include { VALIDATE_CONFIGURATION; profileCountError } from './modules/configuration'
include { discoverTissueMerges; tissueFromSlug; tissuesForStudies } from './modules/tissue_inputs'

include { TOP_GENE_PROFILES; GENE_PROFILES } from './workflows/gene_profiles'

workflow {
    if (!params.profile_gene && params.top_age_gene_count != null) {
        def problem = profileCountError(params.top_age_gene_count)
        if (problem) error(problem)
    }
    def root = file(params.project_dir)
    def pipeline_file = file(root.resolve('config/pipeline.json'), checkIfExists: true)
    def settings = new groovy.json.JsonSlurper().parse(pipeline_file)
    def top_age_gene_count = params.top_age_gene_count != null ? params.top_age_gene_count : settings.differential_expression?.top_age_gene_count
    // Nextflow rejects null value channels before preflight can report a missing setting.
    // The configuration validator rejects this placeholder before any task can use it.
    if (top_age_gene_count == null) top_age_gene_count = 0
    def selected_tissues = tissuesForStudies(root, settings, params.studies)
    VALIDATE_CONFIGURATION(channel.value(pipeline_file), ['differential_expression'], [:], [])
    def config = VALIDATE_CONFIGURATION.out.config
    def pseudobulk_records = params.synthetic_input
        ? [['blood', file(params.synthetic_input, checkIfExists: true)]]
        : discoverTissueMerges(root, params.outdir, settings, 'pseudobulk_merged.h5ad', selected_tissues)
    def input = channel.fromList(pseudobulk_records)
    def de_root = file(params.per_type_de_dir ?: "${params.outdir}/analysis/per_type", checkIfExists: false)
    def context = input.map { tissue, _path -> tuple(
        tissue, de_root.exists() ? de_root : file(root.resolve('config'), checkIfExists: true),
    ) }
    if (params.profile_gene) {
        if (!params.profile_cell_type) error '--profile_gene requires --profile_cell_type'
        def requested = params.profile_cell_type.toString()
        def label = requested
        def gene = params.profile_gene.toString()
        def normalized = label.toLowerCase().replaceAll(/[^a-z0-9]+/, '-').replaceAll(/^-|-$/, '') ?: 'unnamed'
        def gene_slug = gene.toLowerCase().replaceAll(/[^a-z0-9]+/, '-').replaceAll(/^-|-$/, '') ?: 'unnamed'
        def available_dirs = de_root.exists() ? de_root.listFiles()?.findAll { path ->
            path.isDirectory() && path.resolve('differential_expression').isDirectory()
        } ?: [] : []
        def matching_dirs = available_dirs.findAll { path ->
            path.name == requested || path.name == requested.toLowerCase() || path.name.endsWith("-${normalized}")
        }
        matching_dirs = matching_dirs.findAll { path -> tissueFromSlug(path.name, settings) in selected_tissues }
        if (!matching_dirs) error "No per-type DE result matches '${requested}' under ${de_root}"
        def requests = matching_dirs.collect { path ->
            def slug = path.name
            def tissue = tissueFromSlug(slug, settings)
            tuple(tissue, slug.substring(tissue.size() + 1), label, gene, gene_slug)
        }
        GENE_PROFILES(
            input, config, channel.fromList(requests), context,
            channel.value(file(root.resolve('scripts/profile_gene.py'), checkIfExists: true)),
            channel.value(file(root.resolve('reports/gene_profile_report.py'), checkIfExists: true)),
        )
    } else {
        def model_dirs = channel.fromPath("${de_root}/*/differential_expression", type: 'dir', checkIfExists: true)
        def models = model_dirs.map { directory ->
            def slug = directory.parent.name
            tuple(tissueFromSlug(slug, settings), slug.substring(slug.indexOf('-') + 1), directory)
        }
        def grouped_models = model_dirs.map { directory ->
            def slug = directory.parent.name
            tuple(tissueFromSlug(slug, settings), slug, directory)
        }.groupTuple(by: 0).map { tissue, slugs, dirs ->
            tuple(tissue, slugs.collect { slug -> slug.substring(slug.indexOf('-') + 1) }, dirs)
        }
        TOP_GENE_PROFILES(
            input, config, models, grouped_models, top_age_gene_count, root,
        )
    }
}
