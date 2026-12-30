process SELECT_PROFILE_GENES {
    container params.python_image
    tag { "${tissue}/${slug}" }
    errorStrategy 'ignore'

    input:
    tuple val(tissue), val(slug), path(result_dir, stageAs: 'result')
    val top_n
    path selection_scripts

    output:
    tuple val(tissue), val(slug), path('genes.tsv'), emit: selection

    script:
    """
    python select_gene_profiles.py --result-dir result --top-n ${top_n} --output genes.tsv
    """

    stub:
    """
    # selected_top_n=${top_n}
    printf 'Test type\tTEST_GENE\n' > genes.tsv
    """
}

process PREPARE_GENE_PROFILE_MODEL {
    container params.python_image
    tag { "${tissue}/${slug}" }
    errorStrategy 'ignore'

    input:
    tuple val(tissue), val(slug), path(pseudobulk_input), val(cell_type)
    path pipeline_config
    path profile_script

    output:
    tuple val(tissue), val(slug), path('model'), emit: model

    script:
    """
    python ${profile_script} --input ${pseudobulk_input} --config ${pipeline_config} \\
      --cell-type '${cell_type.replace("'", "'\"'\"'")}' --prepare-model --output-dir model --cpus ${task.cpus}
    """

    stub:
    """
    mkdir model
    printf '%s\n' '{"test_only":true}' > model/manifest.json
    """
}

process FIT_GENE_PROFILE {
    container params.python_image
    tag { "${tissue}/${slug}/${gene_slug}" }
    errorStrategy 'ignore'
    publishDir { params.gene_profile_output ?: "${params.outdir}/analysis/per_gene" }, mode: 'copy', overwrite: true,
        saveAs: { filename ->
            if (!filename.startsWith('profiles/')) return null
            filename.substring('profiles/'.length())
        }

    input:
    tuple val(tissue), val(slug), path(pseudobulk_input),
        val(cell_type), val(gene), val(gene_slug), path(model_dir, stageAs: 'model'),
        path(per_type_de, stageAs: 'current_de')
    path pipeline_config
    path profile_script

    output:
    tuple val(tissue), val(slug), val(cell_type), val(gene_slug),
        path("profiles/${tissue}-${slug}/${gene_slug}/*"), emit: profile

    script:
    """
    python ${profile_script} --input ${pseudobulk_input} --config ${pipeline_config} \\
      --cell-type '${cell_type.replace("'", "'\"'\"'")}' --gene '${gene.replace("'", "'\"'\"'")}' \\
      --prepared-model model --no-render --output-dir profiles --differential-expression-dir current_de --cpus ${task.cpus}
    mkdir -p profiles/${tissue}-${slug}
    mv profiles/${slug}/${gene_slug} profiles/${tissue}-${slug}/
    """

    stub:
    def fail = params.stub_fail_gene && slug == 'failed-type' ? 'exit 17' : ''
    """
    ${fail}
    mkdir -p profiles/${tissue}-${slug}/${gene_slug}
    printf '%s\n' '{"gene":"${gene}","cell_type":"${cell_type}"}' > profiles/${tissue}-${slug}/${gene_slug}/fit_summary.json
    printf 'gene,estimate\n${gene},0.1\n' > profiles/${tissue}-${slug}/${gene_slug}/gene_age_result.csv
    """
}

process RENDER_GENE_PROFILE {
    container params.python_image
    tag { "${tissue}/${slug}/${gene_slug}" }
    errorStrategy 'ignore'
    publishDir { params.gene_profile_output ?: "${params.outdir}/analysis/per_gene" }, mode: 'copy', overwrite: true,
        saveAs: { filename ->
            if (!filename.startsWith('profiles/')) return null
            filename.substring('profiles/'.length())
        }

    input:
    tuple val(tissue), val(slug), val(cell_type), val(gene_slug),
        path(profile_files, stageAs: 'prepared/*')
    path profile_script
    path report_template

    output:
    path "profiles/${tissue}-${slug}/${gene_slug}/{report.html,executed.ipynb,report_render.log}", emit: reports

    script:
    """
    mkdir -p profiles/${tissue}-${slug}/${gene_slug}
    cp -aL prepared/. profiles/${tissue}-${slug}/${gene_slug}/
    python ${profile_script} --cell-type '${cell_type.replace("'", "'\"'\"'")}' --render-only \\
      --output-dir profiles/${tissue}-${slug}/${gene_slug} --template ${report_template}
    """

    stub:
    def fail = params.stub_fail_gene_report && slug == 'failed-type' ? 'exit 31' : ''
    """
    ${fail}
    mkdir -p profiles/${tissue}-${slug}/${gene_slug}
    printf '%s\n' '<html>Gene profile stub</html>' > profiles/${tissue}-${slug}/${gene_slug}/report.html
    printf '%s\n' '{}' > profiles/${tissue}-${slug}/${gene_slug}/executed.ipynb
    printf '%s\n' 'stub' > profiles/${tissue}-${slug}/${gene_slug}/report_render.log
    """
}

process COLLECT_PROFILE_DE_CONTEXT {
    container params.python_image
    errorStrategy 'ignore'
    tag { tissue }
    input:
    tuple val(tissue), val(slugs), path(result_dirs, stageAs: 'results/source??/*')
    path pipeline_config

    output:
    tuple val(tissue), path('current_de'), emit: context

    script:
    if (slugs.size() != result_dirs.size() || slugs.toSet().size() != slugs.size()) {
        error "Invalid DE context for ${tissue}: slugs and result directories must be unique and aligned"
    }
    def commands = (0..<slugs.size()).collect { i ->
        def slug = slugs[i].toString()
        if (!(slug ==~ /[a-z0-9]+(?:-[a-z0-9]+)*/)) error "Invalid DE cell-type slug: ${slug}"
        "mkdir -p current_de/${slug}/differential_expression\n" +
            "cp -a '${result_dirs[i]}'/. current_de/${slug}/differential_expression/"
    }.join('\n')
    """
    mkdir current_de
    ${commands}
    """

    stub:
    """
    mkdir current_de
    """
}
