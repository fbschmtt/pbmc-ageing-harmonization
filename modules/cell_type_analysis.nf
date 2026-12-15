process SPLIT_CELL_TYPES {
    tag 'split merged single-cell H5AD'
    publishDir "${params.outdir}/analysis/per_type", mode: 'copy', overwrite: true,
        saveAs: { filename ->
            filename.endsWith('.h5ad')
                ? "${filename.tokenize('/').last().replace('.h5ad', '')}/split.h5ad"
                : null
        }

    input:
    tuple val(tissue), path(merged_input), path(pipeline_config), val(split_by), val(slug_prefix)

    output:
    tuple val(tissue), path('cell_types/*.h5ad'), path('cell_types.json'), emit: split

    script:
    """
    ageing-cell-type split --input ${merged_input} --output-dir cell_types --manifest cell_types.json \\
      --config ${pipeline_config} --tissue ${tissue} --split-by ${split_by} --slug-prefix '${slug_prefix}'
    """

    stub:
    def test_types = ['test-type', 'failed-type'].collect { slug -> "${slug_prefix}${slug}" }
    def test_files = test_types.collect { slug -> "cell_types/${slug}.h5ad" }.join(' ')
    def test_manifest = groovy.json.JsonOutput.toJson([
        cell_types: test_types.collect { slug ->
            [slug: slug, cell_type: slug.endsWith('test-type') ? 'Test type' : 'Failed type']
        },
    ]).replace("'", "'\"'\"'")
    """
    mkdir cell_types
    touch ${test_files}
    printf '%s\n' '${test_manifest}' > cell_types.json
    """
}

process ANALYSE_CELL_TYPE {
    tag { slug }
    errorStrategy 'ignore'
    publishDir "${params.outdir}/analysis/per_type", mode: 'copy', overwrite: true,
        saveAs: { filename -> "${slug}/analysis/${filename.tokenize('/').last()}" }

    input:
    tuple val(tissue), val(slug), path(primitive), val(split_by), path(pipeline_config)

    output:
    tuple val(tissue), val(slug), path("${slug}/*"), emit: analysis

    script:
    """
    mkdir -p ${slug}
    ageing-cell-type analyse --input ${primitive} --output-dir ${slug} --config ${pipeline_config} \\
      --tissue ${tissue} --split-by ${split_by}
    """

    stub:
    def fail = params.stub_fail_all_cell_types || (params.stub_fail_cell_type && slug == 'failed-type') ? 'exit 23' : ''
    """
    ${fail}
    mkdir -p ${slug}
    touch ${slug}/analysis.h5ad
    printf '%s\n' '{"status":"complete","cell_type":"Test type","aifi_l1_parent":"Monocyte","n_cells":50,"n_clusters":2}' > ${slug}/report.json
    """
}

workflow ANALYSE_EXISTING_CELL_TYPE_SPLITS {
    take:
    primitives // (tissue, slug, primitive)
    pipeline_config
    tissue_specs // (tissue, split_by)

    main:
    def inputs = primitives.join(tissue_specs, by: 0)
        .combine(pipeline_config)
        .map { current_tissue, slug, primitive, current_split_by, config ->
            tuple(current_tissue, slug, primitive, current_split_by, config)
        }
    ANALYSE_CELL_TYPE(inputs)

    emit:
    primitives.join(ANALYSE_CELL_TYPE.out.analysis.map { tissue, slug, directory -> tuple(tissue, slug, directory) }, by: [0, 1])
}

def isCellTypeReportFile(name) {
    name in ['report.html', 'executed.ipynb', 'site-assets.json', 'site-assets', 'received_merged_de.csv']
}

def removePublishedCellTypeReportFiles(slug) {
    def destination = file(params.outdir).resolve("analysis/per_type/${slug}/analysis")
    ['report.html', 'executed.ipynb', 'site-assets.json', 'site-assets', 'received_merged_de.csv'].each { name ->
        def artifact = destination.resolve(name).toFile()
        if (artifact.exists()) {
            def removed = artifact.isDirectory() ? artifact.deleteDir() : artifact.delete()
            if (!removed && artifact.exists()) error "Could not remove stale cell-type report artifact ${artifact}"
        }
    }
}

def cellTypeReportInputs(report_inputs, pipeline_config, report_template) {
    report_inputs.combine(pipeline_config).combine(report_template)
        .map { tissue, slug, primitive, analysis_files, de_directory, config, template ->
            // Rendering failures are ignored, so clear prior report-owned files first.
            removePublishedCellTypeReportFiles(slug)
            def merged_de_input = de_directory == null ? null : de_directory.resolve('merged.csv')
            def has_merged_de = merged_de_input != null && merged_de_input.isFile()
            // Only a standalone render from another directory must publish the analysis too.
            def destination = file(params.outdir).resolve("analysis/per_type/${slug}/analysis")
            def external_analysis = params.cell_type_analysis_input && analysis_files.first().parent != destination
            def inputs = analysis_files.findAll { path -> !isCellTypeReportFile(path.name) }
            tuple(tissue, slug, primitive, inputs, external_analysis, has_merged_de,
                has_merged_de ? merged_de_input : config, config, template)
        }
}

def cellTypeReportDirectories(outputs) {
    // The manifest reads the complete task directory, independent of asynchronous publication.
    outputs.map { tissue, slug, paths ->
        tuple(tissue, slug, paths.find { path -> path.name == 'report.html' }.parent)
    }
}

workflow RENDER_CELL_TYPE_REPORTS {
    take:
    report_inputs // (tissue, slug, primitive, analysis files, candidate DE directory)
    pipeline_config
    report_template

    main:
    RENDER_CELL_TYPE_REPORT(cellTypeReportInputs(report_inputs, pipeline_config, report_template))

    emit:
    cellTypeReportDirectories(RENDER_CELL_TYPE_REPORT.out).map { _tissue, slug, directory -> tuple(slug, directory) }
}

process RENDER_CELL_TYPE_REPORT {
    tag { slug }
    errorStrategy 'ignore'
    publishDir "${params.outdir}/analysis/per_type", mode: 'copy', overwrite: true,
        saveAs: { filename ->
            // Never replace the directory or files owned by ANALYSE_CELL_TYPE.
            def relative = filename.substring(slug.size() + 1)
            external_analysis || isCellTypeReportFile(relative.tokenize('/').first())
                ? "${slug}/analysis/${relative}" : null
        }

    input:
    tuple val(tissue), val(slug), path(primitive), path(analysis_files, stageAs: 'analysis_result/*'),
        val(external_analysis), val(has_merged_de), path(merged_de_input, stageAs: 'merged_de_input'),
        path(pipeline_config), path(report_template)

    output:
    tuple val(tissue), val(slug), path("${slug}/**", type: 'file', arity: '1..*')

    script:
    """
    mkdir -p ${slug}
    cp -aL analysis_result/. ${slug}/
    if [ "${has_merged_de}" = "true" ]; then
      mkdir -p differential_expression
      cp merged_de_input differential_expression/merged.csv
    fi
    ageing-cell-type-report --input ${primitive} --analysis ${slug}/analysis.h5ad \\
      --output-dir ${slug} --template ${report_template} --config ${pipeline_config} --tissue ${tissue}
    """

    stub:
    def fail = params.stub_fail_cell_report && slug == 'failed-type' ? 'exit 41' : ''
    """
    ${fail}
    mkdir -p ${slug}
    cp -aL analysis_result/. ${slug}/
    if [ "${has_merged_de}" = "true" ]; then
      cp merged_de_input ${slug}/received_merged_de.csv
    fi
    printf '%s\n' '<html>Cell report stub</html>' > ${slug}/report.html
    printf '%s\n' '{}' > ${slug}/executed.ipynb
    mkdir -p ${slug}/site-assets
    touch ${slug}/site-assets/umap.png
    printf '%s\n' '{}' > ${slug}/site-assets.json
    """
}

process WRITE_CELL_TYPE_MANIFEST {
    errorStrategy 'ignore'
    tag 'cell-type analysis manifest'
    publishDir "${params.outdir}/analysis/per_type", mode: 'copy', overwrite: true

    input:
    tuple val(tissue), path(report_dirs), path(split_manifest), val(analysed_slugs),
        val(selected_slugs), path(merged_input), path(pipeline_config), path(models)

    output:
    tuple val(tissue), path("cell_type_manifest_${tissue}.json")

    script:
    def analysed_args = analysed_slugs
        ? analysed_slugs.collect { slug -> "--analysed-slug ${slug}" }.join(' ')
        : ''
    def selected_args = selected_slugs
        ? selected_slugs.collect { slug -> "--selected-slug ${slug}" }.join(' ')
        : ''
    def model_args = models ? "--model ${models}" : ''
    """
    ageing-cell-type-manifest --input ${merged_input} --config ${pipeline_config} ${model_args} \\
      --split-manifest ${split_manifest} ${analysed_args} ${selected_args} \\
      --report-dir ${report_dirs} --tissue ${tissue} --output cell_type_manifest_${tissue}.json
    """

    stub:
    def analysed_args = analysed_slugs.collect { slug -> "--analysed-slug ${slug}" }.join(' ')
    def selected_args = selected_slugs.collect { slug -> "--selected-slug ${slug}" }.join(' ')
    def model_args = models ? "--model ${models}" : ''
    """
    python3 ${params.project_dir}/src/pbmc_pipeline/cell_type_manifest.py \
      --input ${merged_input} --config ${pipeline_config} ${model_args} \
      --split-manifest ${split_manifest} ${analysed_args} ${selected_args} \
      --report-dir ${report_dirs} --tissue ${tissue} --output cell_type_manifest_${tissue}.json
    """
}
