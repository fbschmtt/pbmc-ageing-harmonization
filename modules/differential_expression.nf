process LIST_PSEUDOBULK_CELL_TYPES {
    tag { tissue }

    input:
    tuple val(tissue), path(pseudobulk_input)
    path pipeline_config

    output:
    tuple val(tissue), path('cell_types.tsv'), emit: cell_types

    script:
    """
    ageing-differential-expression --input ${pseudobulk_input} --config ${pipeline_config} \
      --list-cell-types --cell-types-output cell_types.tsv --tissue ${tissue}
    """

    stub:
    """
    printf 'test-type\tTest type\nfailed-type\tFailed type\n' > cell_types.tsv
    """
}

process RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION {
    errorStrategy 'ignore'
    tag { cell_type }

    input:
    tuple val(group_key), val(tissue),
        path(pseudobulk_input), path(pipeline_config), val(slug), val(cell_type),
        val(de_test_mode), val(synthetic_test_data)

    output:
    tuple val(group_key), val(tissue), val(slug), path("cell_type_result/${slug}"), emit: results

    script:
    def test_mode_argument = de_test_mode ? '--test-mode' : ''
    def synthetic_data_argument = synthetic_test_data ? '--synthetic-test-data' : ''
    """
    ageing-differential-expression --input ${pseudobulk_input} \
      --output-dir cell_type_result --config ${pipeline_config} --cell-type "${cell_type}" \
      --cpus ${task.cpus} --tissue ${tissue} ${test_mode_argument} ${synthetic_data_argument}
    """

    stub:
    def fail = params.stub_fail_de && slug == 'failed-type' ? 'exit 47' : ''
    """
    ${fail}
    mkdir -p cell_type_result/${slug}
    printf '%s\n' '{"cell_type":"${cell_type}","analysis_mode":"test_only"}' > cell_type_result/${slug}/run_metadata.json
    printf 'gene,log2FoldChange\nTEST_GENE,0.25\n' > cell_type_result/${slug}/merged.csv
    """
}

process WRITE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_MANIFEST {
    errorStrategy 'ignore'
    tag 'collect cell-type PyDESeq2 models'
    publishDir "${params.outdir}", mode: 'copy', overwrite: true,
        saveAs: { filename ->
            // Keep the staging directory internal; it shares its eventual
            // destination with other analyses and must not be published whole.
            if (filename == 'analysis/per_type')
                return null
            if (filename == "site_differential_expression_index_${tissue}.json")
                return "analysis/per_type/manifests/${tissue}.json"
            if (tissue != 'blood' && filename.startsWith('analysis/combined/'))
                return "analysis/${tissue}/combined/${filename.substring('analysis/combined/'.length())}"
            filename
        }

    input:
    tuple val(tissue), path(pseudobulk_input), path(pipeline_config), path(cell_type_results),
        val(de_test_mode), val(synthetic_test_data), val(allow_partial_results)

    output:
    tuple val(tissue), path('analysis/combined/differential_expression'), emit: results
    tuple val(tissue), path('analysis/per_type'), emit: per_type
    tuple val(tissue), path("site_differential_expression_index_${tissue}.json"), emit: site_index

    script:
    def test_mode_argument = de_test_mode ? '--test-mode' : ''
    def synthetic_data_argument = synthetic_test_data ? '--synthetic-test-data' : ''
    def partial_results_argument = allow_partial_results ? '--allow-partial-results' : ''
    """
    ageing-differential-expression --input ${pseudobulk_input} \
      --output-dir analysis/combined/differential_expression \
      --per-type-output-dir analysis/per_type --config ${pipeline_config} \
      --combine-cell-type-results ${cell_type_results} \
      --tissue ${tissue} ${test_mode_argument} ${synthetic_data_argument} ${partial_results_argument}
    cp "analysis/per_type/manifests/${tissue}.json" "site_differential_expression_index_${tissue}.json"
    """

    stub:
    def site_index = groovy.json.JsonOutput.toJson([
        schema_version: 1,
        kind: 'site_differential_expression_index',
        tissue: tissue,
        cell_types: [],
    ]).replace("'", "'\"'\"'")
    """
    mkdir -p analysis/combined/differential_expression analysis/per_type
    for result in ${cell_type_results}; do
      slug=\$(basename \"\$result\")
      mkdir -p analysis/per_type/\$slug/differential_expression
      cp -a \"\$result\"/. analysis/per_type/\$slug/differential_expression/
    done
    printf '%s\n' '{"test_only":true}' > analysis/combined/differential_expression/differential_expression.json
    mkdir -p analysis/per_type/manifests
    printf '%s\n' '${site_index}' > analysis/per_type/manifests/${tissue}.json
    cp analysis/per_type/manifests/${tissue}.json site_differential_expression_index_${tissue}.json
    """
}

process PUBLISH_PSEUDOBULK_DIFFERENTIAL_EXPRESSION_ASSETS {
    errorStrategy 'ignore'
    tag { "publish ${tissue}/${slug} DE artifacts" }
    publishDir "${params.outdir}/analysis/per_type", mode: 'copy', overwrite: true,
        saveAs: { filename ->
            filename.startsWith('published/')
                ? filename.substring('published/'.length())
                : null
        }

    input:
    tuple val(tissue), val(slug), path(result_dir, stageAs: 'result'),
        path(diagnostic_files, stageAs: 'diagnostics/*'), val(has_report),
        path(report_files, stageAs: 'reports/*')

    output:
    tuple val(tissue), val(slug), path("published/${tissue}-${slug}/differential_expression"), emit: assets

    script:
    def published_dir = "published/${tissue}-${slug}/differential_expression"
    """
    mkdir -p ${published_dir}
    cp -a result/. ${published_dir}/
    cp -a diagnostics/. ${published_dir}/
    if [ "${has_report}" = "true" ]; then
      cp -a reports/. ${published_dir}/
    fi
    """
}

process ANALYSE_CELL_TYPE_DE_DIAGNOSTICS {
    errorStrategy 'ignore'
    tag { slug }

    input:
    tuple val(tissue), val(slug), path(result_dir, stageAs: 'result')
    path pipeline_config
    path go_enrichment_data

    output:
    tuple val(tissue), val(slug), path('diagnostics/*'), emit: diagnostics

    script:
    """
    export NUMBA_CACHE_DIR="\$PWD/numba_cache"
    mkdir -p "\$NUMBA_CACHE_DIR"
    PBMC_GO_ENRICHMENT_DATA_DIR="\$PWD/${go_enrichment_data}" ageing-de-diagnostics \\
      --result-dir result --output-dir diagnostics --config ${pipeline_config}
    """

    stub:
    """
    test -f result/run_metadata.json
    mkdir -p diagnostics/residual_wgcna
    printf '%s\n' '{"schema_version":1,"test_only":true}' > diagnostics/diagnostics.json
    printf 'study,estimate\nTEST_STUDY,0.1\n' > diagnostics/fraction_model_coefficients.tsv
    printf '%s\n' '{"status":"test_only"}' > diagnostics/residual_wgcna/metadata.json
    """
}

process RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS {
    errorStrategy 'ignore'
    tag { slug }

    input:
    tuple val(tissue), val(slug), path(result_dir, stageAs: 'result'), path(diagnostic_files, stageAs: 'diagnostics/*')
    path pipeline_config
    path report_template

    output:
    tuple val(tissue), val(slug), path("${slug}/differential_expression/{executed.ipynb,report.html,report_render.log}"), emit: reports

    script:
    """
    mkdir -p ${slug}/differential_expression
    ageing-differential-expression-report --result-dir result --analysis-dir diagnostics \\
      --output-dir ${slug}/differential_expression \\
      --template ${report_template} --config ${pipeline_config} --project-root .
    """

    stub:
    def fail = params.stub_fail_de_report && slug == 'failed-type' ? 'exit 43' : ''
    """
    ${fail}
    test -f result/run_metadata.json
    test -f diagnostics/diagnostics.json
    test -f diagnostics/residual_wgcna/metadata.json
    mkdir -p ${slug}/differential_expression
    printf '%s\n' '<html>Publication test only</html>' > ${slug}/differential_expression/report.html
    printf '%s\n' '{"cells":[]}' > ${slug}/differential_expression/executed.ipynb
    printf '%s\n' 'publication test only' > ${slug}/differential_expression/report_render.log
    """
}

process PUBLISH_DE_REPORT_REFRESH {
    tag { "refresh ${tissue}/${slug} DE artifacts" }
    container params.python_image
    errorStrategy 'ignore'
    // The existing DE directory is also the source. Never replace its model files.
    publishDir "${params.outdir}/analysis/per_type", mode: 'copy', overwrite: true,
        saveAs: { name -> "${tissue}-${slug}/differential_expression/${name.substring('refresh/'.length())}" }

    input:
    tuple val(tissue), val(slug), path(diagnostics, stageAs: 'diagnostics/*'),
        path(reports, stageAs: 'reports/*')

    output:
    path 'refresh/**', type: 'file'

    script:
    """
    mkdir refresh
    cp -aL diagnostics/. refresh/
    if [ -d reports ]; then cp -aL reports/. refresh/; fi
    """
}

def removePublishedDEReportFiles(tissue, slug) {
    def destination = file(params.outdir).resolve("analysis/per_type/${tissue}-${slug}/differential_expression")
    ['report.html', 'executed.ipynb', 'report_render.log'].each { name ->
        def artifact = destination.resolve(name).toFile()
        if (artifact.exists() && !artifact.delete() && artifact.exists()) {
            error "Could not remove stale DE report artifact ${artifact}"
        }
    }
}
