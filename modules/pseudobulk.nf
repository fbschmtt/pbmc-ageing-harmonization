process MERGE_PSEUDOBULKS {
    tag { "${tissue} studies pseudobulk" }
    publishDir "${params.outdir}/harmonization/merged", mode: 'copy', overwrite: true,
        saveAs: { name -> name.endsWith('.h5ad') ? name : null }
    publishDir "${params.outdir}/harmonization/provenance", mode: 'copy', overwrite: true,
        saveAs: { name -> name.endsWith('.json') ? name : null }

    input:
    tuple val(tissue), val(artifact_prefix), path(pseudobulks), path(merge_config)

    output:
    tuple val(tissue), val("${artifact_prefix}pseudobulk_merged"),
        path("${artifact_prefix}pseudobulk_merged.h5ad"),
        path("${artifact_prefix}pseudobulk_merged.json"), emit: merged

    script:
    def name = "${artifact_prefix}pseudobulk_merged"
    """
    ageing-merge --project-root . --config ${merge_config} --mode pseudobulk-merge --input ${pseudobulks} \\
      --output ${name}.h5ad --report-output ${name}.json
    """
}
