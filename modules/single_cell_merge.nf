process MERGE_SINGLE_CELLS {
    tag { "${tissue} single-cell merge" }
    publishDir "${params.outdir}/harmonization/merged", mode: 'copy', overwrite: true,
        saveAs: { name -> name.endsWith('.h5ad') ? name : null }
    publishDir "${params.outdir}/harmonization/provenance", mode: 'copy', overwrite: true,
        saveAs: { name -> name.endsWith('.json') ? name : null }

    input:
    tuple val(tissue), val(artifact_prefix), path(studies), path(merge_config)

    output:
    tuple val(tissue), path("${artifact_prefix}single_cell_merged.h5ad"),
        path("${artifact_prefix}single_cell_merged.json"), emit: merged

    script:
    def merged_name = "${artifact_prefix}single_cell_merged"
    """
    ageing-merge --project-root . --config ${merge_config} --mode single-cell-merge \\
      --input ${studies} --output ${merged_name}.h5ad \\
      --report-output ${merged_name}.json
    """
}
