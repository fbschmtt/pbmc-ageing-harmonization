process PREPARE_CELLS {
    tag { artifact_id }
    publishDir "${params.outdir}/harmonization/prepared", mode: 'copy', overwrite: true,
        saveAs: { name -> name.endsWith('.cells.csv.gz') || name.endsWith('.source_obs.csv.gz') || name.endsWith('.prepare.json') ? name : null }

    input:
    tuple val(study_id), val(shard_id), val(artifact_id), path(expression)
    path tracked_dependencies, stageAs: 'dependencies/dependency??/*'

    output:
    tuple val(study_id), val(shard_id), val(artifact_id), path(expression), path("${artifact_id}.cells.csv.gz"), emit: prepared
    path "${artifact_id}.source_obs.csv.gz", emit: source_obs
    path "${artifact_id}.prepare.json", emit: preparation

    script:
    def shellQuote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    def input_arg = shellQuote.call(expression)
    def project_arg = shellQuote.call(params.project_dir)
    """
    ageing-prepare --project-root ${project_arg} --config config/pipeline.json \\
      --study ${study_id} --input ${input_arg} --output ${artifact_id}.cells.csv.gz \\
      --source-obs-output ${artifact_id}.source_obs.csv.gz --report-output ${artifact_id}.prepare.json
    """
}
