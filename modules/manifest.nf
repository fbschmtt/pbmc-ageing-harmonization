process WRITE_RUN_MANIFEST {
    tag 'published artifacts'
    publishDir "${params.outdir}", mode: 'copy', overwrite: true

    input:
    path artifacts
    path reports
    path pipeline_config
    path inputs, stageAs: 'inputs/input??/*'
    val input_labels
    val requested_studies
    val selected_studies
    val skipped_studies
    val shard_mapping

    output:
    path 'run_manifest.json'

    script:
    def shellQuote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    def staged_inputs = inputs instanceof List ? inputs : [inputs]
    def quoted_inputs = staged_inputs.collect { input -> shellQuote.call(input) }.join(' ')
    def quoted_labels = shellQuote.call(input_labels)
    """
    ageing-manifest --config ${pipeline_config} --artifact ${artifacts} --report ${reports} --input ${quoted_inputs} \\
      --input-labels ${quoted_labels} \\
      --requested-studies '${requested_studies}' --studies '${selected_studies}' --skipped-studies '${skipped_studies}' \\
      --shards-json '${shard_mapping}' \\
      --pipeline-revision '${params.pipeline_revision}' \\
      --python-image '${params.python_image}' --r-image '${params.r_image}' --output run_manifest.json
    """
}
