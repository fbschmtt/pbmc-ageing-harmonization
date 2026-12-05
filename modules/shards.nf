process VALIDATE_SHARDS {
    tag { study_id }
    container params.python_image
    publishDir "${params.outdir}/harmonization/provenance", mode: 'copy', overwrite: true

    input:
    tuple val(study_id), val(shard_ids), path(prepared_files, stageAs: 'prepared/*'),
        path(expressions, stageAs: 'expressions/source??/*'), val(features_json), val(counts_source)

    output:
    tuple val(study_id), path("${study_id}.shards.json"), emit: validation

    script:
    def shellQuote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    def files = prepared_files instanceof List ? prepared_files : [prepared_files]
    def arguments = shard_ids.withIndex().collect { shard_id, index ->
        shellQuote.call("${shard_id}=${files[index]}")
    }.join(' ')
    def expression_files = expressions instanceof List ? expressions : [expressions]
    def expression_arguments = shard_ids.withIndex().collect { shard_id, index ->
        shellQuote.call("${shard_id}=${expression_files[index]}")
    }.join(' ')
    def quoted_features = shellQuote.call(features_json)
    def quoted_counts = shellQuote.call(counts_source)
    """
    python -m pbmc_pipeline.shards --study '${study_id}' --shards ${arguments} \\
      --expressions ${expression_arguments} --features-json ${quoted_features} --counts-source ${quoted_counts} \\
      --output '${study_id}.shards.json'
    """
}
