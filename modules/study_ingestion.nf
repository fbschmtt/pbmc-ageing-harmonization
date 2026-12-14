process INGEST_STUDY_SHARDS {
    tag { study_id }
    publishDir "${params.outdir}/harmonization/harmonized", mode: 'copy', overwrite: true,
        saveAs: { name -> name.startsWith('harmonized/') ? name.substring('harmonized/'.length()) : null }
    publishDir "${params.outdir}/harmonization/pseudobulk", mode: 'copy', overwrite: true,
        saveAs: { name -> name.startsWith('pseudobulk/') ? name.substring('pseudobulk/'.length()) : null }
    publishDir "${params.outdir}/harmonization/provenance", mode: 'copy', overwrite: true,
        saveAs: { name -> name.startsWith('provenance/') ? name.tokenize('/').last() : null }

    input:
    tuple val(study_id), val(shard_ids), val(artifact_ids),
        path(expressions, stageAs: 'expressions/source??/*'),
        path(prepared_cells, stageAs: 'prepared/source??/*'),
        path(shard_validation), val(model_kind),
        // Pretrained tissues do not consume this path, but Nextflow still
        // stages the configured placeholder. Keep it distinct from merge_config
        // when both inputs refer to the validated pipeline.json.
        path(reference_model, stageAs: 'reference/reference-model')
    path tracked_dependencies, stageAs: 'dependencies/dependency??/*'
    path merge_config, stageAs: 'config/merge-pipeline.json'
    path obs_schema, stageAs: 'config/obs-schema.json'

    output:
    tuple val(study_id), val(shard_ids), val(artifact_ids),
        path('harmonized/*.h5ad'), path('provenance/harmonized/*.json'),
        path('pseudobulk/*.h5ad'), path('provenance/pseudobulk/*.json'), emit: ingested

    script:
    def expression_files = expressions instanceof List ? expressions : [expressions]
    def prepared_files = prepared_cells instanceof List ? prepared_cells : [prepared_cells]
    if (shard_ids.size() != artifact_ids.size() || shard_ids.size() != expression_files.size()
            || shard_ids.size() != prepared_files.size()) {
        throw new IllegalArgumentException("${study_id}: inconsistent shard input lists")
    }
    def shellQuote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    def project_arg = shellQuote.call(params.project_dir)
    def model_arg = model_kind == 'train' ? "--reference-model ${shellQuote.call(reference_model)}" : ''
    def commands = shard_ids.withIndex().collect { _shard_id, index ->
        def artifact = artifact_ids[index]
        // These paths already include their `stageAs` directories.
        def input_path = expression_files[index].toString()
        def prepared_path = prepared_files[index].toString()
        """
        ageing-harmonize --project-root ${project_arg} --config config/pipeline.json \\
          --study ${shellQuote.call(study_id)} --input ${shellQuote.call(input_path)} \\
          --prepared-obs ${shellQuote.call(prepared_path)} \\
          --output ${shellQuote.call("harmonized/${artifact}.h5ad")} \\
          --report-output ${shellQuote.call("provenance/harmonized/${artifact}.json")} ${model_arg}
      ageing-merge --project-root ${project_arg} --config "\$PWD/config/merge-pipeline.json" --obs-schema "\$PWD/config/obs-schema.json" \\
          --mode pseudobulk --input ${shellQuote.call("harmonized/${artifact}.h5ad")} \\
          --output ${shellQuote.call("pseudobulk/${artifact}.pseudobulk.h5ad")} \\
          --report-output ${shellQuote.call("provenance/pseudobulk/${artifact}.pseudobulk.json")}
        """.stripIndent().trim()
    }.join('\n')
    """
    mkdir -p harmonized pseudobulk provenance/harmonized provenance/pseudobulk
    ${commands}
    """
}
