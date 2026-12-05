process TRAIN_TISSUE_REFERENCE {
    tag { reference_name }
    container params.python_image
    publishDir "${params.outdir}/harmonization/reference", mode: 'copy', overwrite: true

    input:
    tuple val(reference_name), path(reference_inputs, stageAs: 'sources/source??/*'), path(shard_validation)
    path pipeline_config

    output:
    tuple val(reference_name), path("${reference_name}.pkl"), path("${reference_name}.training.json"), emit: reference

    script:
    def shellQuote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    def input_files = reference_inputs instanceof List ? reference_inputs : [reference_inputs]
    def quoted_inputs = input_files.collect { input -> shellQuote.call(input) }.join(' ')
    def quoted_root = shellQuote.call(params.project_dir)
    """
    export CELLTYPIST_FOLDER=\$PWD/celltypist_cache
    export MPLCONFIGDIR=\$PWD/matplotlib_cache
    python -m pbmc_pipeline.celltypist_reference --project-root ${quoted_root} \\
      --config "\$PWD/${pipeline_config}" --reference '${reference_name}' --inputs ${quoted_inputs} \\
      --model '${reference_name}.pkl' --report '${reference_name}.training.json'
    """
}

