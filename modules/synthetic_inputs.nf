process GENERATE_SYNTHETIC_PSEUDOBULK {
    container params.python_image
    publishDir "${params.outdir}/analysis", mode: 'copy', overwrite: true, saveAs: { filename ->
        def tissue_prefix = tissue == 'blood' ? '' : "${tissue}/"
        "${tissue_prefix}combined/synthetic_de/${filename}"
    }
    input:
    tuple val(tissue), path(pipeline_config)

    output:
    tuple val(tissue), path('pseudobulk_merged.h5ad'), emit: pseudobulk


    script:
    """
    python -m pbmc_pipeline.synthetic_de --config ${pipeline_config} --output pseudobulk_merged.h5ad --tissue ${tissue}
    """

    stub:
    """
    touch pseudobulk_merged.h5ad
    """
}
