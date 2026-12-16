nextflow.enable.dsl = 2

include { COLLECT_PROFILE_DE_CONTEXT } from '../../modules/gene_profiles'

process CHECK_CONTEXT {
    input:
    tuple val(tissue), path(context, stageAs: 'context')
    output:
    path 'checked.txt'
    script:
    """
    test "\$(cat context/alpha/differential_expression/identity.txt)" = alpha
    test "\$(cat context/beta/differential_expression/identity.txt)" = beta
    echo "${tissue}" > checked.txt
    """
}

workflow {
    def base = file(params.fixture_dir)
    def results = params.layout == 'standalone'
        ? [base.resolve('alpha/differential_expression'), base.resolve('beta/differential_expression')]
        : [base.resolve('alpha'), base.resolve('beta')]
    COLLECT_PROFILE_DE_CONTEXT(channel.of(tuple('brain', ['alpha', 'beta'], results)),
        channel.value(file(params.config_file)))
    CHECK_CONTEXT(COLLECT_PROFILE_DE_CONTEXT.out.context)
    CHECK_CONTEXT.out.view { "CONTEXT_CHECKED ${it.text.trim()}" }
}
