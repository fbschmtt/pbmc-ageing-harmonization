nextflow.enable.dsl = 2
include { VALIDATE_SHARDS } from '../../modules/shards'

process SHARD_DOWNSTREAM {
    input:
    tuple val(study_id), path(validation)
    output:
    path 'downstream.ok'
    script:
    """
    touch downstream.ok
    """
}

workflow {
    def root = file(params.shard_fixture_root)
    def inputs = tuple('fixture', ['a', 'b'],
        [file(root.resolve('a.csv'), checkIfExists: true), file(root.resolve('b.csv'), checkIfExists: true)],
        [file(root.resolve('a/source.h5ad'), checkIfExists: true), file(root.resolve('b/source.h5ad'), checkIfExists: true)],
        '{"source_column":"symbol","duplicate_policy":"sum"}', 'X')
    VALIDATE_SHARDS(channel.value(inputs))
    SHARD_DOWNSTREAM(VALIDATE_SHARDS.out.validation)
}
