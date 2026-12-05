nextflow.enable.dsl = 2
include { WRITE_RUN_MANIFEST } from '../../modules/manifest'

workflow {
    def root = file(params.shard_fixture_root)
    WRITE_RUN_MANIFEST(
        channel.value(file(root.resolve('artifact.h5ad'), checkIfExists: true)),
        channel.value(file(root.resolve('report.json'), checkIfExists: true)),
        channel.value(file(root.resolve('pipeline.json'), checkIfExists: true)),
        channel.value([file(root.resolve('a/source x.h5ad'), checkIfExists: true),
                       file(root.resolve('b/source x.h5ad'), checkIfExists: true)]),
        "folder a/source x.h5ad\tfolder b/source x.h5ad",
        'fixture', 'fixture', '',
        '[{"study":"fixture","shard":"a","artifact_id":"fixture__a"}]',
    )
}
