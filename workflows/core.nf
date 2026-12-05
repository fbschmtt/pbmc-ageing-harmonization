nextflow.enable.dsl = 2

include { CONVERT_RDS } from '../modules/conversion'
include { PREPARE_CELLS } from '../modules/preparation'
include { VALIDATE_SHARDS } from '../modules/shards'
include { INGEST_STUDY_SHARDS } from '../modules/study_ingestion'
include { TRAIN_TISSUE_REFERENCE } from '../modules/reference_training'
include { MERGE_PSEUDOBULKS } from '../modules/pseudobulk'
include { MERGE_SINGLE_CELLS } from '../modules/single_cell_merge'
include { RENDER_STUDY_QC_SHARDS; RENDER_MERGE_QC } from '../modules/qc'
include { WRITE_RUN_MANIFEST } from '../modules/manifest'

workflow CORE {
    take:
    root
    merge_single_cell
    validated_config

    main:
    def pipeline = new groovy.json.JsonSlurper().parse(root.resolve('config/pipeline.json'))
    def document = new groovy.json.JsonSlurper().parse(root.resolve(pipeline.studies_config as String))
    def tissue_prefixes = pipeline['tissues'].collectEntries { tissue_name, settings ->
        def configured_prefix = settings['merge_artifact_prefix']
        [(tissue_name.toString()): (configured_prefix == null ? "${tissue_name}_" : configured_prefix.toString())]
    }
    def tissuePrefix = { tissue_name ->
        def prefix = tissue_prefixes[tissue_name?.toString()]
        if (prefix == null) {
            throw new IllegalArgumentException(
                "Study tissue '${tissue_name}' has no entry in pipeline.tissues (${tissue_prefixes.keySet().sort()})"
            )
        }
        prefix
    }
    def requested_all = params.studies == 'all'
    def requested = requested_all
        ? document.studies.keySet() as List
        : params.studies.toString().split(',').collect { value -> value.trim() }.findAll { value -> value }
    def unknown = requested.findAll { study_id -> !document.studies.containsKey(study_id) }
    if (unknown) {
        error "Unknown studies: ${unknown.join(', ')}"
    }

    def direct_inputs = []
    def conversion_inputs = []
    def provenance_inputs = []
    def selected = []
    def skipped = []
    def shard_records = []
    def dependencies = [
        root.resolve('config/pipeline.json'), root.resolve(pipeline.studies_config as String),
        root.resolve(pipeline.obs_schema as String), root.resolve(pipeline.input_sources as String),
        root.resolve('config/studies.schema.json'), root.resolve('config/input_sources.schema.json'),
        root.resolve('reports/qc_report.py'),
        root.resolve('reports/merge_qc_report.py')
    ]
    requested.each { study_id ->
        def study = document.studies[study_id]
        def shards = study.shards ?: [[id: 'single', input: study.input, test_input: study.test_input]]
        def inputs = shards.collect { shard -> params.test ? "${pipeline.test_input_root}/${shard.test_input}" : shard.input as String }
        def conversion_source = params.test ? study.conversion?.test_source : study.conversion?.source
        def study_dependencies = study.preparation?.dependencies ?: []
        def sources = conversion_source ? [conversion_source] : inputs
        def reference = pipeline.annotation_references[study.annotation.reference ?: 'blood']
        def reference_inputs = []
        if (reference?.kind == 'train') {
            def reference_study = document.studies[reference.reference_study]
            def reference_shards = reference_study.shards ?: [[input: reference_study.input, test_input: reference_study.test_input]]
            reference_inputs = reference_shards.collect { shard ->
                params.test ? "${pipeline.test_input_root}/${shard.test_input}" : shard.input as String
            }
        }
        def missing_study_inputs = ((sources + reference_inputs).collect { source -> root.resolve(source as String) } + study_dependencies.collect { path -> root.resolve(path as String) })
            .findAll { path -> !path.exists() }
        if (missing_study_inputs && (requested_all || params.test)) {
            skipped << study_id
            log.warn "Skipping ${study_id}: unavailable inputs:\n  ${missing_study_inputs.join('\n  ')}"
        } else {
            if (missing_study_inputs) {
                error "Missing inputs for ${study_id}:\n  ${missing_study_inputs.join('\n  ')}"
            }
            selected << study_id
            shards.eachWithIndex { shard, index ->
                shard_records << [study: study_id, shard: shard.id,
                    artifact_id: study.shards ? "${study_id}__${shard.id}".toString() : study_id,
                    tissue: study.tissue, input: conversion_source ?: inputs[index],
                    converted: conversion_source != null]
            }
            if (conversion_source) {
                conversion_inputs << tuple(study_id, file(root.resolve(conversion_source as String), checkIfExists: true),
                    study.conversion.assay ?: 'RNA', file(root.resolve('scripts/convert_rds.R'), checkIfExists: true))
            } else {
                shards.eachWithIndex { shard, index ->
                    def artifact_id = study.shards ? "${study_id}__${shard.id}".toString() : study_id
                    direct_inputs << tuple(study_id, shard.id, artifact_id,
                        file(root.resolve(inputs[index] as String), checkIfExists: true))
                }
            }
            provenance_inputs.addAll(sources.collect { source -> root.resolve(source as String) })
            provenance_inputs.addAll(study_dependencies.collect { path -> root.resolve(path as String) })
            dependencies.addAll(study_dependencies.collect { path -> root.resolve(path as String) })
            if (study.annotation.method == 'celltypist') {
                if (reference.kind == 'pretrained') {
                    study.annotation.levels.each { level ->
                        def model = root.resolve(pipeline.models[reference.model_keys[level]] as String)
                        dependencies << model
                        provenance_inputs << model
                    }
                }
            }
        }
    }
    if (!selected) {
        error "No selected studies have all required inputs. Download one or more study inputs, or pass an explicit available --studies list."
    }
    def reference_names = selected.collect { id -> document.studies[id].annotation.reference ?: 'blood' }.unique()
    def trained_names = reference_names.findAll { name -> pipeline.annotation_references[name].kind == 'train' }
    trained_names.each { reference_name ->
        def reference = pipeline.annotation_references[reference_name]
        def reference_id = reference.reference_study
        def study = document.studies[reference_id]
        if (!study) error "Reference study ${reference_id} is not registered"
        if (!(reference_id in selected)) {
            def shards = study.shards ?: [[id: 'single', input: study.input, test_input: study.test_input]]
            shards.each { shard ->
                def input = params.test ? "${pipeline.test_input_root}/${shard.test_input}" : shard.input as String
                def path = root.resolve(input as String)
                if (!path.exists()) error "Missing reference input: ${path}"
                def artifact_id = study.shards ? "${reference_id}__${shard.id}".toString() : reference_id
                direct_inputs << tuple(reference_id, shard.id, artifact_id, file(path, checkIfExists: true))
                provenance_inputs << path
            }
            dependencies.addAll((study.preparation?.dependencies ?: []).collect { path -> root.resolve(path as String) })
            provenance_inputs.addAll((study.preparation?.dependencies ?: []).collect { path -> root.resolve(path as String) })
        }
    }
    // Keep the configured shard identities and expected fan-in sizes in one
    // place. The same plan drives validation, reference matching and tissue
    // merges so their groups can close independently as inputs arrive.
    def expected_shards_by_study = [:].withDefault { [] }
    direct_inputs.each { study_id, shard_id, _artifact, _expression ->
        expected_shards_by_study[study_id] << shard_id.toString()
    }
    conversion_inputs.each { study_id, _source, _assay, _script ->
        expected_shards_by_study[study_id] << 'single'
    }
    expected_shards_by_study.each { study_id, shard_ids ->
        if (shard_ids.size() != shard_ids.toSet().size()) {
            error "${study_id}: duplicate configured shard IDs: ${shard_ids}"
        }
    }
    def expected_shard_ids = { study_id ->
        def ids = expected_shards_by_study[study_id]
        if (!ids) error "${study_id}: no prepared shard inputs were planned"
        ids
    }
    def expected_shard_count_by_tissue = [:].withDefault { 0 }
    selected.each { study_id ->
        expected_shard_count_by_tissue[document.studies[study_id].tissue] += expected_shard_ids.call(study_id).size()
    }
    def missing = dependencies.unique().findAll { dependency -> !dependency.exists() }
    if (missing) {
        error "Missing pipeline dependencies:\n  ${missing.join('\n  ')}"
    }

    def dependency_ch = channel.value(dependencies.unique().collect { dependency -> file(dependency, checkIfExists: true) })
    def provenance_inputs_ch = channel.value(
        provenance_inputs.unique().collect { input -> file(input, checkIfExists: true) }
    )
    def provenance_input_labels = provenance_inputs.unique().collect { input ->
        root.relativize(input).toString()
    }.join('\t')
    def merge_config_ch = validated_config
    def obs_schema_ch = channel.value(file(root.resolve(pipeline.obs_schema as String), checkIfExists: true))
    def converted_ch = CONVERT_RDS(validated_config.flatMap { conversion_inputs })
        .map { study_id, expression -> tuple(study_id, 'single', study_id, expression) }
    def expression_ch = validated_config.flatMap { direct_inputs }.mix(converted_ch)

    PREPARE_CELLS(expression_ch, dependency_ch)
    def shard_groups = PREPARE_CELLS.out.prepared
        .map { study_id, shard_id, artifact_id, expression, prepared ->
            tuple(groupKey(study_id, expected_shard_ids.call(study_id).size()),
                shard_id, artifact_id, expression, prepared)
        }
        .groupTuple()
        .map { study_key, shard_ids, _artifact_ids, expressions, prepared ->
            def study_id = study_key.getGroupTarget()
            def expected = expected_shard_ids.call(study_id).toSet()
            if (shard_ids.size() != expected.size() || shard_ids.collect { shard_id -> shard_id.toString() }.toSet() != expected) {
                error "${study_id}: prepared shard IDs ${shard_ids} do not match configured IDs ${expected.sort()}"
            }
            def study = document.studies[study_id]
            tuple(study_id, shard_ids, prepared, expressions,
                groovy.json.JsonOutput.toJson(study.features ?: [:]), study.counts_source)
        }
    VALIDATE_SHARDS(shard_groups)
    def validated_shards = PREPARE_CELLS.out.prepared.combine(VALIDATE_SHARDS.out.validation, by: 0)
    def training_inputs = VALIDATE_SHARDS.out.validation.flatMap { study_id, validation ->
        trained_names.findAll { name -> pipeline.annotation_references[name].reference_study == study_id }.collect { name ->
            def refstudy = document.studies[study_id]
            def shards = refstudy.shards ?: [[id: 'single', input: refstudy.input, test_input: refstudy.test_input]]
            def paths = shards.collect { shard ->
                def input = params.test ? "${pipeline.test_input_root}/${shard.test_input}" : shard.input as String
                file(root.resolve(input as String), checkIfExists: true)
            }
            tuple(name, paths, validation)
        }
    }
    TRAIN_TISSUE_REFERENCE(training_inputs, validated_config)
    def trained_models = TRAIN_TISSUE_REFERENCE.out.reference.map { name, model, _report -> tuple(name, 'train', model) }
    def supplied_models = validated_config.flatMap { config ->
        reference_names.findAll { name -> pipeline.annotation_references[name].kind == 'pretrained' }
            .collect { name -> tuple(name, 'pretrained', config) }
    }
    def prepared_with_reference = validated_shards.filter { study_id, _shard, _artifact, _expression, _prepared, _validation -> study_id in selected }
        .map { study_id, shard, artifact, expression, prepared, validation ->
            def reference_name = document.studies[study_id].annotation.reference ?: 'blood'
            tuple(reference_name, study_id, shard, artifact, expression, prepared, validation)
        }.combine(supplied_models.mix(trained_models), by: 0)
        .map { _reference, study_id, shard, artifact, expression, prepared, validation, kind, model ->
            tuple(study_id, shard, artifact, expression, prepared, validation, kind, model)
        }
    def study_ingestion_inputs = prepared_with_reference
        .map { study_id, shard, artifact, expression, prepared, validation, kind, model ->
            tuple(groupKey(study_id, expected_shard_ids.call(study_id).size()),
                tuple(shard, artifact, expression, prepared, validation, kind, model))
        }
        .groupTuple()
        .map { study_key, shard_rows ->
            def study_id = study_key.getGroupTarget()
            def expected = expected_shard_ids.call(study_id).toSet()
            def observed = shard_rows.collect { row -> row[0].toString() }
            if (observed.size() != expected.size() || observed.toSet() != expected) {
                error "${study_id}: reference-ready shard IDs ${observed} do not match configured IDs ${expected.sort()}"
            }
            def rows = shard_rows.sort { left, right -> left[1] <=> right[1] }
            tuple(study_id, rows.collect { row -> row[0] }, rows.collect { row -> row[1] },
                rows.collect { row -> row[2] }, rows.collect { row -> row[3] }, rows[0][4], rows[0][5], rows[0][6])
        }
    INGEST_STUDY_SHARDS(study_ingestion_inputs, dependency_ch, merge_config_ch, obs_schema_ch)
    def ingested = INGEST_STUDY_SHARDS.out.ingested
    def bulk_merge_groups = ingested.flatMap { study_id, _shards, _artifacts, _harmonized, _reports, files, _bulk_reports ->
        def tissue = document.studies[study_id].tissue
        def file_list = files instanceof List ? files : [files]
        file_list.collect { expression ->
            tuple(groupKey(tissue, expected_shard_count_by_tissue[tissue]), expression)
        }
    }.groupTuple()
        .map { tissue_key, files -> tuple(tissue_key.getGroupTarget(), files) }
    def bulk_merge_inputs = bulk_merge_groups
        .combine(merge_config_ch)
        .map { tissue, files, merge_config ->
            def prefix = tissuePrefix.call(tissue)
            tuple(tissue, prefix, files, merge_config)
        }
    MERGE_PSEUDOBULKS(bulk_merge_inputs)
    def merged_outputs = MERGE_PSEUDOBULKS.out.merged

    def single_cell_outputs = channel.empty()
    def single_cell_merge_outputs = channel.empty()
    def single_cell_merge_enabled = merge_single_cell || pipeline.merge.single_cell.enabled
    if (single_cell_merge_enabled) {
        def single_cell_merge_groups = ingested.flatMap { study_id, _shards, _artifacts, files, _reports, _bulk, _bulk_reports ->
            def tissue = document.studies[study_id].tissue
            def file_list = files instanceof List ? files : [files]
            file_list.collect { expression ->
                tuple(groupKey(tissue, expected_shard_count_by_tissue[tissue]), expression)
            }
        }.groupTuple()
            .map { tissue_key, files -> tuple(tissue_key.getGroupTarget(), files) }
        def single_cell_merge_inputs = single_cell_merge_groups
            .combine(merge_config_ch)
            .map { tissue, files, merge_config ->
                def prefix = tissuePrefix.call(tissue)
                tuple(tissue, prefix, files, merge_config)
            }
        MERGE_SINGLE_CELLS(single_cell_merge_inputs)
        single_cell_merge_outputs = MERGE_SINGLE_CELLS.out.merged
        single_cell_outputs = single_cell_merge_outputs.map { tissue, _expression, _report -> tuple(tissue, _expression) }
    }
    def all_merge_outputs = merged_outputs.mix(single_cell_merge_outputs.map { tissue, expression, report ->
        tuple(tissue, "${tissuePrefix.call(tissue)}single_cell_merged".toString(), expression, report)
    })
    def manifest_merged_outputs = all_merge_outputs.map { _tissue, name, expression, report -> tuple(name, expression, report) }
    def reference_outputs = TRAIN_TISSUE_REFERENCE.out.reference.map { name, model, report ->
        tuple("${name}_reference".toString(), model, report)
    }
    def manifest_outputs = manifest_merged_outputs.mix(reference_outputs)
    WRITE_RUN_MANIFEST(
        manifest_outputs.map { _name, expression, _report -> expression }.collect(),
        manifest_outputs.map { _name, _expression, report -> report }.collect(),
        merge_config_ch,
        provenance_inputs_ch,
        provenance_input_labels,
        requested.join(','),
        selected.join(','),
        skipped.join(','),
        groovy.json.JsonOutput.toJson(shard_records),
    )
    if (!params.skip_qc) {
        def study_qc_template = channel.value(file(root.resolve('reports/qc_report.py'), checkIfExists: true))
        def study_qc_inputs = ingested.map { study_id, shard_ids, artifacts, expressions, reports, _bulk, _bulk_reports ->
            tuple(study_id, shard_ids, artifacts, expressions, reports)
        }
        RENDER_STUDY_QC_SHARDS(study_qc_inputs, study_qc_template)
        def merge_qc_template = channel.value(file(root.resolve('reports/merge_qc_report.py'), checkIfExists: true))
        def merge_qc_inputs = single_cell_merge_enabled
            ? merged_outputs.join(single_cell_merge_outputs, by: 0)
                .map { tissue, _name, pseudobulk, pseudobulk_report, single_cell, single_cell_report ->
                    tuple(tissue, [pseudobulk, single_cell], [pseudobulk_report, single_cell_report])
                }
            : merged_outputs.map { tissue, _name, pseudobulk, pseudobulk_report ->
                tuple(tissue, [pseudobulk], [pseudobulk_report])
            }
        def merge_qc_inputs_with_config = merge_qc_inputs
            .combine(merge_qc_template)
            .combine(channel.value(file(root.resolve(pipeline.studies_config as String), checkIfExists: true)))
            .map { tissue, expressions, reports, template, studies_config ->
                tuple(tissue, expressions, reports, template, studies_config)
            }
        RENDER_MERGE_QC(merge_qc_inputs_with_config)
    }
    emit:
    pseudobulks = merged_outputs.map { tissue, _name, expression, _report -> tuple(tissue, expression) }
    single_cell = single_cell_outputs
    reference = TRAIN_TISSUE_REFERENCE.out.reference
    manifest = WRITE_RUN_MANIFEST.out

}
