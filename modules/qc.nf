process RENDER_STUDY_QC_SHARDS {
    tag { study_id }
    publishDir "${params.outdir}/harmonization/harmonization_qc", mode: 'copy', overwrite: true,
        saveAs: { name -> name.startsWith('qc/') ? name.substring('qc/'.length()) : null }
    publishDir "${params.outdir}/harmonization/provenance", mode: 'copy', overwrite: true,
        saveAs: { name -> name == 'qc_status.json' ? "${study_id}.qc_status.json" : null }

    input:
    tuple val(study_id), val(shard_ids), val(artifact_ids), path(expressions, stageAs: 'inputs/source??/*'),
        path(run_reports, stageAs: 'reports/source??/*'), path(gate)
    path qc_template

    output:
    path('qc/*')
    path('qc_status.json')

    script:
    def expression_files = expressions instanceof List ? expressions : [expressions]
    def report_files = run_reports instanceof List ? run_reports : [run_reports]
    if (artifact_ids.size() != expression_files.size() || artifact_ids.size() != report_files.size()) {
        throw new IllegalArgumentException("${study_id}: inconsistent QC shard input lists")
    }
    def shellQuote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    def project_arg = shellQuote.call(params.project_dir)
    def commands = artifact_ids.withIndex().collect { artifact, index ->
        def input_path = expression_files[index].toString()
        def report_path = report_files[index].toString()
        """
        mkdir -p ${shellQuote.call("qc/${artifact}")}
        if pbmc-qc --project-root ${project_arg} --input ${shellQuote.call(input_path)} \\
          --run-report ${shellQuote.call(report_path)} --output-dir ${shellQuote.call("qc/${artifact}")} \\
          --study ${shellQuote.call(artifact)} --template ${shellQuote.call(qc_template)}; then
          printf '%s\\tcomplete\\n' ${shellQuote.call(artifact)} >> qc_status.tsv
        else
          status=1
          printf '%s\\tfailed\\n' ${shellQuote.call(artifact)} >> qc_status.tsv
        fi
        """.stripIndent().trim()
    }.join('\n')
    """
    mkdir -p qc
    : > qc_status.tsv
    status=0
    ${commands}
    python -c 'import json; import pathlib; p=pathlib.Path("qc_status.tsv"); rows=[line.rstrip("\\n").split("\\t") for line in p.read_text().splitlines()]; status="partial" if any(row[1] == "failed" for row in rows) else "complete"; pathlib.Path("qc_status.json").write_text(json.dumps({"study":"${study_id}","status":status,"shards":[{"artifact_id":row[0],"status":row[1]} for row in rows]}, indent=2)+"\\n")'
    """
}

process RENDER_MERGE_QC {
    errorStrategy 'ignore'
    tag { "${tissue} merge QC" }
    publishDir "${params.outdir}/harmonization/harmonization_qc", mode: 'copy', overwrite: true

    input:
    tuple val(tissue), path(merged_inputs), path(merge_reports), path(qc_template), path(studies_config)

    output:
    path("merged/${tissue}")

    script:
    """
    mkdir -p merged/${tissue}
    pbmc-merge-qc --project-root ${params.project_dir} --input ${merged_inputs} \\
      --run-report ${merge_reports} --output-dir merged/${tissue} --template ${qc_template} \\
      --studies-config ${studies_config}
    """
}
