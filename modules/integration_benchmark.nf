process RUN_INTEGRATION_METHOD {
    tag { "${tissue} integration method ${method_name}" }
    maxForks 1
    errorStrategy 'ignore'
    publishDir "${params.outdir}/harmonization/integration_benchmark", mode: 'copy', overwrite: true,
        saveAs: { name -> name.endsWith('.json') ? name : null }

    input:
    tuple val(tissue), val(method_name), path(merged_input), path(pipeline_config), path(reference_model)

    output:
    tuple val(tissue), path("${tissue}/methods/method_${tissue}_${method_name}.h5ad"), emit: artifact, optional: true
    tuple val(tissue), path("${tissue}/methods/method_${tissue}_${method_name}.json"), emit: status

    script:
    """
    pbmc-integration-benchmark --project-root . --config ${pipeline_config} \\
      --input ${merged_input} --log-level ${params.log_level} method \\
      --method-name ${method_name} --tissue ${tissue} --reference-model ${reference_model} \\
      --output ${tissue}/methods/method_${tissue}_${method_name}.h5ad --status-output ${tissue}/methods/method_${tissue}_${method_name}.json
    """

    stub:
    // The wildcard fails whichever method the executor starts first, independent of scheduling order.
    def fail = params.stub_fail_benchmark_method == '*' ? """
    if mkdir '${params.outdir}/.benchmark-failed-once' 2>/dev/null; then exit 53; fi
    """ : (method_name == params.stub_fail_benchmark_method ? 'exit 53' : '')
    """
    python3 -c 'import json; from pathlib import Path; json.loads(Path("${pipeline_config}").read_text()); assert Path("${reference_model}").is_file(), "CellTypist reference model was not staged"'
    ${fail}
    mkdir -p ${tissue}/methods
    printf '%s\n' 'Benchmark stub' > ${tissue}/methods/method_${tissue}_${method_name}.h5ad
    printf '%s\n' '{"name":"${method_name}","tissue":"${tissue}","artifact":"method_${tissue}_${method_name}.h5ad","status":"ok"}' > ${tissue}/methods/method_${tissue}_${method_name}.json
    """
}

process AGGREGATE_INTEGRATION_METHODS {
    errorStrategy 'ignore'
    tag { "aggregate ${tissue} integration benchmark methods" }
    publishDir "${params.outdir}/harmonization/integration_benchmark", mode: 'copy', overwrite: true

    input:
    tuple val(tissue), path(merged_input)
    path method_statuses, stageAs: 'statuses/*'
    path method_artifacts, stageAs: 'artifacts/*'
    path pipeline_config

    output:
    tuple val(tissue), path("${tissue}/integration_benchmark.h5ad"), emit: artifact, optional: true
    tuple val(tissue), path("${tissue}/integration_benchmark.json"), emit: report

    script:
    """
    pbmc-integration-benchmark --project-root . --config ${pipeline_config} \\
      --input ${merged_input} --log-level ${params.log_level} aggregate --tissue ${tissue} \\
      ${method_statuses ? "--method-statuses ${method_statuses.join(' ')}" : ''} \\
      ${method_artifacts ? "--method-artifacts ${method_artifacts.join(' ')}" : ''} \\
      --output ${tissue}/integration_benchmark.h5ad --report-output ${tissue}/integration_benchmark.json
    """

    stub:
    """
    python3 - <<'PY_STUB'
    import json
    from pathlib import Path
    expected = {method['name'] for method in json.loads(Path('${pipeline_config}').read_text())['integration_benchmark']['methods']}
    methods = [json.loads(path.read_text()) for path in Path('statuses').glob('*.json')
               if json.loads(path.read_text()).get('tissue') == '${tissue}']
    missing = sorted(expected - {method['name'] for method in methods})
    Path('${tissue}').mkdir(parents=True, exist_ok=True)
    Path('${tissue}/integration_benchmark.json').write_text(json.dumps({
        'tissue': '${tissue}', 'status': 'partial' if missing else 'complete',
        'methods': methods, 'failed_methods': missing,
    }))
    Path('${tissue}/integration_benchmark.h5ad').write_text('Benchmark aggregate stub')
    PY_STUB
    """
}

process RENDER_INTEGRATION_BENCHMARK_REPORT {
    errorStrategy 'ignore'
    tag { "${tissue} integration benchmark report" }
    publishDir "${params.outdir}/harmonization/integration_benchmark", mode: 'copy', overwrite: true

    input:
    tuple val(tissue), path(artifact), path(run_report)
    path report_template

    output:
    tuple val(tissue), path("${tissue}/report.html"), emit: report
    tuple val(tissue), path("${tissue}/executed.ipynb"), emit: notebook

    script:
    """
    pbmc-integration-benchmark-report --project-root . --input ${artifact} \\
      --run-report ${run_report} --template ${report_template} --output-dir ${tissue}
    """

    stub:
    """
    test -f ${artifact}
    test -f ${run_report}
    mkdir -p ${tissue}
    printf '%s\n' '<html><title>${tissue} integration benchmark</title>Benchmark report stub</html>' > ${tissue}/report.html
    printf '%s\n' '{}' > ${tissue}/executed.ipynb
    """
}
