nextflow.enable.dsl = 2

include { RUN_INTEGRATION_METHOD; AGGREGATE_INTEGRATION_METHODS; RENDER_INTEGRATION_BENCHMARK_REPORT } from '../modules/integration_benchmark'

workflow INTEGRATION_BENCHMARK {
    take:
    benchmark_inputs // (tissue, merged input, configured reference model)
    pipeline_config
    method_settings
    report_template

    main:
    def methods = benchmark_inputs.flatMap { tissue, input, model ->
        method_settings.collect { method -> tuple(tissue, method.name as String, input, model) }
    }.combine(pipeline_config)
        // The process tuple contract is tissue, method, input, config, model.
        // Keep config before the model: both are staged as files, so an order
        // swap otherwise looks valid to Nextflow and fails only at runtime.
        .map { tissue, method, input, model, config -> tuple(tissue, method, input, config, model) }
    RUN_INTEGRATION_METHOD(methods)

    def statuses = RUN_INTEGRATION_METHOD.out.status.map { _tissue, path -> path }.toList()
    def artifacts = RUN_INTEGRATION_METHOD.out.artifact.map { _tissue, path -> path }.toList()
    def aggregate_inputs = benchmark_inputs.map { tissue, input, _model -> tuple(tissue, input) }
    AGGREGATE_INTEGRATION_METHODS(aggregate_inputs, statuses, artifacts, pipeline_config)
    def report_inputs = AGGREGATE_INTEGRATION_METHODS.out.artifact
        .join(AGGREGATE_INTEGRATION_METHODS.out.report, by: 0)
        .map { tissue, artifact, report -> tuple(tissue, artifact, report) }
    RENDER_INTEGRATION_BENCHMARK_REPORT(report_inputs, report_template)

    emit:
    report = RENDER_INTEGRATION_BENCHMARK_REPORT.out.report
    summary = AGGREGATE_INTEGRATION_METHODS.out.report
}
