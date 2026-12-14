def discoverTissueMerges(projectRoot, outdir, pipeline, artifactName, allowedTissues = null) {
    def mergedRoot = projectRoot.resolve(outdir as String).resolve('harmonization/merged')
    def allowed = allowedTissues == null ? null : allowedTissues.collect { tissue -> tissue.toString() } as Set
    def records = []
    def missing = []
    pipeline.tissues.each { tissue, specification ->
        if (allowed == null || allowed.contains(tissue.toString())) {
            def prefix = specification.merge_artifact_prefix != null
                ? specification.merge_artifact_prefix.toString()
                : "${tissue}_"
            def path = mergedRoot.resolve("${prefix}${artifactName}")
            if (path.isFile()) records << tuple(tissue.toString(), file(path, checkIfExists: true))
            else missing << path
        }
    }
    if (!records) {
        throw new IllegalStateException("No ${artifactName} merges found under ${mergedRoot}")
    }
    records
}

def tissueFromSlug(slug, pipeline) {
    def matches = pipeline.tissues.keySet().collect { tissue -> tissue.toString() }
        .findAll { tissue -> slug.toString().startsWith("${tissue}-") }
        .sort { left, right -> right.size() <=> left.size() }
    if (!matches) error "Cell-type slug lacks a configured tissue prefix: ${slug}"
    matches.first()
}

def tissuesForStudies(projectRoot, pipeline, studySelection) {
    def registry = new groovy.json.JsonSlurper().parse(
        projectRoot.resolve(pipeline.studies_config as String)
    )
    def configuredStudies = registry.studies.keySet().collect { study -> study.toString() }
    def requestedText = studySelection == null ? 'all' : studySelection.toString().trim()
    def selectedStudies = requestedText == 'all' ? configuredStudies : requestedText.split(',')
        .collect { study -> study.trim() }.findAll { study -> study }
    def unknown = selectedStudies.findAll { study -> study !in configuredStudies }
    if (unknown) error "Unknown studies: ${unknown.sort()}. Configured studies: ${configuredStudies.sort()}"
    if (!selectedStudies) error 'Study selection is empty'
    selectedStudies.collect { study -> registry.studies[study].tissue.toString() }.unique().sort()
}

def benchmarkModelPath(projectRoot, outdir, pipeline, tissue) {
    def spec = pipeline.integration_benchmark.tissues[tissue]
    def reference = pipeline.annotation_references[spec.reference]
    def path = reference.kind == 'pretrained'
        ? projectRoot.resolve(pipeline.models[reference.model_keys[spec.prediction_label]] as String)
        : projectRoot.resolve(outdir as String).resolve("harmonization/reference/${spec.reference}.pkl")
    if (!path.isFile()) error "Missing ${tissue} integration benchmark reference: ${path}"
    file(path, checkIfExists: true)
}

def existingBenchmarkInputs(projectRoot, outdir, pipeline, merges) {
    def records = merges
        .findAll { tissue, _input -> pipeline.integration_benchmark.tissues.containsKey(tissue) }
        .collect { tissue, input ->
            tuple(tissue, input, benchmarkModelPath(projectRoot, outdir, pipeline, tissue))
        }
    if (!records) error 'No configured integration benchmark has an available single-cell merge'
    records
}
