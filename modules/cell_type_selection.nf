// Validate the complete set of paths before dispatching analysis or rendering.
def parseCellTypeSelection(value) {
    if (value == null) return []
    def selected = value.toString().split(',').collect { part -> part.trim() }.findAll { part -> part }.unique()
    if (!selected) {
        error('--cell_types must contain at least one comma-separated cell-type slug')
    }
    return selected
}

def tissueSlugPrefix(tissue) {
    return "${tissue}-"
}

def namespaceCellTypeSelection(tissue, selected) {
    def prefix = tissueSlugPrefix(tissue)
    return selected.collect { slug -> slug.startsWith(prefix) ? slug : "${prefix}${slug}" }
}

// Keep tissue-qualified requests local to their tissue. Unqualified slugs
// retain the existing per-tissue expansion.
def cellTypeSpecs(tissues, selected) {
    def prefixes = tissues.keySet().collect { tissue -> tissueSlugPrefix(tissue) }
    tissues.collect { tissue, specification ->
        def prefix = tissueSlugPrefix(tissue)
        def local = selected.findAll { slug ->
            slug.startsWith(prefix) || !prefixes.any { other -> slug.startsWith(other) }
        }
        tuple(tissue, specification.cell_type_column, prefix, namespaceCellTypeSelection(tissue, local))
    }.findAll { record -> !selected || record[3] }
}

def selectCellTypeMerges(merges, specs, selected) {
    def tissues = specs.collect { record -> record[0] }
    def matching = merges.findAll { tissue, _input -> tissue in tissues }
    if (!matching) error "No single-cell merges for requested cell types: ${selected}"
    matching
}

def selectCellTypesAcrossTissues(entries, selected) {
    if (!selected) return [entries: entries]
    def chosen = entries.findAll { entry -> selected.any { requested ->
        entry[0].toString() == requested || entry[0].toString().endsWith("-${requested}")
    } }
    def missing = selected.findAll { requested -> !chosen.any { entry ->
        entry[0].toString() == requested || entry[0].toString().endsWith("-${requested}")
    } }
    if (missing) return [error: "Requested cell types are absent from available inputs: ${missing.sort()}"]
    [entries: chosen]
}

// Let channel operators raise errors directly so Nextflow prints the useful message.
def selectCellTypes(entries, selected, boolean allowEmpty = false) {
    def slugs = entries.collect { entry -> entry[0].toString() }
    def duplicates = slugs.countBy { slug -> slug }.findAll { _slug, count -> count > 1 }.keySet()
    if (duplicates) {
        return [error: "Duplicate cell-type inputs: ${duplicates.sort().join(', ')}"]
    }
    if (!slugs && !allowEmpty) {
        return [error: 'No cell-type inputs are available']
    }
    def missing = selected - slugs
    if (missing) {
        return [error: (
            "Requested cell types are absent from the input: ${missing.sort().join(', ')}. " +
            "Available: ${slugs.sort().join(', ')}"
        )]
    }
    return [entries: selected ? entries.findAll { entry -> selected.contains(entry[0].toString()) } : entries]
}

def pairCellTypeInputs(entries, selected) {
    def splits = selectCellTypes(entries.findAll { entry -> entry[0] == 'split' }.collect { entry -> entry.drop(1) }, selected)
    def analyses = selectCellTypes(entries.findAll { entry -> entry[0] == 'analysis' }.collect { entry -> entry.drop(1) }, selected)
    if (splits.error) return splits
    if (analyses.error) return analyses
    def splitSlugs = splits.entries.collect { entry -> entry[0].toString() } as Set
    def analysisSlugs = analyses.entries.collect { entry -> entry[0].toString() } as Set
    if (splitSlugs != analysisSlugs) {
        return [error: (
            "Cell-type split/analysis inputs do not match. Missing analyses: ${(splitSlugs - analysisSlugs).sort()}; " +
            "missing splits: ${(analysisSlugs - splitSlugs).sort()}"
        )]
    }
    def bySlug = analyses.entries.collectEntries { entry -> [(entry[0].toString()): entry[1]] }
    return [entries: splits.entries.collect { entry -> [entry[0], entry[1], bySlug[entry[0].toString()]] }]
}
