import { readFile } from 'node:fs/promises'
import { dirname, join, resolve } from 'node:path'
import { exists } from './release-sources.mjs'
import { readDifferentialExpressionIndex } from './de-manifest.mjs'

export async function releaseInventory(input, de) {
  const { cells } = await readDifferentialExpressionIndex(input)
  const inventory = []
  for (const entry of cells) {
    const path = join(entry.sourceDirectory, 'run_metadata.json')
    if (!(await exists(path))) throw new Error(`${entry.id}: missing manifest-listed run_metadata.json`)
    const meta = JSON.parse(await readFile(path, 'utf8'))
    if (meta.cell_type !== entry.label || meta.tissue !== entry.tissue)
      throw new Error(`${entry.id}: DE manifest identity disagrees with run_metadata.json`)
    const cell = de.cellTypes.find((item) => item.id === entry.id)
    const artifacts = {}
    for (const name of [
      'fraction_model_diagnostics.tsv',
      'fraction_model_coefficients.tsv',
      'fraction_age_bins.tsv',
      'fraction_age_bins_metadata.json',
    ])
      artifacts[name] = (await exists(join(dirname(path), name))) ? 'present' : 'absent'
    inventory.push({
      id: entry.id,
      label: meta.cell_type,
      tissue: entry.tissue,
      directory: entry.directory,
      analysisMode: meta.analysis_mode,
      syntheticTestData: typeof meta.synthetic_test_data === 'boolean' ? meta.synthetic_test_data : null,
      warning: meta.interpretation_warning,
      exported: !!cell,
      artifacts,
      models: (meta.models || []).map((model) => ({
        model: model.model,
        study: model.study || null,
        purpose: model.purpose || null,
        status: model.status,
        reason: model.reason || null,
        covariates: Object.keys(model.results_by_covariate || {}),
      })),
    })
  }
  inventory.sort((a, b) => a.id.localeCompare(b.id))
  const deManifestPath = resolve(
    input,
    '..',
    'combined',
    'differential_expression',
    'differential_expression.json',
  )
  let analysis = null
  if (await exists(deManifestPath)) {
    const meta = JSON.parse(await readFile(deManifestPath, 'utf8'))
    const expected = (meta.cell_types || []).map((item) => ({
      label: item.cell_type,
      tissue: item.tissue || 'blood',
    }))
    const missing = expected.filter(
      ({ label, tissue }) => !inventory.some((item) => item.label === label && item.tissue === tissue),
    )
    if (missing.length)
      throw new Error(
        `Cell types in the DE manifest lack run metadata: ${missing
          .map(({ label, tissue }) => `${tissue}/${label}`)
          .join(', ')}`,
      )
    analysis = {
      timestamp: meta.timestamp_utc || null,
      configurationSha256: meta.configuration_sha256 || null,
      method: meta.method || null,
      methodVersion: meta.method_version || null,
      splitBy: meta.split_by || null,
      analysisMode: meta.analysis_mode || null,
      syntheticTestData: typeof meta.synthetic_test_data === 'boolean' ? meta.synthetic_test_data : null,
      sampleInclusion: meta.sample_inclusion_applied || null,
      geneUniverse: meta.gene_universe || null,
      effectScales: meta.effect_scales || null,
      expectedCellTypes: expected.map(({ label, tissue }) =>
        inventory.find((item) => item.label === label && item.tissue === tissue).id,
      ),
    }
  }
  return { inventory, analysis }
}
