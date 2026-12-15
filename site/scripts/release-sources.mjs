import { crossTypeSources } from './export-cross-type.mjs'
import { createHash } from 'node:crypto'
import { readSingleCellAssets } from './single-cell-assets.mjs'
import { readDifferentialExpressionIndex } from './de-manifest.mjs'
import { createReadStream } from 'node:fs'
import { access, readFile, readdir } from 'node:fs/promises'
import { join, relative, resolve } from 'node:path'

export const exists = async (path) =>
  access(path).then(
    () => true,
    (e) => {
      if (e.code === 'ENOENT') return false
      throw e
    },
  )
export const hash = (contents) => createHash('sha256').update(contents).digest('hex')
export async function hashFile(path, onProgress) {
  const digest = createHash('sha256')
  let bytesRead = 0
  let lastProgress = Date.now()
  for await (const chunk of createReadStream(path)) {
    digest.update(chunk)
    bytesRead += chunk.length
    const now = Date.now()
    if (onProgress && now - lastProgress >= 30_000) {
      onProgress(bytesRead)
      lastProgress = now
    }
  }
  return digest.digest('hex')
}
export async function files(dir) {
  const entries = await readdir(dir, { withFileTypes: true })
  const result = []
  for (const entry of entries.sort((a, b) => a.name.localeCompare(b.name))) {
    const path = join(dir, entry.name)
    if (entry.isDirectory()) result.push(...(await files(path)))
    else if (entry.isFile()) result.push(path)
  }
  return result
}
export async function sourceInventory(input, onSlowHash) {
  const result = []
  const addClockFile = async (directory, name) => {
    const path = resolve(directory, name)
    const rel = relative(directory, path)
    if (rel.startsWith('..') || rel.startsWith('/')) throw new Error(`Unsafe clock source path: ${name}`)
    if (await exists(path)) {
      const source = relative(input, path)
      result.push({ path: source, sha256: await hashFile(path, (bytesRead) => onSlowHash?.(source, bytesRead)) })
    }
  }
  const entries = await readdir(input, { withFileTypes: true })
  const { cells, manifestPaths } = await readDifferentialExpressionIndex(input, { required: false })
  const clockCellIds = new Set(cells.map((cell) => cell.id))
  for (const entry of entries.filter((item) => item.isFile() && /^cell_type_manifest_[a-z0-9_-]+\.json$/.test(item.name))) {
    const path = join(input, entry.name)
    result.push({ path: entry.name, sha256: await hashFile(path) })
  }
  for (const entry of entries) {
    if (!entry.isDirectory()) continue
    const clock = join(input, entry.name, 'ageing_clock')
    const manifestPath = join(clock, 'age_clock.json')
    if (clockCellIds.has(entry.name) && await exists(manifestPath)) {
      await addClockFile(clock, 'age_clock.json')
      const manifest = JSON.parse(await readFile(manifestPath, 'utf8'))
      for (const method of manifest.methods ?? []) {
        if (typeof method.method !== 'string') continue
        for (const name of ['cv_oof_predictions.csv', 'external_predictions.csv'])
          await addClockFile(clock, join(method.method, name))
      }
    }
    for (const file of ['report.json', 'executed.ipynb', 'markers.tsv']) {
      const path = join(input, entry.name, 'analysis', file)
      if (await exists(path)) {
        const name = relative(input, path)
        result.push({ path: name, sha256: await hashFile(path, (bytesRead) => onSlowHash?.(name, bytesRead)) })
      }
    }
    const analysisDirectory = join(input, entry.name, 'analysis')
    if (await exists(join(analysisDirectory, 'site-assets.json'))) {
      const assetManifest = await readSingleCellAssets(analysisDirectory)
      for (const file of ['site-assets.json', ...Object.keys(assetManifest.assets)]) {
        const path = join(analysisDirectory, file)
        result.push({ path: relative(input, path), sha256: await hashFile(path) })
      }
    }
  }
  for (const name of ['age_clock_cross_type', 'brain_age_clock_cross_type']) {
    const directory = join(input, name)
    const summaryPath = join(directory, 'summary.json')
    if (!(await exists(summaryPath))) continue
    await addClockFile(directory, 'summary.json')
    const summary = JSON.parse(await readFile(summaryPath, 'utf8'))
    for (const method of summary.methods ?? []) {
      for (const split of ['training', 'held_out']) {
        const path = method[split]?.predictions_file
        if (typeof path === 'string') await addClockFile(directory, path)
      }
    }
  }
  for (const path of manifestPaths)
    result.push({ path: relative(input, path), sha256: await hashFile(path) })
  for (const cell of cells) {
    const dir = cell.sourceDirectory
    const metadataPath = join(dir, 'run_metadata.json')
    if (!(await exists(metadataPath))) throw new Error(`${cell.id}: missing manifest-listed run_metadata.json`)
    const metadata = JSON.parse(await readFile(metadataPath, 'utf8'))
    if (metadata.cell_type !== cell.label || metadata.tissue !== cell.tissue)
      throw new Error(`${cell.id}: DE manifest identity disagrees with run_metadata.json`)
    const names = new Set([
      'run_metadata.json',
      'diagnostics.json',
      'fraction_model_diagnostics.tsv',
      'fraction_model_coefficients.tsv',
      'fraction_age_bins.tsv',
      'fraction_age_bins_metadata.json',
      'reference_expression.csv',
      'reference_expression_per_study.csv',
      'reference_expression_metadata.json',
    ])
    for (const model of metadata.models || [])
      if (model.status === 'complete')
        for (const path of Object.values(model.results_by_covariate || {})) names.add(path)
    for (const name of names) {
      const path = resolve(dir, name),
        rel = relative(dir, path)
      if (rel.startsWith('..') || rel.startsWith('/')) throw new Error(`Unsafe result path: ${name}`)
      if (await exists(path)) {
        const name = relative(input, path)
        result.push({
          path: name,
          sha256: await hashFile(path, (bytesRead) => onSlowHash?.(name, bytesRead)),
        })
      }
    }
  }
  const combined = resolve(input, '..', 'combined', 'trajectory')
  for (const name of ['cross_cell_type_trajectory_clusters.csv', 'analysis_metadata.json', ...crossTypeSources]) {
    const path = join(combined, name)
    if (await exists(path))
      result.push({
        path: `../combined/trajectory/${name}`,
        sha256: await hashFile(path, (bytesRead) => onSlowHash?.(`../combined/trajectory/${name}`, bytesRead)),
      })
  }
  return result.sort((a, b) => a.path.localeCompare(b.path))
}
