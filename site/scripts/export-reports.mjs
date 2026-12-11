import { createHash } from 'node:crypto'
import { execFileSync } from 'node:child_process'
import { fileURLToPath } from 'node:url'
import { access, copyFile, mkdir, readFile, readdir, stat, writeFile } from 'node:fs/promises'
import { dirname, join, relative, resolve, isAbsolute } from 'node:path'
import { optimizePng } from './png.mjs'
import { exists, hashFile } from './release-sources.mjs'
import { readDifferentialExpressionIndex } from './de-manifest.mjs'

async function optional(path) {
  try {
    return await readFile(path)
  } catch (error) {
    if (error.code === 'ENOENT') return null
    throw error
  }
}

export async function studyReportEntries(input) {
  const directory = resolve(input, '../../harmonization/harmonization_qc')
  const runManifest = await optional(resolve(input, '../../run_manifest.json'))
  let selected = null
  const shardRecords = new Map()
  if (runManifest) {
    const manifest = JSON.parse(runManifest.toString('utf8'))
    if (
      !Array.isArray(manifest.selected_studies) ||
      !manifest.selected_studies.every((id) => typeof id === 'string')
    )
      throw new Error('Invalid selected studies in run manifest')
    selected = new Set(manifest.selected_studies)
    for (const item of manifest.study_shards || []) {
      if (item && typeof item.artifact_id === 'string' && typeof item.study === 'string')
        shardRecords.set(item.artifact_id, item)
    }
  }
  let entries
  try {
    entries = await readdir(directory, { withFileTypes: true })
  } catch (error) {
    if (error.code === 'ENOENT') return []
    throw error
  }
  return entries
    .filter((entry) => entry.isDirectory() && entry.name !== 'merged')
    .map((entry) => {
      const record = shardRecords.get(entry.name)
      const study = record?.study || entry.name
      return {
        path: `../../harmonization/harmonization_qc/${entry.name}/report.html`,
        artifactId: entry.name,
        study,
        shard: record && record.shard !== 'single' ? record.shard : null,
        tissue: record?.tissue || null,
      }
    })
    .filter((entry) => !selected || selected.has(entry.study))
    .sort(
      (left, right) =>
        left.study.localeCompare(right.study) || left.artifactId.localeCompare(right.artifactId),
    )
}

export async function studyReportNames(input) {
  return (await studyReportEntries(input)).map((entry) => entry.path)
}

// HTML is stored under a release-specific path so cached reports cannot be
// mistaken for another release. Companion downloads are intentionally omitted.
export async function exportReports(input, stage, releaseId, cellTypes, onProgress) {
  const { cells: manifestCells } = await readDifferentialExpressionIndex(input, {
    required: cellTypes.length > 0,
  })
  const directories = new Map(manifestCells.map((cell) => [cell.id, cell.sourceDirectory]))
  const missingDirectories = cellTypes.map((cell) => cell.id).filter((id) => !directories.has(id))
  if (missingDirectories.length)
    throw new Error(`DE index cell types are absent from manifests: ${missingDirectories.join(', ')}`)
  const reports = []
  const trajectoryTissues = [...new Set([
    ...manifestCells.map((cell) => cell.tissue),
    ...cellTypes.map((cell) => cell.tissue),
  ].filter(Boolean))].sort()
  const candidates = [
    ...(await studyReportEntries(input)).map((entry) => ({
      source: resolve(input, entry.path),
      name: entry.path.replace('../../', ''),
      label: `${entry.study}${entry.shard ? ` · shard ${entry.shard}` : ''} harmonization diagnostics`,
      study: entry.study,
      shard: entry.shard,
    })),
    ...cellTypes.map((cell) => ({
      source: join(directories.get(cell.id) || '', 'report.html'),
      name: `analysis/per_type/${cell.id}/differential_expression/report.html`,
      label: `${cell.label} differential expression`,
      cellType: cell.label,
      warning:
        cell.warning ||
        (cell.analysisMode === 'test_only' ? 'Test-only results are not biological evidence.' : null),
    })),
    {
      source: join(input, '..', 'combined', 'trajectory', 'report.html'),
      name: 'analysis/combined/trajectory/report.html',
      label: 'Global cross-tissue trajectories',
      cellType: null,
      warning:
        cellTypes
          .map(
            (cell) =>
              cell.warning ||
              (cell.analysisMode === 'test_only' ? 'Test-only results are not biological evidence.' : null),
          )
          .find(Boolean) || null,
    },
    ...trajectoryTissues.map((tissue) => ({
      source: join(input, '..', tissue, 'combined', 'trajectory', 'report.html'),
      name: `analysis/${tissue}/combined/trajectory/report.html`,
      label: `${tissue[0].toUpperCase()}${tissue.slice(1)} within-tissue trajectories`,
      cellType: null,
      warning:
        cellTypes
          .filter((cell) => cell.tissue === tissue)
          .map((cell) =>
            cell.warning ||
            (cell.analysisMode === 'test_only' ? 'Test-only results are not biological evidence.' : null),
          )
          .find(Boolean) || null,
    })),
  ]
  let processed = 0
  for (const candidate of candidates) {
    processed += 1
    onProgress?.(`Checking report ${processed}/${candidates.length}: ${candidate.name}`)
    if (!(await exists(candidate.source))) continue
    const path = `reports/${releaseId}/${candidate.name}`
    const target = join(stage, path)
    await mkdir(dirname(target), { recursive: true })
    await copyFile(candidate.source, target)
    reports.push({
      path,
      kind: 'report',
      label: candidate.label,
      cellType: candidate.cellType,
      study: candidate.study,
      shard: candidate.shard,
      warning: candidate.warning,
      bytes: (await stat(target)).size,
      sha256: await hashFile(target, (bytesRead) =>
        onProgress?.(
          `Still hashing copied report ${candidate.name} (${(bytesRead / 1024 / 1024).toFixed(1)} MiB read)`,
        ),
      ),
    })
    onProgress?.(`Copied and hashed report: ${candidate.name}`)
  }
  // QC figures are published through a named, versioned asset manifest.
  const qcRoot = resolve(input, '../../harmonization/harmonization_qc')
  for (const entry of await studyReportEntries(input)) {
    const manifestPath = join(qcRoot, entry.artifactId, 'qc-assets.json')
    const manifestBytes = await optional(manifestPath)
    if (!manifestBytes) continue
    const manifest = JSON.parse(manifestBytes.toString('utf8'))
    if (manifest.schemaVersion !== 1 || !Array.isArray(manifest.assets))
      throw new Error(`Invalid QC asset manifest: ${manifestPath}`)
    for (const asset of manifest.assets) {
      if (
        !asset ||
        !['study_umap', 'study_heatmap'].includes(asset.name) ||
        typeof asset.label !== 'string' ||
        typeof asset.path !== 'string' ||
        typeof asset.sha256 !== 'string' ||
        asset.path.startsWith('/') ||
        asset.path.split('/').includes('..')
      )
        throw new Error(`Invalid QC figure entry in ${manifestPath}`)
      const source = resolve(qcRoot, entry.artifactId, asset.path)
      const relativeSource = relative(join(qcRoot, entry.artifactId), source)
      if (relativeSource.startsWith('..') || isAbsolute(relativeSource))
        throw new Error(`QC figure path escapes its report directory: ${asset.path}`)
      const bytes = await readFile(source)
      if (createHash('sha256').update(bytes).digest('hex') !== asset.sha256)
        throw new Error(`QC figure checksum disagrees with ${manifestPath}: ${asset.path}`)
      const imageName = asset.name.replace(/^study_/, '')
      const path = `images/${releaseId}/studies/${entry.artifactId}-${imageName}.png`
      const target = join(stage, path)
      await mkdir(dirname(target), { recursive: true })
      const optimized = optimizePng(bytes)
      await writeFile(target, optimized)
      reports.push({
        path,
        kind: asset.name,
        label: asset.label,
        study: entry.study,
        shard: entry.shard || undefined,
        bytes: optimized.length,
        sha256: createHash('sha256').update(optimized).digest('hex'),
      })
    }
  }
  for (const report of reports) {
    if (report.kind !== 'report') continue
    const html = (await readFile(join(stage, report.path))).toString('utf8')
    const missing = new Set()
    for (const match of html.matchAll(/<a\b[^>]*\bhref\s*=\s*(["'])(.*?)\1/gi)) {
      const href = match[2]
      if (!href || /^(?:[a-z][a-z0-9+.-]*:|#|\/\/)/i.test(href)) continue
      const name = href.split(/[?#]/, 1)[0]
      if (!name) continue
      const target = resolve(stage, dirname(report.path), name)
      const rel = relative(stage, target)
      if (rel.startsWith('..') || isAbsolute(rel)) {
        missing.add(href)
        continue
      }
      try {
        await access(target)
      } catch (error) {
        if (error.code !== 'ENOENT') throw error
        missing.add(href)
      }
    }
    report.unavailableCompanions = [...missing].sort()
  }
  if (reports.length) {
    const reportRoot = join(stage, 'reports', releaseId)
    const script = fileURLToPath(new URL('../../scripts/render_report_index.py', import.meta.url))
    execFileSync(
      'python3',
      [
        script,
        '--outdir',
        reportRoot,
        '--run-manifest',
        resolve(input, '../../run_manifest.json'),
        '--studies-config',
        fileURLToPath(new URL('../../config/studies.json', import.meta.url)),
      ],
      { stdio: 'inherit' },
    )
    const indexPath = `reports/${releaseId}/index.html`
    const bytes = await readFile(join(stage, indexPath))
    reports.push({
      path: indexPath,
      kind: 'report_index',
      label: 'Analysis report index',
      bytes: bytes.length,
      sha256: createHash('sha256').update(bytes).digest('hex'),
    })
  }
  return reports
}
