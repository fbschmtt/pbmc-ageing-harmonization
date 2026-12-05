import { readFile, readdir } from 'node:fs/promises'
import { isAbsolute, join, relative, resolve } from 'node:path'

const manifestDirectoryName = 'manifests'

export async function readDifferentialExpressionIndex(input, { required = true } = {}) {
  const root = resolve(input)
  const manifestDirectory = join(root, manifestDirectoryName)
  let entries
  try {
    entries = await readdir(manifestDirectory, { withFileTypes: true })
  } catch (error) {
    if (error.code === 'ENOENT' && !required) return { cells: [], manifestPaths: [] }
    if (error.code === 'ENOENT')
      throw new Error(`No differential-expression manifests found in ${manifestDirectory}`, {
        cause: error,
      })
    throw error
  }
  const manifestFiles = entries
    .filter((entry) => entry.isFile() && entry.name.endsWith('.json'))
    .sort((left, right) => left.name.localeCompare(right.name))
  if (!manifestFiles.length && required)
    throw new Error(`No differential-expression manifests found in ${manifestDirectory}`)

  const cells = []
  const identities = new Set()
  const ids = new Set()
  for (const entry of manifestFiles) {
    const path = join(manifestDirectory, entry.name)
    const manifest = JSON.parse(await readFile(path, 'utf8'))
    if (
      manifest.schema_version !== 1 ||
      manifest.kind !== 'site_differential_expression_index' ||
      typeof manifest.tissue !== 'string' ||
      !Array.isArray(manifest.cell_types)
    )
      throw new Error(`${path}: invalid differential-expression manifest`)

    for (const cell of manifest.cell_types) {
      if (
        !cell ||
        typeof cell.id !== 'string' ||
        !cell.id ||
        typeof cell.label !== 'string' ||
        !cell.label ||
        cell.tissue !== manifest.tissue ||
        typeof cell.directory !== 'string' ||
        !cell.directory
      )
        throw new Error(`${path}: invalid cell-type record`)
      const directory = resolve(root, cell.directory)
      const directoryRelative = relative(root, directory)
      if (!directoryRelative || directoryRelative.startsWith('..') || isAbsolute(directoryRelative))
        throw new Error(`${path}: unsafe cell-type directory ${cell.directory}`)
      const identity = `${cell.tissue}\u0000${cell.label}`
      if (ids.has(cell.id) || identities.has(identity))
        throw new Error(`${path}: duplicate differential-expression cell type ${cell.tissue}/${cell.label}`)
      ids.add(cell.id)
      identities.add(identity)
      cells.push({ ...cell, sourceDirectory: directory })
    }
  }
  return { cells, manifestPaths: manifestFiles.map((entry) => join(manifestDirectory, entry.name)) }
}
