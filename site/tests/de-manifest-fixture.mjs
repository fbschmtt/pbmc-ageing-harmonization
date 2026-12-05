import { mkdir, writeFile } from 'node:fs/promises'
import { join } from 'node:path'

export async function writeDeManifest(input, records) {
  const grouped = new Map()
  for (const record of records) {
    const cells = grouped.get(record.tissue) || []
    cells.push(record)
    grouped.set(record.tissue, cells)
  }
  const directory = join(input, 'manifests')
  await mkdir(directory, { recursive: true })
  for (const [tissue, cells] of grouped) {
    await writeFile(
      join(directory, `${tissue}.json`),
      JSON.stringify({
        schema_version: 1,
        kind: 'site_differential_expression_index',
        tissue,
        cell_types: cells,
      }),
    )
  }
}
