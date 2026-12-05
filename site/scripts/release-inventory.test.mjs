import { afterEach, describe, expect, it } from 'vitest'
import { mkdtemp, mkdir, rm, writeFile } from 'node:fs/promises'
import { tmpdir } from 'node:os'
import { join } from 'node:path'
import { releaseInventory } from './release-inventory.mjs'

let root
afterEach(async () => {
  if (root) await rm(root, { recursive: true, force: true })
})

describe('release inventory', () => {
  it('resolves tissue-prefixed output IDs against unprefixed analysis slugs', async () => {
    root = await mkdtemp(join(tmpdir(), 'atlas-inventory-'))
    const input = join(root, 'analysis/per_type')
    const blood = join(input, 'blood-cd14-monocyte/differential_expression')
    const brain = join(input, 'brain-astro/differential_expression')
    const combined = join(root, 'analysis/combined/differential_expression')
    await mkdir(blood, { recursive: true })
    await mkdir(brain, { recursive: true })
    await mkdir(join(input, 'manifests'), { recursive: true })
    await mkdir(combined, { recursive: true })
    await writeFile(
      join(input, 'manifests/blood.json'),
      JSON.stringify({
        schema_version: 1,
        kind: 'site_differential_expression_index',
        tissue: 'blood',
        cell_types: [{
          id: 'blood-cd14-monocyte',
          label: 'CD14 monocyte',
          tissue: 'blood',
          directory: 'blood-cd14-monocyte/differential_expression',
        }],
      }),
    )
    await writeFile(
      join(input, 'manifests/brain.json'),
      JSON.stringify({
        schema_version: 1,
        kind: 'site_differential_expression_index',
        tissue: 'brain',
        cell_types: [{
          id: 'brain-astro',
          label: 'Astro',
          tissue: 'brain',
          directory: 'brain-astro/differential_expression',
        }],
      }),
    )
    for (const [directory, label, tissue] of [
      [blood, 'CD14 monocyte', 'blood'],
      [brain, 'Astro', 'brain'],
    ])
      await writeFile(join(directory, 'run_metadata.json'), JSON.stringify({
        cell_type: label,
        tissue,
        models: [],
      }))
    await writeFile(
      join(combined, 'differential_expression.json'),
      JSON.stringify({
        cell_types: [{ slug: 'cd14-monocyte', cell_type: 'CD14 monocyte', tissue: 'blood' }],
        results_by_cell_type: { 'cd14-monocyte': {} },
      }),
    )

    const result = await releaseInventory(input, {
      cellTypes: [{ id: 'blood-cd14-monocyte' }, { id: 'brain-astro' }],
    })
    expect(result.inventory.map(({ id }) => id)).toEqual(['blood-cd14-monocyte', 'brain-astro'])
    expect(result.analysis.expectedCellTypes).toEqual(['blood-cd14-monocyte'])
  })
})
