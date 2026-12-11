import { afterEach, expect, it } from 'vitest'
import { mkdtemp, mkdir, readFile, rm, writeFile } from 'node:fs/promises'
import { tmpdir } from 'node:os'
import { join } from 'node:path'
import { exportAtlas } from './export.mjs'
import { writeDeManifest } from '../tests/de-manifest-fixture.mjs'

const roots = []
afterEach(async () => {
  await Promise.all(roots.splice(0).map((root) => rm(root, { recursive: true, force: true })))
})

async function writeCellType(input, directory, referenceCpm) {
  const result = join(input, directory, 'differential_expression')
  await mkdir(result, { recursive: true })
  await writeFile(
    join(result, 'run_metadata.json'),
    JSON.stringify({
      cell_type: 'CD14 monocyte',
      tissue: 'blood',
      models: [{
        model: 'merged',
        status: 'complete',
        n_samples: 8,
        design: '~ age',
        results_by_covariate: { age: 'merged.csv' },
      }],
    }),
  )
  await writeFile(join(result, 'merged.csv'), 'gene,log2FoldChange,padj,contrast\nGENE1,0.2,0.01,per decade\n')
  await writeFile(
    join(result, 'reference_expression.csv'),
    `gene,cell_type,reference_bin,n_studies,n_samples,reference_cpm\nGENE1,CD14 monocyte,20-30,2,8,${referenceCpm}\n`,
  )
}

it('exports only cell types declared by the tissue analysis manifest', async () => {
  const root = await mkdtemp(join(tmpdir(), 'atlas-duplicate-cell-type-'))
  roots.push(root)
  const input = join(root, 'per_type')
  const output = join(root, 'data', 'de-index.json')
  await writeCellType(input, 'cd14-monocyte', 99)
  await writeCellType(input, 'blood-cd14-monocyte', 1.5)
  await writeDeManifest(input, [{
    id: 'blood-cd14-monocyte',
    label: 'CD14 monocyte',
    tissue: 'blood',
    directory: 'blood-cd14-monocyte/differential_expression',
  }])

  await exportAtlas(input, output)

  const release = JSON.parse(await readFile(output, 'utf8'))
  expect(release.cellTypes).toHaveLength(1)
  expect(release.cellTypes[0].id).toBe('blood-cd14-monocyte')
  const reference = JSON.parse(
    await readFile(join(root, 'data', 'reference-expression', 'blood-cd14-monocyte.json'), 'utf8'),
  )
  expect(reference.genes.GENE1.cpm).toBe(1.5)
})

it('omits reference-expression assets when the source table has no data rows', async () => {
  const root = await mkdtemp(join(tmpdir(), 'atlas-empty-reference-expression-'))
  roots.push(root)
  const input = join(root, 'per_type')
  const output = join(root, 'data', 'de-index.json')
  await writeCellType(input, 'blood-cd14-monocyte', 0)
  await writeFile(
    join(input, 'blood-cd14-monocyte', 'differential_expression', 'reference_expression.csv'),
    'gene,cell_type,reference_bin,n_studies,n_samples,reference_cpm\n',
  )
  await writeDeManifest(input, [{
    id: 'blood-cd14-monocyte',
    label: 'CD14 monocyte',
    tissue: 'blood',
    directory: 'blood-cd14-monocyte/differential_expression',
  }])

  await exportAtlas(input, output)

  const release = JSON.parse(await readFile(output, 'utf8'))
  expect(release.cellTypes[0].referenceExpressionAsset).toBeUndefined()
  await expect(readFile(join(root, 'data', 'reference-expression', 'blood-cd14-monocyte.json'))).rejects.toMatchObject({
    code: 'ENOENT',
  })
})
