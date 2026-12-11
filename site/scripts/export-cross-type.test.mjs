import { afterEach, expect, it } from 'vitest'
import { mkdtemp, mkdir, readFile, writeFile, rm } from 'node:fs/promises'
import { join } from 'node:path'
import { tmpdir } from 'node:os'
import { exportCrossType } from './export-cross-type.mjs'
import { sourceInventory } from './release-sources.mjs'
import { geneBucket } from '../src/data/geneBucket.mjs'
import { writeCrossTypeFixture } from '../tests/cross-type-fixture.mjs'

const roots = []
afterEach(async () => {
  for (const root of roots.splice(0)) await rm(root, { recursive: true, force: true })
})
async function fixture() {
  const root = await mkdtemp(join(tmpdir(), 'cross-type-'))
  roots.push(root)
  const input = join(root, 'analysis/per_type'),
    output = join(root, 'data/de-index.json')
  await mkdir(input, { recursive: true })
  await mkdir(join(root, 'data'))
  await mkdir(join(root, 'data/age-previews'), { recursive: true })
  for (const [file, gene1, gene2] of [
    ['cd14.json', 0.3, -0.6],
    ['naive.json', -0.5, 0.2],
  ])
    await writeFile(join(root, 'data/age-previews', file), JSON.stringify({
      schemaVersion: 1,
      referenceBin: '20-30',
      design: '~ age_bin',
      genes: {
        GENE1: [{ bin: '80-90', effect: gene1 }],
        GENE2: [{ bin: '80-90', effect: gene2 }],
      },
    }))
  const combined = join(input, '../combined/trajectory')
  await writeCrossTypeFixture(combined)
  return {
    input,
    output,
    combined,
    root,
    cells: [
      { id: 'cd14-monocyte', label: 'CD14 monocyte', tissue: 'pbmc', trajectoryAsset: 'age-previews/cd14.json' },
      { id: 'naive-cd4-t-cell', label: 'Naive CD4 T cell', tissue: 'pbmc', trajectoryAsset: 'age-previews/naive.json' },
    ],
  }
}
it('exports named aggregate tables with lazy gene details and preserves signed effects', async () => {
  const { input, output, root, cells } = await fixture()
  await exportCrossType(input, output, cells)
  const index = JSON.parse(await readFile(join(root, 'data/cross-type-index.json'), 'utf8'))
  expect(index.genes[0]).toMatchObject({
    gene: 'GENE1', significant: 2, tested: 2, oldestEffectTypes: 2,
    oldestPositive: 1, oldestNegative: 1, oldestBloodPositive: 1,
    oldestBloodNegative: 1, maxAbsoluteOldestEffect: 0.5,
  })
  expect(index.cellTypeIds['CD14 monocyte']).toBe('cd14-monocyte')
  const bucket = JSON.parse(
    await readFile(join(root, 'data', index.geneBuckets[geneBucket('GENE1')]), 'utf8'),
  )
  expect(bucket.genes.GENE1.records[1].effect).toBe(-0.4)
  expect(bucket.genes.GENE1.records[1].oldestCommonEffect).toBe(-0.5)
  expect(bucket.genes.GENE1.pattern.sameClusterFraction).toBe(0)
  expect(index.clusters[0].mean).toHaveLength(7)
  expect(index.referenceBin).toBe('20-30')
  expect(index.exclusions[0].cellType).toBe('CD16 monocyte')
  const sources = await sourceInventory(input)
  expect(sources.some((source) => source.path.endsWith('/gene_cell_type_significance.csv'))).toBe(true)
})
it('keeps untested results distinct from nonsignificant tests', async () => {
  const { input, output, root, cells } = await fixture()
  await exportCrossType(input, output, cells)
  const bucket = JSON.parse(
    await readFile(join(root, `data/cross-type-genes/${geneBucket('GENE3')}.json`), 'utf8'),
  )
  expect(bucket.genes.GENE3.records.map((row) => [row.tested, row.significant, row.padj])).toEqual([
    [false, false, null],
    [true, false, 0.4],
  ])
})
it('allows older outputs without the optional summary and removes stale optional assets', async () => {
  const { input, output, root, combined, cells } = await fixture()
  await exportCrossType(input, output, cells)
  await rm(join(combined, 'gene_recurrence.csv'))
  await exportCrossType(input, output, cells)
  await expect(readFile(join(root, 'data/cross-type-index.json'))).rejects.toThrow()
})
it('rejects partial named artifacts rather than silently fabricating results', async () => {
  const { input, output, combined, cells } = await fixture()
  await rm(join(combined, 'gene_cell_type_significance.csv'))
  await expect(exportCrossType(input, output, cells)).rejects.toThrow()
})
it('rejects recurrence counts that disagree with the underlying gene/type tests', async () => {
  const { input, output, combined, cells } = await fixture()
  const path = join(combined, 'gene_recurrence.csv')
  await writeFile(path, (await readFile(path, 'utf8')).replace('GENE1,2,2', 'GENE1,2,1'))
  await expect(exportCrossType(input, output, cells)).rejects.toThrow('disagrees')
})
it('rejects duplicate gene/type records', async () => {
  const { input, output, combined, cells } = await fixture()
  const path = join(combined, 'gene_cell_type_significance.csv')
  await writeFile(
    path,
    (await readFile(path, 'utf8')) + 'GENE1,CD14 monocyte,0.0001,True,True,True,0.7,70-80\n',
  )
  await expect(exportCrossType(input, output, cells)).rejects.toThrow('duplicate')
})

it('accepts legacy non-finite values in unrelated analysis metadata', async () => {
  const { input, output, combined, cells } = await fixture()
  const path = join(combined, 'analysis_metadata.json')
  const source = await readFile(path, 'utf8')
  await writeFile(path, source.slice(0, -1) + ',"unused_residual_metric":NaN}')
  await expect(exportCrossType(input, output, cells)).resolves.toBeUndefined()
})
