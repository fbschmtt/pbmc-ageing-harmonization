import { expect, it } from 'vitest'
import { validAsset, type CrossTypeIndex, type CrossTypeGene } from '../../data/contracts.mjs'
import { orderedResults, sortGenes, visibleGenes, patternExtent, patternPoints } from './crossTypeView'

const index: CrossTypeIndex = {
  schemaVersion: 1,
  cellTypes: ['A', 'B'],
  genes: [
    { gene: 'GENE1', significant: 2, tested: 2, oldestEffectTypes: 2, oldestPositive: 1, oldestNegative: 1, oldestBloodPositive: 1, oldestBloodNegative: 0, oldestBrainPositive: 0, oldestBrainNegative: 1, maxAbsoluteOldestEffect: 0.4 },
    { gene: 'GENE2', significant: 0, tested: 1, oldestEffectTypes: 1, oldestPositive: 1, oldestNegative: 0, oldestBloodPositive: 1, oldestBloodNegative: 0, oldestBrainPositive: 0, oldestBrainNegative: 0, maxAbsoluteOldestEffect: 0.7 },
  ],
  geneBuckets: {},
  deFdr: 0.05,
  clusterFdr: 0.001,
  referenceBin: '20-30',
  commonBins: [],
  exclusions: [],
  clusters: [],
}
it('filters by recurrence and gene name without changing tested denominators', () => {
  expect(visibleGenes(index, 'gene', 1)).toEqual([index.genes[0]])
  expect(visibleGenes(index, 'gene2', 0)[0].tested).toBe(1)
})
it('represents an absent cell type separately from a nonsignificant result', () => {
  const detail: CrossTypeGene = {
    gene: 'GENE1',
    pattern: null,
    records: [
      {
        cellType: 'A',
        tested: true,
        significant: false,
        clusterSignificant: false,
        padj: 0.5,
        effect: 0.2,
        ageBin: '30-40',
        oldestCommonEffect: -0.3,
      },
    ],
  }
  expect(orderedResults(index, detail).map((row) => row.result?.tested ?? null)).toEqual([true, null])
})
it('keeps same-named cell types separate and exposes their tissues', () => {
  const acrossTissues: CrossTypeIndex = { ...index, cellTypes: ['blood::Astro', 'brain::Astro'] }
  expect(orderedResults(acrossTissues, { gene: 'GENE1', pattern: null, records: [] })).toEqual([
    { cellType: 'blood::Astro', tissue: 'blood', label: 'Astro', result: null },
    { cellType: 'brain::Astro', tissue: 'brain', label: 'Astro', result: null },
  ])
})
it('rejects impossible significance and duplicate cell-type records', () => {
  const record = {
    cellType: 'A',
    tested: false,
    significant: true,
    clusterSignificant: false,
    padj: null,
    effect: null,
    ageBin: null,
    oldestCommonEffect: null,
  }
  expect(
    validAsset('crossTypeGenes', {
      schemaVersion: 1,
      genes: { GENE1: { gene: 'GENE1', records: [record], pattern: null } },
    }),
  ).toBe(false)
  record.significant = false
  expect(
    validAsset('crossTypeGenes', {
      schemaVersion: 1,
      genes: { GENE1: { gene: 'GENE1', records: [record, record], pattern: null } },
    }),
  ).toBe(false)
})
it('renders finite paths even for a zero profile or a single shared bin', () => {
  expect(patternPoints([0])).toBe('30,78')
  expect(patternPoints([0, -1, 1])).not.toContain('NaN')
})

it('rejects a malformed reference age bin and malformed discovery metrics', () => {
  expect(validAsset('crossType', { ...index, referenceBin: 'undefined-NaN' })).toBe(false)
  expect(validAsset('crossType', { ...index, genes: [{ ...index.genes[0], oldestPositive: 4 }] })).toBe(false)
})

it('sorts oldest-bin effect strength and direction disagreement', () => {
  expect(sortGenes(index.genes, 'tested', 'desc').map((row) => row.gene)).toEqual(['GENE1', 'GENE2'])
  expect(sortGenes(index.genes, 'effect', 'desc').map((row) => row.gene)).toEqual(['GENE2', 'GENE1'])
  expect(sortGenes(index.genes, 'direction', 'desc').map((row) => row.gene)).toEqual(['GENE1', 'GENE2'])
})

it('uses one vertical scale without amplifying lower-amplitude pattern means', () => {
  const extent = patternExtent([{ mean: [0, 2] }, { mean: [0, 1] }])
  expect(extent).toBe(2)
  expect(patternPoints([0, 2], extent)).toBe('30,78 290,28')
  expect(patternPoints([0, 1], extent)).toBe('30,78 290,53')
  expect(patternExtent([])).toBe(0.25)
})
