import type { CrossTypeIndex, CrossTypeGene } from '../../data/crossType'

export function visibleGenes(index: CrossTypeIndex, query: string, minimum: number) {
  const text = query.trim().toUpperCase()
  return index.genes.filter((row) => row.significant >= minimum && row.gene.toUpperCase().includes(text))
}
export type CrossTypeSortKey = 'gene' | 'tested' | 'significant' | 'effect' | 'direction' | 'blood' | 'brain'
export function sortGenes<T extends CrossTypeIndex['genes'][number]>(
  genes: T[],
  key: CrossTypeSortKey,
  direction: 'asc' | 'desc',
) {
  const signMix = (positive: number, negative: number) => Math.min(positive, negative)
  const value = (row: T): number | string => {
    if (key === 'gene') return row.gene.toLocaleUpperCase()
    if (key === 'tested') return row.tested
    if (key === 'significant') return row.significant
    if (key === 'effect') return row.maxAbsoluteOldestEffect ?? -1
    if (key === 'direction') return signMix(row.oldestPositive, row.oldestNegative)
    if (key === 'blood') return signMix(row.oldestBloodPositive, row.oldestBloodNegative)
    return signMix(row.oldestBrainPositive, row.oldestBrainNegative)
  }
  return [...genes].sort((a, b) => {
    const left = value(a), right = value(b)
    const order = typeof left === 'string' && typeof right === 'string'
      ? left.localeCompare(right)
      : Number(left) - Number(right)
    return (direction === 'asc' ? order : -order) || a.gene.localeCompare(b.gene)
  })
}
export function orderedResults(index: CrossTypeIndex, detail: CrossTypeGene) {
  const records = new Map(detail.records.map((row) => [row.cellType, row]))
  return index.cellTypes.map((cellType) => {
    const [tissue, label] = cellType.includes('::') ? cellType.split('::', 2) : ['', cellType]
    return { cellType, tissue, label, result: records.get(cellType) ?? null }
  })
}
export function patternExtent(patterns: { mean: number[] }[]) {
  return Math.max(0.25, ...patterns.flatMap((pattern) => pattern.mean.map(Math.abs)))
}
export function patternPoints(values: number[], maximum = Math.max(0.25, ...values.map(Math.abs))) {
  return values
    .map((value, i) => `${30 + (i / Math.max(1, values.length - 1)) * 260},${78 - (value / maximum) * 50}`)
    .join(' ')
}
