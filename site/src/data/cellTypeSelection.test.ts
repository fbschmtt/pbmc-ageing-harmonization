import { expect, it } from 'vitest'
import {
  cellTypeSelectionKey,
  cellTypeSelectionLabel,
  cellTypeSelectionTissue,
  fallbackCellType,
  findCellType,
} from './cellTypeSelection'

const cells = [
  { id: 'pbmc-astro', label: 'Astro', tissue: 'pbmc' },
  { id: 'brain-astro', label: 'Astro', tissue: 'brain' },
]

it('keeps same-named cell types distinct by tissue and accepts blood aliases', () => {
  expect(cellTypeSelectionKey('blood', 'Astro')).toBe('pbmc::Astro')
  expect(findCellType(cells, 'brain::Astro')?.id).toBe('brain-astro')
  expect(findCellType(cells, 'pbmc::Astro')?.id).toBe('pbmc-astro')
})

it('resolves unique legacy labels but declines ambiguous ones', () => {
  expect(findCellType(cells, 'Astro')).toBeUndefined()
  expect(findCellType(cells.slice(0, 1), 'Astro')?.id).toBe('pbmc-astro')
})

it('recognizes brain-prefixed legacy entries without a tissue field', () => {
  const legacy = [{ id: 'blood-treg', label: 'Treg' }, { id: 'brain-astro', label: 'Astro' }]
  expect(findCellType(legacy, 'brain::Astro')?.id).toBe('brain-astro')
  expect(fallbackCellType(legacy, 'brain::Astro', 'blood-treg')).toBeUndefined()
  expect(fallbackCellType([{ id: 'blood-pc', label: 'PC' }, { id: 'brain-pc', label: 'PC' }], 'PC', null)).toBeUndefined()
})

it('chooses the current or first available cell as a fallback but leaves ambiguous legacy labels alone', () => {
  const fallbackCells = [
    { id: 'pbmc-naive', label: 'Naive CD4 T cell', tissue: 'pbmc' },
    { id: 'brain-astro', label: 'Astro', tissue: 'brain' },
  ]
  expect(fallbackCellType(fallbackCells, 'pbmc::CD56dim NK cell', 'brain::Astro')?.id).toBe('brain-astro')
  expect(fallbackCellType(fallbackCells, 'pbmc::CD56dim NK cell', null)?.id).toBe('pbmc-naive')
  expect(fallbackCellType(cells, 'Astro', null)).toBeUndefined()
})

it('shows a readable label for tissue-qualified selections', () => {
  expect(cellTypeSelectionLabel('brain::Astro')).toBe('Astro')
  expect(cellTypeSelectionLabel('Astro')).toBe('Astro')
  expect(cellTypeSelectionLabel(null)).toBe('')
  expect(cellTypeSelectionTissue('brain::Astro')).toBe('brain')
  expect(cellTypeSelectionTissue('blood::Astro')).toBe('pbmc')
  expect(cellTypeSelectionTissue('Astro')).toBeNull()
})
