import { describe, expect, it } from 'vitest'
import { cellTypeColor } from './cellTypeColors'
import { tissueMarker } from '../data/cellTypeHierarchy'

describe('volcano visual encodings', () => {
  it('assigns stable shades within each tissue-scoped hierarchy color family', () => {
    const excitatory = cellTypeColor('EN_L2_3_IT', 'brain')
    expect(excitatory).toMatch(/^#[0-9a-f]{6}$/i)
    expect(cellTypeColor('EN_L2_3_IT', 'brain')).toBe(excitatory)
    expect(cellTypeColor('EN_L4_IT', 'brain')).not.toBe(excitatory)
    expect(cellTypeColor('Astro', 'brain')).not.toBe(excitatory)
    expect(cellTypeColor('PC', 'brain')).not.toBe(cellTypeColor('PC', 'pbmc'))
  })

  it('keeps the existing palette for selector callers without tissue context', () => {
    expect(cellTypeColor('Naive CD4 T cell')).toBe('#597FC6')
  })

  it('uses configured markers for brain and PBMC, including blood aliases', () => {
    expect(tissueMarker('brain')).toBe('square')
    expect(tissueMarker('pbmc')).toBe('circle')
    expect(tissueMarker('blood')).toBe('circle')
  })
})
