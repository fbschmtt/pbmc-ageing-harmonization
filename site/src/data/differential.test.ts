import { describe, expect, it } from 'vitest'
import { findDifferentialCell } from './differential'
import type { DifferentialRelease } from './contracts.mjs'

const release = {
  schemaVersion: 1,
  releaseId: 'mixed',
  source: 'test',
  cellTypes: [
    { id: 'pbmc-astro', label: 'Astro', tissue: 'pbmc', analysisMode: 'standard', warning: null, trajectoryAsset: null, models: [] },
    { id: 'brain-astro', label: 'Astro', tissue: 'brain', analysisMode: 'standard', warning: null, trajectoryAsset: null, models: [] },
  ],
} as DifferentialRelease

describe('findDifferentialCell', () => {
  it('resolves duplicate cell-type labels by tissue', () => {
    expect(findDifferentialCell(release, 'Astro', 'brain')?.id).toBe('brain-astro')
    expect(findDifferentialCell(release, 'Astro', 'pbmc')?.id).toBe('pbmc-astro')
  })
})
