import { describe, expect, it } from 'vitest'
import hierarchyConfig from '../../../config/frontend.json'
import { compositionScopes, groupCellTypes } from './cellTypeHierarchy'

describe('groupCellTypes', () => {
  it('uses the declared biological hierarchy rather than input order', () => {
    const groups = groupCellTypes(['Memory B cell', 'Astro', 'EN_L2_3_IT'])
    expect(groups.map((group) => group.label)).toEqual([
      'Brain — neurons — excitatory',
      'Brain — glia',
      'PBMC — B and plasma cells',
    ])
  })

  it('retains unknown cell types in Other', () => {
    expect(groupCellTypes(['Future cell type'])).toEqual([
      { label: 'Other', cellTypes: ['Future cell type'] },
    ])
  })

  it('uses explicitly configured AIFI labels for display groups', () => {
    expect(groupCellTypes(['CD8aa', 'CD14 monocyte', 'CD16 monocyte', 'CD56dim NK cell']).map((group) => group.label)).toEqual([
      'PBMC — T cells',
      'PBMC — NK cells',
      'PBMC — monocytes',
    ])
  })

  it('keeps Oligo in the curated brain glia group', () => {
    expect(groupCellTypes(['Oligo'])).toEqual([
      { label: 'Brain — glia', cellTypes: ['Oligo'] },
    ])
  })

  it('explicitly assigns every configured AIFI L2 label to a frontend group', () => {
    const visit = (node: { match?: { exact?: string[] }; children?: unknown[] }): string[] => [
      ...(node.match?.exact ?? []),
      ...(node.children ?? []).flatMap((child) => visit(child as typeof node)),
    ]
    const configured = new Set(visit(hierarchyConfig.pbmc))
    expect([...configured]).toEqual(expect.arrayContaining([
      'ASDC', 'CD14 monocyte', 'CD16 monocyte', 'CD56bright NK cell', 'CD56dim NK cell',
      'CD8aa', 'DN T cell', 'Effector B cell', 'Erythrocyte', 'ILC', 'Intermediate monocyte',
      'MAIT', 'Memory B cell', 'Memory CD4 T cell', 'Memory CD8 T cell', 'Naive B cell',
      'Naive CD4 T cell', 'Naive CD8 T cell', 'Plasma cell', 'Platelet', 'Progenitor cell',
      'Proliferating NK cell', 'Proliferating T cell', 'Transitional B cell', 'Treg',
      'cDC1', 'cDC2', 'gdT', 'pDC',
    ]))
  })
})

describe('compositionScopes', () => {
  it('provides nested lymphocyte scopes without mixing in myeloid cells', () => {
    const scopes = compositionScopes([
      { tissue: 'pbmc', cellType: 'Memory CD4 T cell' },
      { tissue: 'pbmc', cellType: 'Memory B cell' },
      { tissue: 'pbmc', cellType: 'CD56dim NK cell' },
      { tissue: 'pbmc', cellType: 'CD14 monocyte' },
    ])
    expect(scopes.find((scope) => scope.id === 'pbmc-lymphocytes')?.cellTypes).toEqual([
      'Memory CD4 T cell',
      'Memory B cell',
      'CD56dim NK cell',
    ])
    expect(scopes.find((scope) => scope.id === 'pbmc-myeloid')?.cellTypes).toEqual(['CD14 monocyte'])
  })

  it('keeps unclassified types visible at tissue level but out of narrower scopes', () => {
    const scopes = compositionScopes([
      { tissue: 'pbmc', cellType: 'Memory B cell' },
      { tissue: 'pbmc', cellType: 'Future cell type' },
    ])
    expect(scopes.find((scope) => scope.id === 'pbmc')?.cellTypes).toEqual([
      'Memory B cell',
      'Future cell type',
    ])
    expect(scopes.find((scope) => scope.id === 'pbmc-lymphocytes')?.cellTypes).toEqual(['Memory B cell'])
  })

  it('keeps brain cell types within brain scopes when both tissues are present', () => {
    const scopes = compositionScopes([
      { tissue: 'pbmc', cellType: 'CD14 monocyte' },
      { tissue: 'brain', cellType: 'EN_L2_3_IT' },
      { tissue: 'brain', cellType: 'Astro' },
    ])
    expect(scopes.find((scope) => scope.id === 'brain')?.cellTypes).toEqual(['EN_L2_3_IT', 'Astro'])
    expect(scopes.find((scope) => scope.id === 'brain-excitatory')?.cellTypes).toEqual(['EN_L2_3_IT'])
    expect(scopes.find((scope) => scope.id === 'brain-glia')?.cellTypes).toEqual(['Astro'])
    expect(scopes.find((scope) => scope.id === 'pbmc')?.cellTypes).toEqual(['CD14 monocyte'])
  })
})
