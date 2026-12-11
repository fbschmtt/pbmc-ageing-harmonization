import { useEffect, useMemo, useState } from 'react'
import { assetFailureKind, type AssetFailureKind } from '../../data/release'
import { loadCrossType, type CrossTypeIndex } from '../../data/crossType'
import { formatNumber } from '../../theme/format'
import { sortGenes, visibleGenes, type CrossTypeSortKey } from './crossTypeView'
import './crossType.css'

const sortLabels: Record<CrossTypeSortKey, string> = {
  gene: 'Gene',
  tested: 'Types tested',
  significant: 'Significant types',
  effect: 'Max |effect|',
  direction: 'Oldest-bin direction',
  blood: 'Blood direction',
  brain: 'Brain direction',
}

export function CrossTypePage({
  preferredGene,
  onSelectGene,
  onOpenGene,
  onOpenTrajectories,
}: {
  preferredGene: string | null
  onSelectGene: (gene: string) => void
  onOpenGene: (gene: string) => void
  onOpenTrajectories: () => void
}) {
  const [index, setIndex] = useState<CrossTypeIndex | null>(null)
  const [error, setError] = useState<AssetFailureKind | null>(null)
  const [query, setQuery] = useState('')
  const [minimum, setMinimum] = useState(0)
  const [page, setPage] = useState(1)
  const [sortKey, setSortKey] = useState<CrossTypeSortKey>('tested')
  const [sortDirection, setSortDirection] = useState<'asc' | 'desc'>('desc')
  const pageSize = 25

  useEffect(() => {
    let active = true
    loadCrossType()
      .then((value) => {
        if (active) setIndex(value)
      })
      .catch((failure) => {
        if (active) setError(assetFailureKind(failure))
      })
    return () => {
      active = false
    }
  }, [])

  useEffect(() => {
    if (index && !preferredGene && index.genes[0]) onSelectGene(index.genes[0].gene)
  }, [index, preferredGene, onSelectGene])

  const selectedGene = index?.genes.find((row) => row.gene === preferredGene)?.gene ?? index?.genes[0]?.gene ?? null
  const visible = useMemo(
    () => (index ? visibleGenes(index, query, minimum) : []),
    [index, query, minimum],
  )
  const sorted = useMemo(
    () => sortGenes(visible, sortKey, sortDirection),
    [visible, sortKey, sortDirection],
  )
  const pageCount = Math.max(1, Math.ceil(sorted.length / pageSize))
  const currentPage = Math.min(page, pageCount)
  const pageGenes = sorted.slice((currentPage - 1) * pageSize, currentPage * pageSize)
  const firstVisible = sorted.length ? (currentPage - 1) * pageSize + 1 : 0
  const lastVisible = Math.min(currentPage * pageSize, sorted.length)

  const changeSort = (key: CrossTypeSortKey) => {
    setPage(1)
    if (key === sortKey) setSortDirection((value) => (value === 'asc' ? 'desc' : 'asc'))
    else {
      setSortKey(key)
      setSortDirection(key === 'gene' ? 'asc' : 'desc')
    }
  }
  const sortButton = (key: CrossTypeSortKey, label = sortLabels[key]) => (
    <button type="button" className="cross-type-sort-button" onClick={() => changeSort(key)}>
      {label}{sortKey === key ? (sortDirection === 'asc' ? ' ↑' : ' ↓') : ''}
    </button>
  )
  const directionLabel = (row: CrossTypeIndex['genes'][number]) => {
    if (row.oldestEffectTypes < 2) return 'Insufficient'
    if (row.oldestPositive > 0 && row.oldestNegative > 0) return 'Discordant'
    if (row.oldestPositive + row.oldestNegative === 0) return 'No direction'
    return 'Concordant'
  }
  const tissueDirections = (positive: number, negative: number) => `+${positive} / −${negative}`

  if (!index)
    return (
      <section className="content-page cross-type-page">
        <h1>Across cell types</h1>
        <p role="status">
          {error === 'unavailable'
            ? 'Cross-type summaries are not available in this release.'
            : error
              ? 'Cross-type summaries could not be loaded for this release.'
              : 'Loading cross-type summaries…'}
        </p>
      </section>
    )

  return (
    <section className="content-page cross-type-page">
      <header className="cross-type-heading">
        <div>
          <p className="eyebrow">Gene discovery</p>
          <h1>Across cell types</h1>
          <p>Find genes with shared or opposing age-bin effects across blood and brain cell types.</p>
        </div>
        <button onClick={onOpenTrajectories}>Explore age-bin trajectories</button>
      </header>
      <p className="cross-type-scope">
        The oldest-bin columns compare the same oldest shared age bin with the reference bin in each type.
        Direction counts include finite estimates; they do not measure replication across studies.
      </p>
      <div className="cross-type-stats" aria-label="Cross-type analysis coverage">
        <div><strong>{index.cellTypes.length}</strong><span>cell types with results</span></div>
        <div><strong>{index.genes.length.toLocaleString()}</strong><span>genes represented</span></div>
        <div>
          <strong>{index.genes.filter((row) => row.significant > 1).length.toLocaleString()}</strong>
          <span>significant in multiple types</span>
        </div>
      </div>
      <section aria-labelledby="recurrence-heading">
        <div className="cross-type-table-heading">
          <div>
            <h2 id="recurrence-heading">Gene signals</h2>
            <p>
              Omnibus FDR &lt; {formatNumber(index.deFdr)}. “Max effect” is the largest absolute estimate in
              {` ${index.commonBins.at(-1) ?? 'the oldest shared bin'}`} vs {index.referenceBin} years.
            </p>
          </div>
          <div className="cross-type-controls">
            <label>
              Find a gene
              <input
                type="search"
                value={query}
                onChange={(event) => {
                  setQuery(event.target.value)
                  setPage(1)
                }}
              />
            </label>
            <label>
              Minimum significant cell types
              <select
                value={minimum}
                onChange={(event) => {
                  setMinimum(Number(event.target.value))
                  setPage(1)
                }}
              >
                {Array.from({ length: index.cellTypes.length + 1 }, (_, value) => (
                  <option key={value} value={value}>{value === 0 ? 'Any' : value}</option>
                ))}
              </select>
            </label>
          </div>
        </div>
        <div className="cross-type-gene-list">
          <table>
            <thead>
              <tr>
                <th aria-sort={sortKey === 'gene' ? (sortDirection === 'asc' ? 'ascending' : 'descending') : 'none'}>{sortButton('gene')}</th>
                <th aria-sort={sortKey === 'tested' ? (sortDirection === 'asc' ? 'ascending' : 'descending') : 'none'}>{sortButton('tested')}</th>
                <th aria-sort={sortKey === 'significant' ? (sortDirection === 'asc' ? 'ascending' : 'descending') : 'none'}>{sortButton('significant')}</th>
                <th aria-sort={sortKey === 'effect' ? (sortDirection === 'asc' ? 'ascending' : 'descending') : 'none'}>{sortButton('effect', `Max |effect| · ${index.commonBins.at(-1) ?? 'oldest'}`)}</th>
                <th aria-sort={sortKey === 'direction' ? (sortDirection === 'asc' ? 'ascending' : 'descending') : 'none'}>{sortButton('direction')}</th>
                <th aria-sort={sortKey === 'blood' ? (sortDirection === 'asc' ? 'ascending' : 'descending') : 'none'}>{sortButton('blood')}</th>
                <th aria-sort={sortKey === 'brain' ? (sortDirection === 'asc' ? 'ascending' : 'descending') : 'none'}>{sortButton('brain')}</th>
              </tr>
            </thead>
            <tbody>
              {pageGenes.map((row) => (
                <tr key={row.gene} className={row.gene === selectedGene ? 'is-selected' : ''}>
                  <th>
                    <button className="cross-type-gene-link" onClick={() => onOpenGene(row.gene)}>
                      {row.gene}
                    </button>
                  </th>
                  <td>{row.tested}</td>
                  <td>{row.significant}</td>
                  <td>{row.maxAbsoluteOldestEffect === null ? '—' : formatNumber(row.maxAbsoluteOldestEffect)}</td>
                  <td>
                    <span className={`cross-type-direction cross-type-direction-${directionLabel(row).toLowerCase().replaceAll(' ', '-')}`}>
                      {directionLabel(row)}
                    </span>
                    <small>{tissueDirections(row.oldestPositive, row.oldestNegative)}</small>
                  </td>
                  <td>{tissueDirections(row.oldestBloodPositive, row.oldestBloodNegative)}</td>
                  <td>{tissueDirections(row.oldestBrainPositive, row.oldestBrainNegative)}</td>
                </tr>
              ))}
            </tbody>
          </table>
          {!sorted.length && <p role="status">No genes match these filters.</p>}
        </div>
        {sorted.length > 0 && (
          <nav className="cross-type-pagination" aria-label="Gene results pages">
            <span className="cross-type-page-count" aria-live="polite">
              Showing {firstVisible}–{lastVisible} of {sorted.length.toLocaleString()} genes · page {currentPage} of {pageCount}
            </span>
            <div>
              <button type="button" disabled={currentPage === 1} onClick={() => setPage(currentPage - 1)}>Previous</button>
              <button type="button" disabled={currentPage === pageCount} onClick={() => setPage(currentPage + 1)}>Next</button>
            </div>
          </nav>
        )}
      </section>
    </section>
  )
}
