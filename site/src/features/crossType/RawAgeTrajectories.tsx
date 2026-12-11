import { useEffect, useState } from 'react'
import { loadAgePreview } from '../../data/agePreview'
import type { Cell } from '../../data/contracts.mjs'
import { formatNumber } from '../../theme/format'

type Series = {
  cellType: string
  tissue: string
  referenceBin: string
  bins: { bin: string; effect: number | null }[]
}

const binBounds = (bin: string) => bin.split('-').map(Number)

export function RawAgeTrajectories({ cells, gene }: { cells: Cell[]; gene: string }) {
  const [series, setSeries] = useState<Series[]>([])
  const [loading, setLoading] = useState(true)
  const [failed, setFailed] = useState(false)

  useEffect(() => {
    let active = true
    setLoading(true)
    setFailed(false)
    void Promise.all(
      cells.map(async (cell) => {
        if (!cell.trajectoryAsset) return null
        try {
          const preview = await loadAgePreview(cell.trajectoryAsset, gene)
          const bins = preview.genes[gene]
          if (!bins?.some((item) => item.effect !== null)) return null
          return {
            cellType: cell.label,
            tissue: cell.tissue === 'brain' ? 'brain' : 'blood',
            referenceBin: preview.referenceBin || 'unknown reference bin',
            bins,
          } satisfies Series
        } catch {
          return null
        }
      }),
    )
      .then((results) => {
        if (active) setSeries(results.filter((item): item is Series => item !== null))
      })
      .catch(() => {
        if (active) setFailed(true)
      })
      .finally(() => {
        if (active) setLoading(false)
      })
    return () => {
      active = false
    }
  }, [cells, gene])

  if (loading) return <p className="cross-type-raw-status" role="status">Loading age-bin effects…</p>
  if (failed) return <p className="cross-type-raw-status" role="status">Age-bin effects could not be loaded.</p>

  const bins = [...new Set(series.flatMap((item) => item.bins.map((bin) => bin.bin)))].sort(
    (left, right) => binBounds(left)[0] - binBounds(right)[0],
  )
  const values = series.flatMap((item) => item.bins.flatMap((bin) => bin.effect === null ? [] : [bin.effect]))
  if (!series.length || !bins.length || !values.length)
    return <p className="cross-type-raw-status">No age-bin effect profiles are available for this gene.</p>

  const maximum = Math.max(0.1, ...values.map(Math.abs))
  const left = 44
  const right = 550
  const top = 14
  const bottom = 148
  const minAge = Math.min(...bins.map((bin) => binBounds(bin)[0]))
  const maxAge = Math.max(...bins.map((bin) => binBounds(bin)[1]))
  const x = (bin: string) => {
    const [start, end] = binBounds(bin)
    return left + ((((start + end) / 2) - minAge) / Math.max(1, maxAge - minAge)) * (right - left)
  }
  const y = (value: number) => top + ((maximum - value) / (2 * maximum)) * (bottom - top)
  const pathFor = (item: Series) => {
    let path = ''
    let previousEnd: number | null = null
    for (const point of item.bins) {
      const [start, end] = binBounds(point.bin)
      if (point.effect === null || !Number.isFinite(point.effect)) {
        previousEnd = null
        continue
      }
      path += previousEnd === start ? ` L ${x(point.bin)} ${y(point.effect)}` : ` M ${x(point.bin)} ${y(point.effect)}`
      previousEnd = end
    }
    return path
  }

  return (
    <figure className="cross-type-raw-trajectories">
      <figcaption>
        <strong>Age-bin effects by cell type</strong>
        <span>Model-estimated log₂ fold change vs reference bin · shared scale</span>
      </figcaption>
      <div className="cross-type-raw-chart">
        <svg viewBox="0 0 570 190" role="img" aria-label={`Raw age-bin effects for ${gene} across ${series.length} cell types`}>
          {[-maximum, 0, maximum].map((tick) => (
            <g key={tick}>
              <line x1={left} x2={right} y1={y(tick)} y2={y(tick)} className={tick === 0 ? 'cross-type-zero-line' : 'cross-type-grid-line'} />
              <text x={left - 7} y={y(tick) + 3} textAnchor="end">{formatNumber(tick)}</text>
            </g>
          ))}
          {series.map((item) => (
            <g key={`${item.tissue}-${item.cellType}`}>
              <path
                d={pathFor(item)}
                className={item.tissue === 'brain' ? 'cross-type-brain-trajectory' : 'cross-type-blood-trajectory'}
              >
                <title>{item.cellType}; reference {item.referenceBin}</title>
              </path>
              {item.bins.map((point) => point.effect === null ? null : (
                <circle key={point.bin} cx={x(point.bin)} cy={y(point.effect)} r="2.3" className={item.tissue === 'brain' ? 'cross-type-brain-point' : 'cross-type-blood-point'}>
                  <title>{item.cellType} · {point.bin}: {formatNumber(point.effect)} log₂ fold change vs {item.referenceBin}</title>
                </circle>
              ))}
            </g>
          ))}
          {bins.map((bin) => (
            <text key={bin} x={x(bin)} y="174" textAnchor="middle">{bin}</text>
          ))}
        </svg>
      </div>
      <div className="cross-type-raw-legend">
        <span><i className="blood" /> Blood cell types</span>
        <span><i className="brain" /> Brain cell types</span>
        <span>{series.length} of {cells.filter((cell) => cell.trajectoryAsset).length} types with estimates</span>
      </div>
      {new Set(series.map((item) => item.referenceBin)).size > 1 && (
        <p className="cross-type-raw-status">Cell types use different reference bins; inspect the plotted values with that difference in mind.</p>
      )}
    </figure>
  )
}
