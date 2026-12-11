import { formatAxisValue, positiveAxis, symmetricAxis } from '../theme/axisScale'
import './volcanoPlot.css'

type Appearance = { fill: string; stroke?: string; strokeWidth?: number; radius?: number; opacity?: number; shape?: 'circle' | 'square' }
type MarkerPosition = { x: number; y: number; radius: number }
type Props<T> = {
  records: T[]
  selected: T | null
  effect: (record: T) => number
  adjustedP: (record: T) => number
  id: (record: T) => string
  title: (record: T) => string
  appearance: (record: T, selected: boolean) => Appearance
  highlighted?: (record: T) => boolean
  onSelect: (record: T) => void
  xLabel: string
  ariaLabel: string
  threshold?: number
  aspectRatio?: 'wide' | 'square'
  className?: string
}

const negLog10 = (value: number) => -Math.log10(Math.max(value, Number.MIN_VALUE))

export function overlappingPointIndices(index: number, points: MarkerPosition[]): number[] {
  const point = points[index]
  if (!point) return []
  return points.flatMap((other, otherIndex) =>
    Math.abs(point.x - other.x) < point.radius + other.radius &&
    Math.abs(point.y - other.y) < point.radius + other.radius
      ? [otherIndex]
      : [],
  )
}

export function nextPointToSelect(clickedIndex: number, selectedIndex: number, overlaps: number[]): number {
  if (overlaps.length <= 1 || !overlaps.includes(selectedIndex) || clickedIndex !== selectedIndex)
    return clickedIndex
  const currentPosition = overlaps.indexOf(selectedIndex)
  return overlaps[(currentPosition + 1) % overlaps.length]
}

export function nearestPointIndex(
  x: number,
  y: number,
  points: MarkerPosition[],
  maxDistance: number,
  scaleX = 1,
  scaleY = scaleX,
): number {
  let nearest = -1
  let nearestDistance = maxDistance
  points.forEach((point, index) => {
    const distance = Math.hypot((point.x - x) * scaleX, (point.y - y) * scaleY)
    if (distance <= nearestDistance) {
      nearest = index
      nearestDistance = distance
    }
  })
  return nearest
}

const width = 800,
  left = 72,
  right = 772,
  top = 26

export function VolcanoPlot<T>({
  records,
  selected,
  effect,
  adjustedP,
  id,
  title,
  appearance,
  highlighted,
  onSelect,
  xLabel,
  ariaLabel,
  threshold,
  aspectRatio = 'wide',
  className = '',
}: Props<T>) {
  if (!records.length)
    return <div className="empty-scatter">No plottable results are available for this selection.</div>
  const xAxis = symmetricAxis(records.map(effect))
  const yAxis = positiveAxis([
    ...records.map((record) => negLog10(adjustedP(record))),
    ...(threshold ? [negLog10(threshold)] : []),
  ])
  const height = aspectRatio === 'square' ? 800 : 600
  const bottom = aspectRatio === 'square' ? 730 : 542
  const x = (value: number) => left + ((value + xAxis.extent) / (2 * xAxis.extent)) * (right - left)
  const y = (value: number) => bottom - (value / yAxis.maximum) * (bottom - top)
  const selectedIndex = selected === null ? -1 : records.indexOf(selected)
  const appearances = records.map((record, index) => appearance(record, index === selectedIndex))
  const markerPositions = records.map((record, index) => ({
    x: x(effect(record)),
    y: y(negLog10(adjustedP(record))),
    radius: appearances[index].radius ?? 5,
  }))
  const selectedOverlaps = selectedIndex >= 0 ? overlappingPointIndices(selectedIndex, markerPositions) : []
  const selectPoint = (index: number) => {
    const overlaps = overlappingPointIndices(index, markerPositions)
    onSelect(records[nextPointToSelect(index, selectedIndex, overlaps)])
  }
  const ordered = records.map((record, index) => ({ record, index })).sort(
    (a, b) =>
      Number(a.index === selectedIndex) - Number(b.index === selectedIndex) ||
      Number(Boolean(highlighted?.(a.record))) - Number(Boolean(highlighted?.(b.record))),
  )
  return (
    <figure className={`volcano-plot ${aspectRatio === 'square' ? 'volcano-plot-square' : ''} ${className}`}>
      <svg
        viewBox={`0 0 ${width} ${height}`}
        role="img"
        aria-label={ariaLabel}
        onClick={(event) => {
          if (event.target instanceof Element && event.target.closest('.volcano-point')) return
          const svg = event.currentTarget
          const transform = svg.getScreenCTM()?.inverse()
          if (!transform) return
          const cursor = svg.createSVGPoint()
          cursor.x = event.clientX
          cursor.y = event.clientY
          const position = cursor.matrixTransform(transform)
          const bounds = svg.getBoundingClientRect()
          const nearest = nearestPointIndex(
            position.x,
            position.y,
            markerPositions,
            18,
            bounds.width / width,
            bounds.height / height,
          )
          if (nearest >= 0) selectPoint(nearest)
        }}
      >
        {yAxis.ticks.map((tick) => (
          <g key={tick}>
            <line x1={left} y1={y(tick)} x2={right} y2={y(tick)} className="volcano-grid" />
            <text x={left - 12} y={y(tick) + 4} textAnchor="end">
              {formatAxisValue(tick, yAxis.maximum)}
            </text>
          </g>
        ))}
        <line x1={x(0)} y1={top} x2={x(0)} y2={bottom} className="volcano-zero" />
        {threshold && (
          <line
            x1={left}
            y1={y(negLog10(threshold))}
            x2={right}
            y2={y(negLog10(threshold))}
            className="volcano-threshold"
          />
        )}
        {xAxis.ticks.map((tick) => (
          <text key={tick} x={x(tick)} y={bottom + 22} textAnchor="middle">
            {formatAxisValue(tick, xAxis.extent)}
          </text>
        ))}
        <text x={(left + right) / 2} y={height - 10} textAnchor="middle">
          {xLabel}
        </text>
        <text
          x="18"
          y={(top + bottom) / 2}
          textAnchor="middle"
          transform={`rotate(-90 18 ${(top + bottom) / 2})`}
        >
          −log₁₀ adjusted p-value
        </text>
        {ordered.map(({ record, index }) => {
          const isSelected = index === selectedIndex
          const isHighlighted = Boolean(highlighted?.(record))
          const style = appearances[index]
          const cx = x(effect(record)), cy = y(negLog10(adjustedP(record))), radius = style.radius ?? 5
          const pointTitle = isSelected && selectedOverlaps.length > 1
            ? `${title(record)}\n${selectedOverlaps.length} points overlap here; click again to cycle through them.`
            : title(record)
          return (
            <g key={`${id(record)}-${index}`}>
              {isHighlighted && (
                <circle
                  cx={cx}
                  cy={cy}
                  r={radius + 2.5}
                  fill="none"
                  stroke="var(--atlas-surface)"
                  strokeWidth="2"
                  pointerEvents="none"
                  aria-hidden="true"
                />
              )}
              {style.shape === 'square' ? (
                <rect
                  className="volcano-point"
                  x={cx - radius}
                  y={cy - radius}
                  width={radius * 2}
                  height={radius * 2}
                  fill={style.fill}
                  stroke={style.stroke ?? 'none'}
                  strokeWidth={style.strokeWidth ?? 0}
                  opacity={style.opacity ?? 1}
                  data-shape="square"
                  data-highlighted={isHighlighted ? 'true' : undefined}
                  data-selected={isSelected ? 'true' : undefined}
                  onClick={() => selectPoint(index)}
                >
                  <title>{pointTitle}</title>
                </rect>
              ) : (
                <circle
                  className="volcano-point"
                  cx={cx}
                  cy={cy}
                  r={radius}
                  fill={style.fill}
                  stroke={style.stroke ?? 'none'}
                  strokeWidth={style.strokeWidth ?? 0}
                  opacity={style.opacity ?? 1}
                  data-shape="circle"
                  data-highlighted={isHighlighted ? 'true' : undefined}
                  data-selected={isSelected ? 'true' : undefined}
                  onClick={() => selectPoint(index)}
                >
                  <title>{pointTitle}</title>
                </circle>
              )}
            </g>
          )
        })}
      </svg>
    </figure>
  )
}
