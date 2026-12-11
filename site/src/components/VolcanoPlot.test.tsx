import { renderToStaticMarkup } from 'react-dom/server'
import { describe, expect, it, vi } from 'vitest'
import { nearestPointIndex, nextPointToSelect, overlappingPointIndices, VolcanoPlot } from './VolcanoPlot'

const record = { gene: 'GENE1', effect: 0.4, padj: 0.01 }

describe('VolcanoPlot markers', () => {
  it('groups points whose marker hit areas overlap', () => {
    const points = [
      { x: 100, y: 120, radius: 9.5 },
      { x: 101, y: 124, radius: 5.5 },
      { x: 101, y: 150, radius: 5.5 },
    ]

    expect(overlappingPointIndices(0, points)).toEqual([0, 1])
    expect(overlappingPointIndices(2, points)).toEqual([2])
    expect(nextPointToSelect(0, 0, [0, 1])).toBe(1)
    expect(nextPointToSelect(1, 0, [0, 1])).toBe(1)
    expect(nextPointToSelect(0, -1, [0, 1])).toBe(0)
  })

  it('finds the nearest point within the click tolerance', () => {
    const points = [
      { x: 100, y: 120, radius: 6 },
      { x: 200, y: 220, radius: 6 },
    ]

    expect(nearestPointIndex(116, 120, points, 18)).toBe(0)
    expect(nearestPointIndex(119, 120, points, 18)).toBe(-1)
    expect(nearestPointIndex(100, 120, points, 18, 0.5, 0.5)).toBe(0)
  })

  it('renders configured square markers while keeping point titles accessible', () => {
    const markup = renderToStaticMarkup(
      <VolcanoPlot
        records={[record]}
        selected={null}
        effect={(row) => row.effect}
        adjustedP={(row) => row.padj}
        id={(row) => row.gene}
        title={(row) => row.gene}
        appearance={() => ({ fill: '#3978b8', shape: 'square' })}
        onSelect={vi.fn()}
        xLabel="Effect"
        ariaLabel="Test volcano plot"
      />,
    )

    expect(markup).toContain('<rect')
    expect(markup).toContain('data-shape="square"')
    expect(markup).toContain('<title>GENE1</title>')
  })
})
