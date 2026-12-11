import { renderToStaticMarkup } from 'react-dom/server'
import { describe, expect, it, vi } from 'vitest'
import { CellTypeSelector } from './CellTypeSelector'
import { cellTypeColor } from '../theme/cellTypeColors'

describe('CellTypeSelector color swatches', () => {
  it('uses the hierarchy color and tissue-specific square swatches for brain types', () => {
    const color = cellTypeColor('EN_L2_3_IT', 'brain')
    const markup = renderToStaticMarkup(
      <CellTypeSelector
        value="brain-en-l2-3-it"
        groups={[{
          label: 'Brain — neurons — excitatory',
          options: [{ value: 'brain-en-l2-3-it', label: 'EN_L2_3_IT' }],
        }]}
        onChange={vi.fn()}
      />,
    )

    expect(markup).toContain('choice-color-square')
    expect(markup).toContain(`background-color:${color}`)
    expect(markup).toContain('Brain — neurons — excitatory')
  })

  it('keeps PBMC selector swatches circular', () => {
    const markup = renderToStaticMarkup(
      <CellTypeSelector
        value="blood-naive-cd4-t-cell"
        groups={[{
          label: 'PBMC — T cells',
          options: [{ value: 'blood-naive-cd4-t-cell', label: 'Naive CD4 T cell' }],
        }]}
        onChange={vi.fn()}
      />,
    )

    expect(markup).toContain('PBMC — T cells')
    expect(markup).toContain('class="choice-color"')
    expect(markup).not.toContain('choice-color-square')
  })
})
