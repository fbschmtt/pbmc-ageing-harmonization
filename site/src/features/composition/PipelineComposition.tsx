import { assetFailureKind, type AssetFailureKind } from '../../data/release'
import { loadFractions, type FractionIndex } from '../../data/fractions'
import { useEffect, useState } from 'react'
import { fractionView } from './fractionView'
import { FractionAgePlot } from './FractionAgePlot'
import { FractionForest } from './FractionForest'
import { CellTypeSelector } from '../../components/CellTypeSelector'
import { ChoiceMenu } from '../../components/ChoiceMenu'
import {
  cellTypeSelectionKey,
  cellTypeSelectionLabel,
  cellTypeSelectionTissue,
  findCellType,
} from '../../data/cellTypeSelection'
import './composition.css'

export function PipelineComposition({
  preferredCellType,
  onSelectCellType,
  denominator,
  onSelectDenominator,
}: {
  preferredCellType: string | null
  onSelectCellType: (cellType: string) => void
  denominator: string
  onSelectDenominator: (denominator: string) => void
}) {
  const [data, setData] = useState<FractionIndex | null>(null)
  const [failure, setFailure] = useState<AssetFailureKind | null>(null)
  const [selection, setSelection] = useState('')
  useEffect(() => {
    let active = true
    loadFractions()
      .then((payload) => {
        if (!active) return
        setData(payload)
        setSelection(cellTypeSelectionKey(payload.records[0].tissue, payload.records[0].cellType))
      })
      .catch((error) => {
        if (active) setFailure(assetFailureKind(error))
      })
    return () => {
      active = false
    }
  }, [])
  if (!data)
    return (
      <section className="content-page">
        <p className="eyebrow">Cell composition</p>
        <h1>
          {failure === 'invalid'
            ? 'Fraction data is invalid.'
            : failure === 'mismatch'
              ? 'Fraction data belongs to a different release.'
              : failure
                ? 'Fraction summaries are not available.'
                : 'Loading fraction summaries…'}
        </h1>
        {failure && <p>Study-specific fraction summaries could not be loaded.</p>}
      </section>
    )
  const preferred = findCellType(data.records, preferredCellType)
  const current = preferred ?? findCellType(data.records, selection) ?? data.records[0]
  const selectedCellType = current.cellType
  const selectedTissue = current.tissue
  const hasPreferred = preferred !== undefined
  const preferredTissue = cellTypeSelectionTissue(preferredCellType)
  const preferredLabel = cellTypeSelectionLabel(preferredCellType)
  const selectedDisplay = `${selectedTissue === 'brain' ? 'Brain' : 'PBMC'} · ${selectedCellType}`
  const preferredDisplay = preferredTissue
    ? `${preferredTissue === 'brain' ? 'Brain' : 'PBMC'} · ${preferredLabel}`
    : preferredLabel
  const matchingTissues = new Set(
    data.records.filter((record) => record.cellType === preferredLabel).map((record) => record.tissue),
  )
  const ambiguousLegacySelection =
    preferredTissue === null && matchingTissues.size > 1
  const identities = [
    ...new Map(data.records.map((record) => [`${record.tissue}::${record.cellType}`, record])).values(),
  ]
  const groups = [...new Set(identities.map((item) => item.tissue))].map((currentTissue) => ({
    label: currentTissue === 'brain' ? 'Brain' : 'PBMC',
    options: identities
      .filter((item) => item.tissue === currentTissue)
      .map((item) => ({ value: cellTypeSelectionKey(item.tissue, item.cellType), label: item.cellType })),
  }))
  const { records, warning, coefficients, ageEstimates, skipped, studyColors } = fractionView(
    data,
    selectedCellType,
    denominator,
    selectedTissue,
  )
  return (
    <section className="content-page pipeline-composition">
      <header className="composition-heading">
        <p className="eyebrow">{selectedTissue === 'brain' ? 'Brain · prefrontal cortex' : 'Blood · PBMC'}</p>
        <h1>{selectedTissue === 'brain' ? 'Brain cell fractions' : 'PBMC cell fractions'}</h1>
      </header>
      {warning && (
        <div className="de-warning" role="status">
          {warning}
        </div>
      )}
      {preferredCellType && !hasPreferred && ambiguousLegacySelection && (
        <p role="status">
          The saved selection “{preferredLabel}” doesn’t specify a tissue. Showing {selectedDisplay}; choose a
          tissue and cell type from the menu.
        </p>
      )}
      {preferredCellType && !hasPreferred && !ambiguousLegacySelection && (
        <p role="status">
          Fraction summaries are unavailable for {preferredDisplay}. Showing {selectedDisplay}.{' '}
          <button
            type="button"
            onClick={() => onSelectCellType(cellTypeSelectionKey(selectedTissue, selectedCellType))}
          >
            Use {selectedDisplay} across views
          </button>
        </p>
      )}
      <CellTypeSelector
        label="Cell type"
        value={cellTypeSelectionKey(selectedTissue, selectedCellType)}
        groups={groups}
        onChange={(value) => {
          setSelection(value)
          onSelectCellType(value)
        }}
      />
      <FractionForest coefficients={coefficients} diagnostics={records} studyColors={studyColors} />
      <ChoiceMenu
        label="Age plot denominator"
        value={denominator}
        groups={[
          {
            options: [
              { value: 'l1_parent', label: 'Within parent compartment' },
              {
                value: 'retained_pbmc',
                label: selectedTissue === 'brain' ? 'Within retained brain cells' : 'Within retained PBMCs',
              },
            ],
          },
        ]}
        onChange={onSelectDenominator}
      />
      <FractionAgePlot estimates={ageEstimates} studyColors={studyColors} />
      {skipped.map((item, index) => (
        <p key={`${item.study}-${index}`}>
          {item.study || 'Age-bin model'}: {item.reason}
        </p>
      ))}
      <div className="de-table-wrap">
        <table>
          <thead>
            <tr>
              <th>Study</th>
              <th>Parent denominator</th>
              <th>Mean fraction</th>
              <th>Adult samples</th>
              <th>Model covariates</th>
            </tr>
          </thead>
          <tbody>
            {records.map((record) => (
              <tr key={`${record.cellType}-${record.study}`}>
                <td>{record.study}</td>
                <td>{record.parent}</td>
                <td>{(record.meanFraction * 100).toFixed(2)}%</td>
                <td>{record.samples}</td>
                <td>{record.covariates?.replaceAll(';', ', ') || '—'}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <p>
        Fractions describe relative representation within the captured parent compartment; they do not measure
        absolute cell abundance. Studies are shown separately, and may include different covariates and
        samples. Effects are shown in percentage points, with age measured per decade.
      </p>
    </section>
  )
}
