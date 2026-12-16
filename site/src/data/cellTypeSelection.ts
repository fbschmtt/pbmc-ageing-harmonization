export type TissueCellType = { id?: string; label?: string; cellType?: string; tissue?: string }

const labelOf = (item: TissueCellType) => item.label ?? item.cellType ?? ''
const tissueOf = (item: TissueCellType) =>
  canonicalTissue(item.tissue ?? (item.id?.startsWith('brain-') ? 'brain' : 'blood'))

export function canonicalTissue(tissue: string) {
  return tissue === 'blood' || tissue === 'pbmc' ? 'pbmc' : tissue
}

export function cellTypeSelectionKey(tissue: string, label: string) {
  return `${canonicalTissue(tissue)}::${label}`
}

export function cellTypeSelectionLabel(selection: string | null) {
  if (!selection) return ''
  const separator = selection.indexOf('::')
  return separator > 0 ? selection.slice(separator + 2) : selection
}

export function cellTypeSelectionTissue(selection: string | null) {
  if (!selection) return null
  const separator = selection.indexOf('::')
  return separator > 0 ? canonicalTissue(selection.slice(0, separator)) : null
}

export function findCellType<T extends TissueCellType>(items: T[], selection: string | null): T | undefined {
  if (!selection) return undefined
  const byId = items.find((item) => item.id === selection)
  if (byId) return byId
  const separator = selection.indexOf('::')
  if (separator > 0) {
    const tissue = canonicalTissue(selection.slice(0, separator))
    const label = selection.slice(separator + 2)
    return items.find((item) => tissueOf(item) === tissue && labelOf(item) === label)
  }
  const matchingLabels = items.filter((item) => labelOf(item) === selection)
  return matchingLabels.length === 1 ? matchingLabels[0] : undefined
}

export function fallbackCellType<T extends TissueCellType>(
  items: T[],
  preferredSelection: string | null,
  currentSelection: string | null,
) {
  if (!preferredSelection || findCellType(items, preferredSelection)) return undefined
  const label = cellTypeSelectionLabel(preferredSelection)
  if (
    !cellTypeSelectionTissue(preferredSelection) &&
    new Set(
      items.filter((item) => labelOf(item) === label).map(tissueOf),
    ).size > 1
  )
    return undefined
  return findCellType(items, currentSelection) ?? items[0]
}
