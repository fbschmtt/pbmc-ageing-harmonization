import { cellTypeColor } from '../theme/cellTypeColors'
import { tissueMarker } from '../data/cellTypeHierarchy'
import { ChoiceMenu } from './ChoiceMenu'

export type CellTypeOption = { value: string; label: string; color?: string }
export type CellTypeOptionGroup = { label?: string; options: CellTypeOption[] }

export function CellTypeSelector({
  label = 'Cell type',
  value,
  groups,
  onChange,
  className,
}: {
  label?: string
  value: string
  groups: CellTypeOptionGroup[]
  onChange: (value: string) => void
  className?: string
}) {
  return (
    <div className={className}>
      <ChoiceMenu
        label={label}
        value={value}
        groups={groups.map((group) => {
          const tissue = group.label?.startsWith('Brain')
            ? 'brain'
            : group.label?.startsWith('PBMC') || group.label?.startsWith('Blood')
              ? 'pbmc'
              : undefined
          return {
            ...group,
            options: group.options.map((option) => {
              const optionTissue = tissue ?? (
                option.value.startsWith('brain-') ? 'brain' :
                option.value.startsWith('blood-') ? 'pbmc' :
                undefined
              )
              return {
                ...option,
                color: option.color ?? cellTypeColor(option.label, optionTissue) ?? cellTypeColor(option.label),
                marker: tissueMarker(optionTissue ?? ''),
              }
            }),
          }
        })}
        onChange={onChange}
      />
    </div>
  )
}
