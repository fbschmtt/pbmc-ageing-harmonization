nextflow.enable.dsl = 2

include { parseCellTypeSelection; cellTypeSpecs; selectCellTypeMerges; selectCellTypes; pairCellTypeInputs } from '../../modules/cell_type_selection'

workflow {
    def tissues = [blood: [cell_type_column: 'blood_label'], brain: [cell_type_column: 'brain_label']]
    def merges = [['blood', 'blood.h5ad'], ['brain', 'brain.h5ad']]
    def selection = ['brain-astro']
    def specs = cellTypeSpecs(tissues, selection)
    assert selectCellTypeMerges(merges, specs, selection) == [merges[1]]
    assert selectCellTypeMerges(merges, cellTypeSpecs(tissues, []), []) == merges

    def inputs = [['cd14-monocyte', 'monocyte.h5ad'], ['naive-cd4-t-cell', 't-cell.h5ad']]
    assert parseCellTypeSelection(null) == []
    assert parseCellTypeSelection(' cd14-monocyte,cd14-monocyte, naive-cd4-t-cell ') == inputs.collect { entry -> entry[0] }
    assert selectCellTypes(inputs, []).entries == inputs
    def pairs = [
        ['split', 'cd14-monocyte', 'monocyte.h5ad'],
        ['analysis', 'cd14-monocyte', 'monocyte-analysis'],
        ['split', 'naive-cd4-t-cell', 't-cell.h5ad'],
    ]
    assert pairCellTypeInputs(pairs, ['cd14-monocyte']).entries == [
        ['cd14-monocyte', 'monocyte.h5ad', 'monocyte-analysis'],
    ]
    // Exercise the same collect/flatMap boundary used by the production workflow.
    channel.fromList(inputs).collect(flat: false)
        .flatMap { entries -> selectCellTypes(entries, ['cd14-monocyte']).entries }
        .collect(flat: false)
        .view { selected ->
            assert selected == [inputs[0]]
            'Cell-type selection and input pairing checks passed'
        }
    channel.fromList(inputs).toList()
        // A bare list is flattened by combine; wrapping keeps the complete
        // list of split entries intact beside the configuration value.
        .map { entries -> [entries: entries] }
        .combine(channel.value('validated-config'))
        .map { combined ->
            assert combined[0].entries == inputs
            assert combined[1] == 'validated-config'
            'Collected split-list/config channel shape check passed'
        }
        .view()
}
