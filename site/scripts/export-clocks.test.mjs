import { mkdtemp, mkdir, readFile, writeFile } from 'node:fs/promises'
import { tmpdir } from 'node:os'
import { join } from 'node:path'
import { expect, it } from 'vitest'
import { exportClocks } from './export-clocks.mjs'

it('exports tissue-specific clock models and independent cross-type means', async () => {
  const root = await mkdtemp(join(tmpdir(), 'clock-tissues-'))
  const input = join(root, 'input'), stage = join(root, 'stage')
  await mkdir(stage)
  for (const [tissue, study] of [['blood', 'blood-study'], ['brain', 'rohani26']]) {
    for (const label of ['Astro', 'Other']) {
      const dir = join(input, `${tissue}-${label.toLowerCase()}`, 'ageing_clock')
      await mkdir(join(dir, 'elastic_net'), { recursive: true })
      await writeFile(join(dir, 'age_clock.json'), JSON.stringify({
        kind: 'cell_type_transcriptomic_age_clock', cell_type: label, input: tissue,
        methods: [{ method: 'elastic_net', method_name: 'Elastic net' }],
      }))
      const csv = `sample_id,study,age,predicted_age\n001,${study},40,42\n`
      await writeFile(join(dir, 'elastic_net/cv_oof_predictions.csv'), csv)
      await writeFile(join(dir, 'elastic_net/external_predictions.csv'), csv)
    }
  }
  const de = { cellTypes: ['blood', 'brain'].flatMap((tissue) => ['Astro', 'Other'].map((label) => ({
    id: `${tissue}-${label.toLowerCase()}`, label, tissue,
  }))) }
  const aggregate = join(input, 'brain_age_clock_cross_type')
  await mkdir(join(aggregate, 'elastic_net'), { recursive: true })
  await writeFile(join(aggregate, 'summary.json'), JSON.stringify({ methods: [{
    id: 'elastic_net', name: 'Elastic net',
    training: { predictions_file: 'elastic_net/training.csv', cell_types: ['Astro', 'Other'] },
    held_out: { predictions_file: 'elastic_net/held.csv' },
  }] }))
  const aggregated = 'study,age,predicted_age,n_cell_types\nrohani26,40,44,2\n'
  await writeFile(join(aggregate, 'elastic_net/training.csv'), aggregated)
  await writeFile(join(aggregate, 'elastic_net/held.csv'), aggregated)
  await exportClocks(input, stage, de)
  const result = JSON.parse(await readFile(join(stage, 'clock-data.json')))
  expect(result.cellTypes.filter((cell) => cell.scope === 'cross_cell_type').map((cell) => cell.tissue).sort())
    .toEqual(['blood', 'brain'])
  expect(result.cellTypes.find((cell) => cell.id === 'brain-astro').tissue).toBe('brain')
  for (const cell of result.cellTypes.filter((cell) => cell.scope === 'cross_cell_type')) {
    const model = JSON.parse(await readFile(join(stage, cell.methods[0].asset)))
    expect(model.heldOut.predictions[0].study).toBe(cell.tissue === 'brain' ? 'rohani26' : 'blood-study')
    expect(model.heldOut.predictions[0].predictedAge).toBe(cell.tissue === 'brain' ? 44 : 42)
  }
})
