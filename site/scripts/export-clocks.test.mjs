import { mkdtemp, mkdir, readFile, writeFile } from 'node:fs/promises'
import { tmpdir } from 'node:os'
import { join } from 'node:path'
import { expect, it } from 'vitest'
import { exportClocks } from './export-clocks.mjs'
import { sourceInventory } from './release-sources.mjs'
import { writeDeManifest } from '../tests/de-manifest-fixture.mjs'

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

it('tracks both per-type and aggregate clock inputs in the release snapshot', async () => {
  const root = await mkdtemp(join(tmpdir(), 'clock-snapshot-'))
  for (const dir of ['brain-astro/ageing_clock/elastic_net', 'brain_age_clock_cross_type/elastic_net'])
    await mkdir(join(root, dir), { recursive: true })
  await mkdir(join(root, 'brain-astro/differential_expression'), { recursive: true })
  await writeDeManifest(root, [{ id: 'brain-astro', label: 'Astro', tissue: 'brain',
    directory: 'brain-astro/differential_expression' }])
  await writeFile(join(root, 'brain-astro/differential_expression/run_metadata.json'), JSON.stringify({
    cell_type: 'Astro', tissue: 'brain', models: [],
  }))
  await writeFile(join(root, 'brain-astro/ageing_clock/age_clock.json'), JSON.stringify({ methods: [{ method: 'elastic_net' }] }))
  await writeFile(join(root, 'brain-astro/ageing_clock/elastic_net/external_predictions.csv'), 'first')
  await writeFile(join(root, 'brain_age_clock_cross_type/summary.json'), JSON.stringify({ methods: [{
    training: { predictions_file: 'elastic_net/train.csv' }, held_out: { predictions_file: 'elastic_net/held.csv' },
  }] }))
  await writeFile(join(root, 'brain_age_clock_cross_type/elastic_net/train.csv'), 'first')
  const before = await sourceInventory(root)
  expect(before.map((item) => item.path)).toContain('brain_age_clock_cross_type/elastic_net/train.csv')
  expect(before.map((item) => item.path)).toContain('brain-astro/ageing_clock/elastic_net/external_predictions.csv')
  await writeFile(join(root, 'brain-astro/ageing_clock/elastic_net/external_predictions.csv'), 'changed')
  expect(await sourceInventory(root)).not.toEqual(before)
})
