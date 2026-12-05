import { expect, it } from 'vitest'
import type { FractionIndex } from '../../data/fractions'
import { fractionView } from './fractionView'

it('selects the requested denominator and its skipped statuses', () => {
  const common = {
    cellType: 'A',
    tissue: 'pbmc',
    referenceBin: '20-30',
    referenceMeanFraction: null,
    ageBin: '20-30',
    group: 'study',
    estimate: 0,
    low: 0,
    high: 0,
    samples: 5,
  }
  const data: FractionIndex = {
    schemaVersion: 1,
    records: [
      {
        cellType: 'A',
        tissue: 'pbmc',
        parent: 'P',
        study: 'study',
        samples: 5,
        meanFraction: 0.2,
        residualSd: null,
        binomialSamplingSd: null,
        covariates: '',
        warning: null,
      },
    ],
    coefficients: [],
    ageEstimates: [
      { ...common, denominator: 'l1_parent', referenceAdjustedFraction: 0.25 },
      { ...common, denominator: 'retained_pbmc', referenceAdjustedFraction: 0.4 },
    ],
    ageStatus: [
      { cellType: 'A', tissue: 'pbmc', denominator: 'l1_parent', status: 'skipped', reason: 'unsupported' },
    ],
  }
  expect(fractionView(data, 'A', 'l1_parent', 'pbmc').baseline?.mean).toBe(0.25)
  expect(fractionView(data, 'A', 'l1_parent', 'pbmc').skipped).toHaveLength(1)
  expect(fractionView(data, 'A', 'retained_pbmc', 'pbmc').baseline?.mean).toBe(0.4)
  expect(fractionView(data, 'A', 'retained_pbmc', 'pbmc').skipped).toHaveLength(0)
})

it('keeps same-named cell types separate by tissue', () => {
  const record = {
    cellType: 'A',
    tissue: 'brain',
    parent: 'P',
    study: 'brain-study',
    samples: 5,
    meanFraction: 0.3,
    residualSd: null,
    binomialSamplingSd: null,
    covariates: '',
    warning: null,
  }
  const data: FractionIndex = {
    schemaVersion: 1,
    records: [{ ...record, tissue: 'pbmc', study: 'blood-study', meanFraction: 0.1 }, record],
    coefficients: [],
    ageEstimates: [],
    ageStatus: [],
  }
  expect(fractionView(data, 'A', 'l1_parent', 'brain').records.map((item) => item.study)).toEqual([
    'brain-study',
  ])
})
