export type ReleaseManifest = {
  schemaVersion: number
  releaseId: string
  generatedAt: string
  analysis?: {
    timestamp?: string | null
    analysisMode?: string | null
    syntheticTestData?: boolean | null
    method?: string | null
    methodVersion?: string | null
    splitBy?: string | null
    configurationSha256?: string | null
    sampleInclusion?: {
      minimum_age_years_inclusive?: number
      minimum_cells_per_pseudobulk_inclusive?: number
      minimum_cells_filter_enabled?: boolean
    } | null
  } | null
  inventory?: {
    id: string
    label: string
    analysisMode?: string | null
    syntheticTestData?: boolean | null
    exported: boolean
  }[]
  provenance?: {
    status: 'consistent' | 'partial' | 'unavailable'
    checkedCellTypes: string[]
    uncheckedCellTypes?: string[]
    note: string
  }
  context?: {
    singleCellSummary?: { studies: number; donors: number; cells: number } | null
    brainSingleCellSummary?: { studies: number; donors: number; cells: number } | null
    studies: {
      id: string
      tissue?: string | null
      inModels?: boolean
      harmonizationAvailable?: boolean
      publicationDoi: string | null
      publicationTitle?: string | null
      publicationCitation?: string | null
      donors?: number | null
      cells?: number | null
      annotation: string | null
      technology: string | null
      inclusion: string | null
      siteComments?: string | null
      licence: string | null
    }[]
    studyReference: { sha256: string | null; note: string }
    ageSupport: {
      commonBins: string[] | null
      referenceBinStartAge: number | null
      minimumSamplesPerBin: number | null
      cellTypes: {
        cellType: string
        status: string
        reason: string | null
        ageBinCounts: Record<string, number> | null
      }[]
    } | null
  }
  pathwaySources?: { path: string; sha256: string }[]
  assets: {
    path: string
    kind: string
    bytes: number
    sha256: string
    gzipPath?: string
    gzipBytes?: number
    gzipSha256?: string
    label?: string
    study?: string
    shard?: string | null
    warning?: string | null
    unavailableCompanions?: string[]
  }[]
}
export type AssetFailureKind = 'unavailable' | 'invalid' | 'mismatch'
export class AssetError extends Error {
  constructor(
    public readonly kind: AssetFailureKind,
    message: string,
  ) {
    super(message)
    this.name = 'AssetError'
  }
}
export function assetFailureKind(error: unknown): AssetFailureKind {
  return error instanceof AssetError ? error.kind : 'unavailable'
}
async function readJson(response: Response): Promise<unknown> {
  try {
    return await response.json()
  } catch {
    throw new AssetError('invalid', 'Invalid JSON asset')
  }
}
const object = (value: unknown): value is Record<string, unknown> =>
  typeof value === 'object' && value !== null && !Array.isArray(value)
const nullableString = (value: unknown) => value === null || typeof value === 'string'
const nullableNumber = (value: unknown) =>
  value === null || (typeof value === 'number' && Number.isFinite(value))
function validContext(value: unknown): boolean {
  if (!object(value) || !Array.isArray(value.studies) || !object(value.studyReference)) return false
  const summary = value.singleCellSummary
  const brainSummary = value.brainSingleCellSummary
  const validSummary = (item: unknown) =>
    item === undefined ||
    item === null ||
    (object(item) &&
      ['studies', 'donors', 'cells'].every(
        (key) => typeof item[key] === 'number' && Number.isSafeInteger(item[key]) && item[key] >= 0,
      ))
  if (!validSummary(summary) || !validSummary(brainSummary)) return false
  if (!nullableString(value.studyReference.sha256) || typeof value.studyReference.note !== 'string')
    return false
  if (
    !value.studies.every(
      (study: unknown) =>
        object(study) &&
        typeof study.id === 'string' &&
        (study.tissue === undefined || nullableString(study.tissue)) &&
        (study.inModels === undefined || typeof study.inModels === 'boolean') &&
        (study.harmonizationAvailable === undefined || typeof study.harmonizationAvailable === 'boolean') &&
        (study.siteComments === undefined || nullableString(study.siteComments)) &&
        ['publicationDoi', 'annotation', 'technology', 'inclusion', 'licence'].every((key) =>
          nullableString(study[key]),
        ) &&
        ['publicationTitle', 'publicationCitation'].every(
          (key) => study[key] === undefined || nullableString(study[key]),
        ) &&
        ['donors', 'cells'].every(
          (key) =>
            study[key] === undefined ||
            study[key] === null ||
            (typeof study[key] === 'number' && Number.isSafeInteger(study[key]) && study[key] >= 0),
        ),
    )
  )
    return false
  const age = value.ageSupport
  if (age === null) return true
  if (
    !object(age) ||
    !(
      age.commonBins === null ||
      (Array.isArray(age.commonBins) && age.commonBins.every((bin: unknown) => typeof bin === 'string'))
    ) ||
    !nullableNumber(age.referenceBinStartAge) ||
    !nullableNumber(age.minimumSamplesPerBin) ||
    !Array.isArray(age.cellTypes)
  )
    return false
  return age.cellTypes.every(
    (cell: unknown) =>
      object(cell) &&
      typeof cell.cellType === 'string' &&
      typeof cell.status === 'string' &&
      nullableString(cell.reason) &&
      (cell.ageBinCounts === null ||
        (object(cell.ageBinCounts) &&
          Object.values(cell.ageBinCounts).every(
            (count) => typeof count === 'number' && Number.isFinite(count),
          ))),
  )
}
function validProvenance(value: unknown): boolean {
  return (
    object(value) &&
    ['consistent', 'partial', 'unavailable'].includes(String(value.status)) &&
    typeof value.note === 'string' &&
    Array.isArray(value.checkedCellTypes) &&
    value.checkedCellTypes.every((id: unknown) => typeof id === 'string') &&
    (value.uncheckedCellTypes === undefined ||
      (Array.isArray(value.uncheckedCellTypes) &&
        value.uncheckedCellTypes.every((id: unknown) => typeof id === 'string')))
  )
}
let pending: Promise<ReleaseManifest> | undefined

async function fetchManifest(): Promise<unknown> {
  if (typeof DecompressionStream !== 'undefined') {
    try {
      const response = await fetch(`${import.meta.env.BASE_URL}data/release.json.gz.bin`, {
        cache: 'no-cache',
      })
      if (response.ok && response.body)
        return JSON.parse(
          await new Response(response.body.pipeThrough(new DecompressionStream('gzip'))).text(),
        )
    } catch {
      /* Older exports do not have a compressed manifest. */
    }
  }
  const response = await fetch(`${import.meta.env.BASE_URL}data/release.json`, { cache: 'no-cache' })
  if (!response.ok) throw new AssetError('unavailable', 'Release manifest unavailable')
  return readJson(response)
}

export async function loadReleaseManifest(): Promise<ReleaseManifest> {
  if (!pending)
    pending = fetchManifest()
      .then(async (value) => {
        if (typeof value !== 'object' || value === null)
          throw new AssetError('invalid', 'Invalid release manifest')
        const data = value as ReleaseManifest
        if (
          data.schemaVersion !== 1 ||
          typeof data.releaseId !== 'string' ||
          typeof data.generatedAt !== 'string' ||
          (data.context !== undefined && !validContext(data.context)) ||
          (data.pathwaySources !== undefined &&
            (!Array.isArray(data.pathwaySources) ||
              !data.pathwaySources.every(
                (item) => item && typeof item.path === 'string' && typeof item.sha256 === 'string',
              ))) ||
          (data.provenance !== undefined && !validProvenance(data.provenance)) ||
          (data.inventory !== undefined &&
            (!Array.isArray(data.inventory) ||
              !data.inventory.every(
                (cell) =>
                  cell &&
                  typeof cell.id === 'string' &&
                  typeof cell.label === 'string' &&
                  typeof cell.exported === 'boolean' &&
                  (cell.analysisMode == null || typeof cell.analysisMode === 'string') &&
                  (cell.syntheticTestData == null || typeof cell.syntheticTestData === 'boolean'),
              ))) ||
          !Array.isArray(data.assets) ||
          !data.assets.every(
            (asset) =>
              asset &&
              typeof asset.path === 'string' &&
              typeof asset.kind === 'string' &&
              typeof asset.bytes === 'number' &&
              typeof asset.sha256 === 'string' &&
              (asset.gzipPath === undefined ||
                (asset.gzipPath === `${asset.path}.gz.bin` &&
                  typeof asset.gzipBytes === 'number' &&
                  typeof asset.gzipSha256 === 'string')) &&
              (asset.label === undefined || typeof asset.label === 'string') &&
              (asset.study === undefined || typeof asset.study === 'string') &&
              (asset.shard === undefined || asset.shard === null || typeof asset.shard === 'string') &&
              (asset.warning === undefined || asset.warning === null || typeof asset.warning === 'string') &&
              (asset.unavailableCompanions === undefined ||
                (Array.isArray(asset.unavailableCompanions) &&
                  asset.unavailableCompanions.every((item) => typeof item === 'string'))),
          )
        )
          throw new AssetError('invalid', 'Invalid release manifest')
        return data
      })
      .catch((error) => {
        pending = undefined
        throw error
      })
  return pending
}

const assetCache = new Map<string, Promise<unknown>>()
const prefetchCache = new Map<string, Promise<ArrayBuffer>>()
const maxCachedAssets = 48

export function fetchReleaseAsset(path: string): Promise<unknown> {
  const cached = assetCache.get(path)
  if (cached) {
    assetCache.delete(path)
    assetCache.set(path, cached)
    return cached
  }
  const request = fetchUncachedReleaseAsset(path, prefetchCache.get(path)).catch((error) => {
    if (assetCache.get(path) === request) assetCache.delete(path)
    throw error
  })
  assetCache.set(path, request)
  while (assetCache.size > maxCachedAssets) assetCache.delete(assetCache.keys().next().value!)
  return request
}

export function prefetchReleaseAsset(path: string): Promise<void> {
  if (assetCache.has(path)) return Promise.resolve()
  const cached = prefetchCache.get(path)
  if (cached) return cached.then(() => {})
  const request = (async () => {
    const release = await loadReleaseManifest()
    const asset = release.assets.find((item) => item.path === path)
    if (!asset) throw new AssetError('unavailable', `Asset not included in release: ${path}`)
    const compressed = asset.gzipPath && typeof DecompressionStream !== 'undefined'
    const assetUrl = `${import.meta.env.BASE_URL}data/${compressed ? asset.gzipPath : path}?release=${encodeURIComponent(release.releaseId)}`
    const response = await fetch(assetUrl, { cache: 'force-cache' })
    if (!response.ok) throw new AssetError('unavailable', `Release asset unavailable: ${path}`)
    return response.arrayBuffer()
  })().catch((error) => {
    if (prefetchCache.get(path) === request) prefetchCache.delete(path)
    throw error
  })
  prefetchCache.set(path, request)
  window.setTimeout(() => {
    if (prefetchCache.get(path) === request) prefetchCache.delete(path)
  }, 30_000)
  return request.then(() => {})
}

async function fetchUncachedReleaseAsset(path: string, prefetched?: Promise<ArrayBuffer>): Promise<unknown> {
  const release = await loadReleaseManifest()
  const asset = release.assets.find((item) => item.path === path)
  if (!asset) throw new AssetError('unavailable', `Asset not included in release: ${path}`)
  const compressed = asset.gzipPath && typeof DecompressionStream !== 'undefined'
  const assetUrl = `${import.meta.env.BASE_URL}data/${compressed ? asset.gzipPath : path}?release=${encodeURIComponent(release.releaseId)}`
  let bytes: ArrayBuffer | undefined
  let response: Response | undefined
  if (prefetched) {
    try {
      bytes = await prefetched
      if (prefetchCache.get(path) === prefetched) prefetchCache.delete(path)
    } catch {
      response = await fetch(assetUrl, { cache: 'force-cache' })
    }
  } else {
    response = await fetch(assetUrl, { cache: 'force-cache' })
  }
  if (response && !response.ok) throw new AssetError('unavailable', `Release asset unavailable: ${path}`)
  let value: unknown
  if (bytes) {
    try {
      const body = new Response(bytes).body
      const contents =
        compressed && body
          ? await new Response(body.pipeThrough(new DecompressionStream('gzip'))).text()
          : new TextDecoder().decode(bytes)
      value = JSON.parse(contents)
    } catch {
      throw new AssetError('invalid', `Invalid ${compressed ? 'compressed ' : ''}asset: ${path}`)
    }
  } else if (response && compressed && response.body) {
    try {
      value = JSON.parse(
        await new Response(response.body.pipeThrough(new DecompressionStream('gzip'))).text(),
      )
    } catch {
      throw new AssetError('invalid', `Invalid compressed asset: ${path}`)
    }
  } else if (response) {
    value = await readJson(response)
  } else {
    throw new AssetError('unavailable', `Release asset unavailable: ${path}`)
  }
  if (
    typeof value !== 'object' ||
    value === null ||
    !('releaseId' in value) ||
    value.releaseId !== release.releaseId
  )
    throw new AssetError('mismatch', `Release asset does not match manifest: ${path}`)
  return value
}
