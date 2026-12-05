import type { ReleaseManifest } from '../../data/release'

function Doi({ value }: { value: string | null }) {
  if (!value || !/^10\.\d{4,9}\/[^\s]+$/.test(value)) return <>Citation unavailable</>
  return (
    <a href={`https://doi.org/${encodeURI(value)}`} target="_blank" rel="noreferrer">
      {value}
    </a>
  )
}

export function DatasetContext({
  release,
  selectedTissue,
}: {
  release: ReleaseManifest
  selectedTissue: string
}) {
  const { context } = release
  const tissues = [...new Set((context?.studies ?? []).map((study) => study.tissue || 'other'))].sort()
  const studies = (context?.studies ?? []).filter(
    (study) => selectedTissue === 'all' || (study.tissue || 'other') === selectedTissue,
  )
  const tissueLabel = (tissue: string) =>
    tissue.replaceAll('_', ' ').replace(/\b\w/g, (letter) => letter.toUpperCase())
  const groupedStudies = tissues
    .filter((tissue) => selectedTissue === 'all' || tissue === selectedTissue)
    .map((tissue) => ({
      tissue,
      studies: studies.filter((study) => (study.tissue || 'other') === tissue),
    }))
    .filter((group) => group.studies.length > 0)
  return (
    <>
      {studies.length ? (
        <>
          <section className="study-index" aria-labelledby="study-index-heading">
            <h2 id="study-index-heading">Studies in this release</h2>
            <div className="dataset-tissue-index">
              {groupedStudies.map((group) => (
                <section key={group.tissue} aria-label={`${tissueLabel(group.tissue)} studies`}>
                  <h3>{tissueLabel(group.tissue)}</h3>
                  <ul>
                    {group.studies.map((study) => {
                      const index = context!.studies.findIndex((entry) => entry.id === study.id)
                      return (
                        <li key={study.id}>
                          <a
                            href={`#study-section-${index}`}
                            onClick={(event) => {
                              event.preventDefault()
                              document.getElementById(`study-section-${index}`)?.scrollIntoView({
                                behavior: 'auto',
                                block: 'start',
                              })
                            }}
                          >
                            {study.id}
                          </a>
                        </li>
                      )
                    })}
                  </ul>
                </section>
              ))}
            </div>
          </section>
          {groupedStudies.map((group) => (
            <section
              key={group.tissue}
              className="dataset-tissue-group"
              aria-label={`${tissueLabel(group.tissue)} studies`}
            >
              <h2>{tissueLabel(group.tissue)} studies</h2>
              <div className="dataset-studies">
                {group.studies.map((study) => {
                  const index = context!.studies.findIndex((entry) => entry.id === study.id)
                  return (
                    <section id={`study-section-${index}`} key={study.id} className="dataset-study">
                      <p className="eyebrow">{tissueLabel(group.tissue)} study</p>
                      <h3>{study.publicationTitle || study.id}</h3>
                      {study.publicationCitation && (
                        <p className="study-citation">{study.publicationCitation}</p>
                      )}
                      {study.publicationDoi && (
                        <p className="study-doi">
                          <Doi value={study.publicationDoi} />
                        </p>
                      )}
                      {!study.publicationTitle && !study.publicationDoi && (
                        <p>Publication details have not been provided for this study.</p>
                      )}
                      <p className="study-counts">
                        {study.donors != null || study.cells != null ? (
                          <>
                            In this release:{' '}
                            {study.donors != null && `${study.donors.toLocaleString()} donors`}
                            {study.donors != null && study.cells != null && ' · '}
                            {study.cells != null && `${study.cells.toLocaleString()} cells`}
                          </>
                        ) : (
                          'Donor and cell counts are not available for this study in this release.'
                        )}
                      </p>
                      <StudyFigures release={release} study={study.id} />
                      {release.assets
                        .filter((asset) => asset.kind === 'report' && asset.study === study.id)
                        .sort((a, b) =>
                          (a.shard || '').localeCompare(b.shard || '', undefined, { numeric: true }),
                        )
                        .map((asset) => (
                          <p key={asset.path}>
                            <a
                              href={`${import.meta.env.BASE_URL}data/${asset.path}`}
                              target="_blank"
                              rel="noreferrer"
                            >
                              {asset.shard
                                ? `Shard ${asset.shard} · harmonization report`
                                : 'Open harmonization report'}
                            </a>
                          </p>
                        ))}
                    </section>
                  )
                })}
              </div>
            </section>
          ))}
        </>
      ) : (
        <p>No study identifiers were recorded for this release.</p>
      )}
    </>
  )
}

function StudyFigures({ release, study }: { release: ReleaseManifest; study: string }) {
  const figures = release.assets.filter(
    (asset) => asset.study === study && (asset.kind === 'study_umap' || asset.kind === 'study_heatmap'),
  )
  if (!figures.length) return null
  const shards = [...new Set(figures.map((figure) => figure.shard || 'all'))].sort((a, b) =>
    a.localeCompare(b, undefined, { numeric: true }),
  )
  return (
    <div className="study-figure-list">
      {shards.map((shard) => (
        <section className="study-shard-figures" key={shard}>
          {shard !== 'all' && <h4>Shard {shard}</h4>}
          <div className="study-shard-pair">
            {(['study_umap', 'study_heatmap'] as const).map((kind) =>
              figures
                .filter((figure) => (figure.shard || 'all') === shard && figure.kind === kind)
                .map((figure) => (
                  <figure key={figure.path}>
                    <img
                      src={`${import.meta.env.BASE_URL}data/${figure.path}`}
                      loading="lazy"
                      alt={`${study}${shard !== 'all' ? ` shard ${shard}` : ''} ${figure.label || kind}`}
                    />
                    <figcaption>
                      {figure.label ||
                        (kind === 'study_umap'
                          ? 'Reference-label UMAP'
                          : 'Study labels versus reference predictions')}
                    </figcaption>
                  </figure>
                )),
            )}
          </div>
        </section>
      ))}
    </div>
  )
}

export function ModellingContext({ release }: { release: ReleaseManifest }) {
  const inclusion = release.analysis?.sampleInclusion
  return (
    <>
      {release.analysis?.method && (
        <p>
          DE method: {release.analysis.method}
          {release.analysis.methodVersion ? ` ${release.analysis.methodVersion}` : ''}.
        </p>
      )}
      {inclusion && (
        <p>
          {inclusion.minimum_age_years_inclusive != null &&
            `Samples younger than ${inclusion.minimum_age_years_inclusive} years are excluded. `}
          {inclusion.minimum_cells_filter_enabled === false
            ? 'No minimum cell count is applied to pseudobulk samples.'
            : inclusion.minimum_cells_per_pseudobulk_inclusive != null
              ? `Pseudobulk samples require at least ${inclusion.minimum_cells_per_pseudobulk_inclusive} cells.`
              : null}
        </p>
      )}
    </>
  )
}
