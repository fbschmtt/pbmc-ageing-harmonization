import type { Page } from '../../app/navigation'
import { AtlasWorkflow } from './AtlasWorkflow'

export function OverviewPage({
  onNavigate,
  summary,
  brainSummary,
  studies = [],
}: {
  onNavigate: (page: Page) => void
  summary?: { studies: number; donors: number; cells: number } | null
  brainSummary?: { studies: number; donors: number; cells: number } | null
  studies?: { id: string; tissue?: string | null; annotation?: string | null; technology?: string | null }[]
}) {
  const brainStudies = studies.filter((study) => study.tissue === 'brain')
  return (
    <>
      <section className="hero">
        <p className="eyebrow">Human blood and brain</p>
        <h1>Ageing across human tissues</h1>
        <p className="hero-copy">
          The Tissue Ageing Explorer brings together single-cell studies of peripheral blood and prefrontal cortex to examine
          age-related gene-expression patterns across tissues and PBMC composition across cohorts.
        </p>
        {summary && (
          <dl className="atlas-summary" aria-label="PBMC single-cell analysis coverage">
            <div>
              <dt>PBMC studies</dt>
              <dd>{summary.studies.toLocaleString()}</dd>
            </div>
            <div>
              <dt>PBMC donors</dt>
              <dd>{summary.donors.toLocaleString()}</dd>
            </div>
            <div>
              <dt>PBMC cells</dt>
              <dd>{summary.cells.toLocaleString()}</dd>
            </div>
          </dl>
        )}
        {brainStudies.length > 0 && (
          <section className="overview-tissue-summary" aria-label="Brain study coverage">
            <h2>Prefrontal cortex datasets</h2>
            {brainSummary && (
              <dl className="atlas-summary" aria-label="Prefrontal cortex single-cell analysis coverage">
                <div>
                  <dt>Brain studies</dt>
                  <dd>{brainSummary.studies.toLocaleString()}</dd>
                </div>
                <div>
                  <dt>Brain donors</dt>
                  <dd>{brainSummary.donors.toLocaleString()}</dd>
                </div>
                <div>
                  <dt>Brain cells</dt>
                  <dd>{brainSummary.cells.toLocaleString()}</dd>
                </div>
              </dl>
            )}
            <ul>
              {brainStudies.map((study) => (
                <li key={study.id}>
                  <strong>{study.id}</strong>
                  {study.annotation ? ` · ${study.annotation}` : ''}
                  {study.technology ? ` · ${study.technology}` : ''}
                </li>
              ))}
            </ul>
            <p>
              Brain studies are analyzed with cortex cell-type annotations and are shown separately from
              peripheral blood where the underlying cell populations differ.
            </p>
          </section>
        )}
        <p className="hero-copy">
          Cells receive tissue-appropriate cell-type annotations, then are aggregated by sample and cell type
          for analysis. Differences between studies and uneven sample coverage should be considered when
          interpreting the results.
        </p>
        <div className="actions">
          <button className="primary" onClick={() => onNavigate('differential')}>
            View differential expression <span>→</span>
          </button>
          <button className="secondary" onClick={() => onNavigate('modelling')}>
            About the analysis
          </button>
        </div>
      </section>
      <AtlasWorkflow />
      <section className="entry-grid">
        <article>
          <a href="#differential">
            <h2>Differential expression</h2>
            <p>Examine associations between gene expression and age or other covariates within cell types.</p>
            <span>View expression results →</span>
          </a>
        </article>
        <article>
          <a href="#composition">
            <h2>Cell composition</h2>
            <p>Compare how PBMC cell-type fractions vary across studies and age groups.</p>
            <span>View composition →</span>
          </a>
        </article>
        <article>
          <a href="#trajectories">
            <h2>Age-bin trajectories</h2>
            <p>Compare patterns across age groups for genes selected for trajectory clustering.</p>
            <span>View trajectory map →</span>
          </a>
        </article>
        <article>
          <a href="#crossType">
            <h2>Across cell types</h2>
            <p>Compare age-associated expression results across blood and brain cell types.</p>
            <span>View cross-tissue results →</span>
          </a>
        </article>
      </section>
    </>
  )
}
