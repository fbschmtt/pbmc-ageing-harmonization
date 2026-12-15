# Tissue Ageing Explorer

[Documentation](../README.md)

The React/Vite app in `site/` reads a static release created from existing
workflow outputs. It does not run analysis or require an API.

The site includes differential-expression, composition, Cell States, age-bin
trajectory, transcriptomic-clock, pathway, dataset, modelling, overview, and
about views. Cell-type and gene selections are shared across views when matching
results exist, and cell-type selectors use the shared type colors. A shared
gene set can be selected on the Pathways page or edited from a plot; it
highlights matching genes in the per-cell-type differential-expression plot and
the age-bin trajectory map. In the per-cell-type volcano plot, gene-set points
have a distinct outline and are drawn above ordinary points; the selected point is drawn last.

Cell-type groups and composition scopes use the curated display hierarchy in
`config/frontend.json`. The brain groups follow the broad frontend categories
(including Glia); the PBMC groups explicitly list AIFI labels
so their display mapping does not change when analytical parent mappings
change. New labels not yet listed remain under “Other.”

The per-gene volcano and pathway heatmap use combined linear age effects per
decade. The per-gene volcano plots the matching combined-model adjusted
p-values on its y axis, colors cell types using shades from their configured
hierarchy group color, and marks PBMC points with circles and brain points with
squares. The same tissue markers appear on per-cell-type volcano plots; the
trajectory UMAP keeps its own visual encoding. This view uses the same square
plot sizing as the per-cell-type volcano. Exact-gene lookups include
non-significant results; the pathway heatmap does not run an enrichment test.
The pathway matrix fits the available page width, groups columns by tissue and
cell class, and shows the gene, cell type and effect when a cell is hovered.
These views do not require clustered trajectory results. Full trajectory profiles are stored
once for the UMAP; the separate per-type age-bin preview remains available.
Standalone figures are exported as PNG files, deduplicated for single-cell
views and automatically recompressed losslessly when that reduces their size.
HTML reports and their embedded figures are copied unchanged.

Per-cell-type volcano-plot color shows the number of studies with a significant
result for the same contrast, regardless of direction. Zero is gray; missing
support is shown as unavailable. The viridis scale runs from one to the largest tested-
study count among the plotted genes. A switch beside reference-bin expression
colors points by study-balanced expression (log₂ CPM + 1) instead. This mode is
selected by default when study-support data are unavailable. Its color-bar
limits span available genes in the selected cell type's reference-expression
asset. Shared estimate formatting uses two decimals for magnitudes of at least
one and two significant digits below one; plot axes can use their own tick
formatting. Downloaded CSV statistics retain their source precision.

Choose blood or brain from the **Transcriptomic clocks** navigation menu; each
tissue has its own cell-type and model selectors. Available models are
listed from baseline to more advanced, the age axes stay fixed across selections,
and prediction points load only for the selected model. The across-cell-types
option shows donor-matched mean predictions within the selected tissue when available. New or updated
clock outputs must be exported before they appear in the site.

### Compare age associations across cell types

Open **Differential expression → Across cell types** to browse genes ranked by
how many cell types have a significant omnibus age-bin test. The table includes
all genes represented in those tests; its search, sort and page controls use a
compact index loaded with the page. Detailed per-gene records remain sharded
and load only when needed by related views. Columns summarize tested and
significant types, the maximum absolute effect in the oldest shared age bin,
and positive or negative estimates across all, blood and brain types. Direction
counts compare that same age-bin contrast with the reference bin; they are
descriptive and do not measure replication across studies.

Selecting a gene opens its regular gene view. Its age-bin chart is loaded from
the existing per-type preview chunks on demand; the across-cell-types table
does not download every gene trajectory up front. These effects are relative to
the displayed reference bin, not linear-age effects per decade. `make run-de`
refreshes per-tissue reports when a merge is available and the global comparison
when multiple tissue merges are available. See the
[DE workflow guide](../analysis/differential-expression.md) for tissue
selection.

Trajectory agreement and mean shared patterns remain in the combined report
artifacts; this discovery page does not display them. Recurrence across cell
types is distinct from replication across studies, and the existing DE views
retain their per-study support counts. This page adds no WGCNA or scientific
fits.

Refresh the export with `make site-export` to include the new assets from existing
combined results. Older releases without those optional summaries show an
unavailable message. Gene details load on selection; exporting and testing the
new page do not require refitting DE or trajectories.

### Run and refresh the site

The Docker-backed Make targets provide the locked Node environment; a local
Node installation is optional. Export the available pipeline results, then
start the live-reload development server:

```bash
make site-export
make serve-frontend
```

The server opens at `http://localhost:8000/`. Set `SITE_PORT` to change the
port. To serve it to other machines on the network, set `SITE_BIND=0.0.0.0`;
use a static build and a suitable web host for production. The server does not
run analysis or export results.

`make site-export` reads `output/analysis/per_type` by default. Set
`SITE_INPUT` to use another per-type directory, for example:

```bash
make site-export SITE_INPUT=output/test/analysis/per_type
```

Exporting replaces `site/public/data` after staging and validating a complete
release. It does not rerun analysis. Changes to analysis outputs, newly rendered
QC figures, or newly available clocks require another export. `make site-build`
validates the current export and creates the static site in `site/dist/`; run
both targets after changing source results before deploying a static build.
The interactive DE catalogue publishes combined models and the developmental
juvenile-age and age-25-versus-5 results. Per-study DE chunks are removed after
computing study-support counts. The developmental adult-age result is omitted
from the site but remains in the analysis outputs. Combined DE downloads are
prepared from source result tables during export and stored only as `.csv.gz`
archives; the browser extracts them when downloading and saves a plain
CSV with the original source values (per year for linear-age effects). Browsers
without decompression support receive the gzip archive instead.
These storage reductions take effect after re-exporting and rebuilding the site:

```bash
make site-export
make site-build
```

Deploy the complete resulting `site/dist/`, including the PNG assets and gzip
files. Download `.csv.gz` files and JSON/SVG `.gz.bin` companions must be served
as raw compressed bytes without HTTP `Content-Encoding`; the frontend handles
their decompression. Keep the original JSON files for browser fallback support.
The build expects to be served from the host root. See
[the data contract](data-contract.md) for asset contents, provenance,
release validation, and publication considerations.

For test data, run the relevant workflow first and point `SITE_INPUT` at its
per-type output. `make site-test-workflow` exercises existing `output/test`
artifacts without replacing the local export. Browser tests build an isolated
synthetic release and do not change the export. They check downloaded CSV
filenames and exact contents, decompression failures and fallback, matching
volcano sizes on desktop and mobile, model values, and PNG image loading.
Start with the affected unit file and, for browser behavior, one matching
journey:

```bash
make site-test-unit SITE_TEST_FILE=src/app/navigation.test.ts
make site-test-browser-focus SITE_BROWSER_FILTER="preloads combined age results"
```

Choose the journey that exercises your change; names are in
[`journeys.mjs`](../../site/tests/browser/journeys.mjs). For shared release/data
contracts or changes spanning views, use `make site-test site-test-browser`.
Use `make site-test-workflow` only when the contract between existing scientific
artifacts and the explorer needs coverage. The [test map](../development/test-map.md#frontend-and-export)
lists the relevant files and what each check proves.

Use `make site-test-browser-navigation` for navigation and visualization
journeys or `make site-test-browser-release` for release and loading behavior.
`make verify` includes frontend checks and the workflow-backed site check.

Generated exports, dependencies, and `site/dist/` are ignored by Git. Optional
gene annotations and curated pathway sets are rebuilt during export when their
local source inputs are available; see [INPUT_FILES.md](../inputs/files.md) for
pathway provenance and setup. Review the release manifest and any linked HTML
reports before publication: structured assets omit raw counts and per-cell
identifiers, but reports can contain sample-level details. The report links do
not include their companion downloads.
