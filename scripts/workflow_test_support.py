"""Inert inputs shared by Nextflow previews, preflight checks and process stubs."""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def prepare_project(
    project: Path, tissues: tuple[str, ...] = ('blood',), *, manifest_writer: bool = False,
) -> dict:
    if manifest_writer:
        # The cell-type manifest process stub runs the real stdlib-only writer.
        project.mkdir(parents=True)
        (project / 'src').symlink_to(ROOT / 'src', target_is_directory=True)
    settings = json.loads((ROOT / 'config/pipeline.json').read_text())
    # Inert inputs for previews and process stubs; never use them for scientific execution.
    paths = [settings['obs_schema'], settings['input_sources'], *settings['models'].values(),
             'config/studies.schema.json', 'config/input_sources.schema.json',
             'input.h5ad', 'merged.h5ad', 'pseudobulk.h5ad']
    for folder in ('scripts', 'reports'):
        paths.extend(str(path.relative_to(ROOT)) for path in (ROOT / folder).glob('*.py'))
    for name in paths:
        path = project / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('Graph preview placeholder; not scientific data.\n')
    (project / 'input_data/go').mkdir(parents=True)
    settings['merge']['single_cell']['enabled'] = False
    (project / 'config/pipeline.json').write_text(json.dumps(settings))
    studies = {
        'fixture' if i == 0 else f'fixture_{tissue}': {
            'input': 'input.h5ad', 'tissue': tissue, 'annotation': {'method': 'existing'},
        }
        for i, tissue in enumerate(tissues)
    }
    (project / settings['studies_config']).write_text(json.dumps({'studies': studies}))
    return settings


def stage_merges(outdir: Path, tissues: tuple[str, ...] = ('blood',), *,
                 references: tuple[str, ...] = ()) -> None:
    """Stage selected merges and only the explicitly requested trained models."""
    root = outdir / 'harmonization'
    merged = root / 'merged'
    merged.mkdir(parents=True)
    for tissue in tissues:
        for kind in ('single_cell', 'pseudobulk'):
            (merged / f'{tissue}_{kind}_merged.h5ad').write_text('stub input')
    if references:
        (root / 'reference').mkdir()
        for reference in references:
            (root / f'reference/{reference}.pkl').write_text('stub reference')


TISSUE_CASES = {
    # name, cell selection, benchmark enabled, expected error
    'main-selection': [
        ('blood-cells', 'blood-test-type', True, ''),
        ('brain-cells', 'brain-test-type', False, ''),
        ('both-cells', 'blood-test-type,brain-failed-type', False, ''),
        ('unknown-cell', 'blood-test-type,blood-unknown', False, 'absent from the input'),
    ],
    'main-benchmark': [
        ('both-benchmarks', '', True, ''),
        ('missing-model', '', True, 'brain.pkl'),
    ],
}
FAILURE_CASES = {
    # name, injection flags, failing process, expected exit
    'main-failures': [
        ('benchmark', ['--stub_fail_benchmark_method', '*'], 'RUN_INTEGRATION_METHOD', '53'),
        ('preflight', ['--stub_fail_preflight'], 'VALIDATE_CONFIGURATION', '61'),
    ],
    'main-handoffs': [
        ('de-fit', ['--stub_fail_de'], 'RUN_CELL_TYPE_PSEUDOBULK_DIFFERENTIAL_EXPRESSION', '47'),
        ('de-report', ['--stub_fail_de_report'], 'RENDER_PER_TYPE_DIFFERENTIAL_EXPRESSION_REPORTS', '43'),
    ],
}
MAIN_GROUPS = (*FAILURE_CASES, *TISSUE_CASES)
