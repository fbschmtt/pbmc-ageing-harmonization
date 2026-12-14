"""Check the public main entry point's modes without Docker or scientific data."""
from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import subprocess
import tempfile
from pathlib import Path

if __package__:
    from scripts.workflow_test_support import ROOT, prepare_project, stage_merges
else:
    from workflow_test_support import ROOT, prepare_project, stage_merges

STRICT_CONFIG = ROOT / 'tests' / 'strict_config_validation.config'


def require_no_warnings(name: str, output: str) -> None:
    warnings = [line for line in output.splitlines() if re.search(r'\bWARN(?:ING)?\b', line, re.IGNORECASE)]
    if warnings:
        raise RuntimeError(f'{name}: Nextflow emitted warnings:\n' + '\n'.join(warnings))


def check_modes(nextflow: str) -> None:
    (ROOT / 'output/tests').mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix='workflow-modes.', dir=ROOT / 'output/tests'))
    project = directory / 'project'
    prepare_project(project)
    stage_merges(project)
    cases = [
        ('default', [], {'CORE', 'DIFFERENTIAL_EXPRESSION', 'TOP_GENE_PROFILES', 'CELL_TYPE_ANALYSIS', 'INTEGRATION_BENCHMARK'}, True),
        ('full', ['--mode', 'full', '--run_clocks', 'false'], {'CORE', 'DIFFERENTIAL_EXPRESSION', 'TOP_GENE_PROFILES', 'CELL_TYPE_ANALYSIS', 'INTEGRATION_BENCHMARK'}, True),
        ('full-options', ['--mode', 'full', '--run_benchmark', 'false', '--run_clocks'],
         {'CORE', 'DIFFERENTIAL_EXPRESSION', 'TOP_GENE_PROFILES', 'CELL_TYPE_ANALYSIS', 'AGE_CLOCKS'}, True),
        ('harmonization', ['--mode', 'harmonization', '--run_benchmark', '--run_clocks', '--merge_single_cell', 'false'], {'CORE'}, False),
        ('harmonization-merge', ['--mode', 'harmonization', '--merge_single_cell'], {'CORE'}, True),
        ('analysis', ['--mode', 'analysis'],
         {'DIFFERENTIAL_EXPRESSION', 'TOP_GENE_PROFILES', 'CELL_TYPE_ANALYSIS'}, False),
        ('analysis-benchmark', ['--mode', 'analysis', '--run_benchmark'],
         {'DIFFERENTIAL_EXPRESSION', 'TOP_GENE_PROFILES', 'CELL_TYPE_ANALYSIS', 'INTEGRATION_BENCHMARK'}, False),
    ]
    environment = {**os.environ, 'NXF_OFFLINE': 'true'}

    def invoke(name, arguments, studies='fixture'):
        case = directory / name
        case.mkdir()
        command = [*shlex.split(nextflow), '-c', str(STRICT_CONFIG), '-log', str(case / 'nextflow.log'),
                   'run', 'main.nf',
                   '-profile', 'standard', '-preview', '-ansi-log', 'false',
                   '-with-dag', str(case / 'graph.dot'), '-work-dir', str(case / 'work'),
                   '--outdir', str(project), '--project_dir', str(project),
                   '--studies', studies, *arguments]
        result = subprocess.run(command, cwd=ROOT, env=environment, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)
        (case / 'console.log').write_text(result.stdout)
        require_no_warnings(name, result.stdout)
        if list(case.rglob('.command.sh')):
            raise RuntimeError(f'{name}: preview dispatched tasks or published outputs')
        return case, result

    for name, arguments, expected, merged in cases:
        case, result = invoke(name, arguments)
        if result.returncode:
            raise RuntimeError(f'{name}: graph preview failed\n{result.stdout}')
        graph = (case / 'graph.dot').read_text()
        workflows = {'CORE', 'DIFFERENTIAL_EXPRESSION', 'TOP_GENE_PROFILES',
                     'CELL_TYPE_ANALYSIS', 'AGE_CLOCKS', 'INTEGRATION_BENCHMARK'}
        actual = {name for name in workflows if f'label="{name}:' in graph}
        if actual != expected or ('CORE:MERGE_SINGLE_CELLS' in graph) != merged:
            raise RuntimeError(f'{name}: unexpected branches {actual}; see {case / "graph.dot"}')
        print(f'Passed workflow mode: {name}', flush=True)

    for name, arguments, message in [
        ('unknown', ['--mode', 'typo'], 'Unknown --mode'),
        ('zero-profiles', ['--top_age_gene_count', '0'], 'must be a positive integer'),
        ('invalid-profiles', ['--top_age_gene_count', 'typo'], 'must be a positive integer'),
        ('invalid-benchmark', ['--run_benchmark', 'maybe'], '--run_benchmark must be true or false'),
    ]:
        _, result = invoke(name, arguments)
        if result.returncode == 0 or message not in result.stdout:
            raise RuntimeError(f'{name}: expected preflight rejection {message!r}\n{result.stdout}')
        print(f'Passed mode preflight rejection: {name}', flush=True)

    # Exercise selection and merge discovery with the same cases as the Python
    # helper: configured custom prefixes, a selected tissue with no merge, and
    # an unknown study.
    settings = json.loads((project / 'config/pipeline.json').read_text())
    settings['tissues']['brain']['merge_artifact_prefix'] = 'custom_brain_'
    (project / 'config/pipeline.json').write_text(json.dumps(settings))
    registry_path = project / settings['studies_config']
    registry = json.loads(registry_path.read_text())
    registry['studies']['fixture_brain'] = {
        'input': 'input.h5ad', 'tissue': 'brain', 'annotation': {'method': 'existing'},
    }
    registry_path.write_text(json.dumps(registry))
    # Blood is available and brain is selected but unavailable: analysis should
    # continue with the available blood merge.
    case, result = invoke('selected-unavailable-tissue', ['--mode', 'analysis'],
                          studies='fixture,fixture_brain')
    if result.returncode:
        raise RuntimeError(f'selected-unavailable-tissue: expected available merge\n{result.stdout}')
    (project / 'harmonization/merged/custom_brain_single_cell_merged.h5ad').touch()
    (project / 'harmonization/merged/custom_brain_pseudobulk_merged.h5ad').touch()
    case, result = invoke('custom-merge-prefix', ['--mode', 'analysis'],
                          studies='fixture_brain')
    if result.returncode:
        raise RuntimeError(f'custom-merge-prefix: expected custom-prefixed merges\n{result.stdout}')
    _, result = invoke('unknown-study', ['--mode', 'analysis'], studies='unknown')
    if result.returncode == 0 or 'Unknown studies: [unknown]' not in result.stdout:
        raise RuntimeError(f'unknown-study: expected selection rejection\n{result.stdout}')
    print('Passed study selection and merge discovery parity cases', flush=True)
    case = directory / 'missing-merges'
    case.mkdir()
    command = [*shlex.split(nextflow), '-c', str(STRICT_CONFIG), '-log', str(case / 'nextflow.log'),
               'run', 'main.nf',
               '-profile', 'standard', '-preview', '-ansi-log', 'false',
               '-work-dir', str(case / 'work'), '--outdir', str(case / 'empty-output'),
               '--project_dir', str(project), '--mode', 'analysis']
    result = subprocess.run(command, cwd=ROOT, env=environment, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)
    require_no_warnings('missing-merges', result.stdout)
    if result.returncode == 0 or 'No single_cell_merged.h5ad merges found' not in result.stdout:
        raise RuntimeError(f'missing-merges: expected merge discovery failure\n{result.stdout}')
    print(f'Workflow mode logs and graphs: {directory}')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nextflow', default='nextflow')
    check_modes(parser.parse_args().nextflow)


if __name__ == '__main__':
    main()
