"""Export all indexed per-type residual graphs without trajectory reports."""

import argparse
from pathlib import Path

from .residual_graph import export_indexed_graphs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis-root', type=Path, required=True)
    parser.add_argument('--config', type=Path, default=Path('config/pipeline.json'))
    parser.add_argument('--top-genes', type=int)
    parser.add_argument('--max-padj', type=float)
    parser.add_argument('--cutoff', type=float)
    args = parser.parse_args()
    per_type = args.analysis_root / 'per_type'
    indexes = sorted((per_type / 'manifests').glob('*.json'))
    if not indexes:
        parser.error(f'No per-tissue DE indexes in {per_type / "manifests"}')
    scopes = [path.stem for path in indexes]
    result = export_indexed_graphs(per_type, args.analysis_root, scopes, args.top_genes,
                                   args.max_padj, args.cutoff, config_path=args.config)
    if result['status'] != 'complete':
        raise SystemExit(f'Residual graph run was partial; see {args.analysis_root / "residual_graphs/manifest.json"}')


if __name__ == '__main__':
    main()
