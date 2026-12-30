"""Validate explicitly supplied residual-graph overrides before a workflow runs."""

import argparse
from pathlib import Path

from .config import resolve_residual_graph_settings


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--graph-top-genes', type=int)
    parser.add_argument('--graph-max-padj', type=float)
    parser.add_argument('--graph-cutoff', type=float)
    args = parser.parse_args()
    resolve_residual_graph_settings(args.config, top_genes=args.graph_top_genes,
                                    max_padj=args.graph_max_padj, correlation_cutoff=args.graph_cutoff)


if __name__ == '__main__':
    main()
