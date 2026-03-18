from __future__ import annotations

import argparse

from sc_annotation.io import load_anndata, load_config, load_marker_database
from sc_annotation.pipeline import run_pipeline


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Single-cell RNA-seq annotation pipeline")
    parser.add_argument("--input", required=True, help="Path to 10x directory, .h5ad, or .mtx input")
    parser.add_argument("--output-dir", required=True, help="Directory for pipeline outputs")
    parser.add_argument("--markers", required=True, help="YAML marker database")
    parser.add_argument("--config", help="Optional YAML config overrides")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    adata = load_anndata(args.input)
    marker_db = load_marker_database(args.markers)
    config = load_config(args.config)
    run_pipeline(adata=adata, marker_db=marker_db, output_dir=args.output_dir, user_config=config)


if __name__ == "__main__":
    main()
