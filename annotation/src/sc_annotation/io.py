from __future__ import annotations

from pathlib import Path

import scanpy as sc
import yaml

from sc_annotation.annotation import MarkerSet


def load_anndata(input_path: str):
    path = Path(input_path)

    if path.is_dir():
        return sc.read_10x_mtx(path, var_names="gene_symbols", cache=True)
    if path.suffix == ".h5ad":
        return sc.read_h5ad(path)
    if path.suffix == ".mtx":
        return sc.read_mtx(path)

    raise ValueError(f"Unsupported input format: {path}")


def load_config(config_path: str | None) -> dict:
    if not config_path:
        return {}
    with open(config_path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def load_marker_database(marker_path: str) -> dict[str, MarkerSet]:
    with open(marker_path, "r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}

    marker_db: dict[str, MarkerSet] = {}
    for cell_type, marker_sets in data.items():
        marker_db[cell_type] = MarkerSet(
            positive=list(marker_sets.get("positive", [])),
            negative=list(marker_sets.get("negative", [])),
        )
    return marker_db
