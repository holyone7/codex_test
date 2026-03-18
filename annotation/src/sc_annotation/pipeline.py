from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

from sc_annotation.annotation import annotate_clusters


DEFAULT_CONFIG = {
    "qc": {
        "min_genes": 200,
        "min_cells": 3,
        "max_pct_mt": 20.0,
    },
    "preprocessing": {
        "target_sum": 1e4,
        "n_top_genes": 2000,
        "n_pcs": 30,
        "n_neighbors": 15,
        "cluster_resolution": 0.6,
    },
    "annotation": {
        "cluster_key": "leiden",
        "min_score_gap": 0.05,
        "top_ranked_genes": 10,
    },
}


def merge_config(user_config: dict | None) -> dict:
    config = {section: values.copy() for section, values in DEFAULT_CONFIG.items()}
    if not user_config:
        return config

    for section, overrides in user_config.items():
        if section in config and isinstance(overrides, dict):
            config[section].update(overrides)
        else:
            config[section] = overrides
    return config


def run_pipeline(adata, marker_db, output_dir: str, user_config: dict | None = None):
    config = merge_config(user_config)
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    qc_cfg = config["qc"]
    pp_cfg = config["preprocessing"]
    ann_cfg = config["annotation"]

    adata.var_names_make_unique()
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")

    sc.pp.filter_cells(adata, min_genes=qc_cfg["min_genes"])
    sc.pp.filter_genes(adata, min_cells=qc_cfg["min_cells"])
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
    adata = adata[adata.obs["pct_counts_mt"] <= qc_cfg["max_pct_mt"]].copy()

    sc.pp.normalize_total(adata, target_sum=pp_cfg["target_sum"])
    sc.pp.log1p(adata)
    adata.raw = adata

    sc.pp.highly_variable_genes(adata, n_top_genes=pp_cfg["n_top_genes"], flavor="seurat")
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=pp_cfg["n_neighbors"], n_pcs=pp_cfg["n_pcs"])
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=pp_cfg["cluster_resolution"], key_added=ann_cfg["cluster_key"])

    sc.tl.rank_genes_groups(adata, groupby=ann_cfg["cluster_key"], method="wilcoxon")

    cluster_expression = _summarize_clusters(adata, ann_cfg["cluster_key"])
    annotation_table = annotate_clusters(
        cluster_expression=cluster_expression,
        marker_db=marker_db,
        min_score_gap=ann_cfg["min_score_gap"],
    )

    cluster_map = annotation_table["assigned_label"].to_dict()
    adata.obs["predicted_cell_type"] = adata.obs[ann_cfg["cluster_key"]].map(cluster_map).astype("category")

    ranked_markers = _extract_ranked_markers(
        adata,
        ann_cfg["cluster_key"],
        top_n=ann_cfg["top_ranked_genes"],
    )

    annotation_table.to_csv(output_path / "cluster_annotation_summary.csv", index_label="cluster")
    ranked_markers.to_csv(output_path / "rank_genes_groups.csv", index=False)
    adata.write_h5ad(output_path / "annotated.h5ad")

    return adata, annotation_table, ranked_markers


def _summarize_clusters(adata, cluster_key: str) -> pd.DataFrame:
    matrix = adata.raw.X if adata.raw is not None else adata.X
    if hasattr(matrix, "toarray"):
        matrix = matrix.toarray()

    expression = pd.DataFrame(matrix, index=adata.obs_names, columns=adata.raw.var_names if adata.raw is not None else adata.var_names)
    expression[cluster_key] = adata.obs[cluster_key].astype(str).values
    return expression.groupby(cluster_key, observed=True).mean()


def _extract_ranked_markers(adata, cluster_key: str, top_n: int) -> pd.DataFrame:
    ranked = adata.uns["rank_genes_groups"]
    groups = list(ranked["names"].dtype.names)
    records: list[dict] = []

    for group in groups:
        names = ranked["names"][group][:top_n]
        scores = ranked["scores"][group][:top_n]
        logfoldchanges = ranked["logfoldchanges"][group][:top_n] if "logfoldchanges" in ranked else np.repeat(np.nan, top_n)
        pvals_adj = ranked["pvals_adj"][group][:top_n] if "pvals_adj" in ranked else np.repeat(np.nan, top_n)

        for rank, gene in enumerate(names, start=1):
            records.append(
                {
                    "cluster": group,
                    "rank": rank,
                    "gene": gene,
                    "score": scores[rank - 1],
                    "logfoldchange": logfoldchanges[rank - 1],
                    "pvals_adj": pvals_adj[rank - 1],
                }
            )

    return pd.DataFrame.from_records(records)
