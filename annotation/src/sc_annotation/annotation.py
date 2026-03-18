from __future__ import annotations

from dataclasses import dataclass

import pandas as pd


@dataclass(frozen=True)
class MarkerSet:
    positive: list[str]
    negative: list[str]


def normalize_gene_index(expression: pd.DataFrame) -> pd.DataFrame:
    normalized = expression.copy()
    normalized.columns = normalized.columns.astype(str).str.upper()
    return normalized.groupby(level=0, axis=1).mean()


def score_marker_sets(
    expression: pd.DataFrame,
    marker_db: dict[str, MarkerSet],
) -> pd.DataFrame:
    expression = normalize_gene_index(expression)
    scores: dict[str, pd.Series] = {}
    empty = pd.Series(0.0, index=expression.index, dtype=float)

    for cell_type, markers in marker_db.items():
        positive = [gene.upper() for gene in markers.positive if gene.upper() in expression.columns]
        negative = [gene.upper() for gene in markers.negative if gene.upper() in expression.columns]

        positive_score = expression[positive].mean(axis=1) if positive else empty
        negative_score = expression[negative].mean(axis=1) if negative else empty
        scores[cell_type] = positive_score - negative_score

    return pd.DataFrame(scores, index=expression.index)


def annotate_clusters(
    cluster_expression: pd.DataFrame,
    marker_db: dict[str, MarkerSet],
    min_score_gap: float = 0.05,
) -> pd.DataFrame:
    score_table = score_marker_sets(cluster_expression, marker_db)
    best_label = score_table.idxmax(axis=1)
    best_score = score_table.max(axis=1)

    if score_table.shape[1] > 1:
        sorted_scores = score_table.apply(lambda row: row.nlargest(2).tolist(), axis=1)
        score_gap = sorted_scores.apply(lambda values: values[0] - values[1] if len(values) > 1 else values[0])
    else:
        score_gap = best_score

    assigned_label = best_label.where(score_gap >= min_score_gap, "Unassigned")

    result = score_table.copy()
    result["assigned_label"] = assigned_label
    result["best_score"] = best_score
    result["score_gap"] = score_gap
    return result.sort_index()
