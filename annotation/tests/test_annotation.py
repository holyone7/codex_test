import pandas as pd

from sc_annotation.annotation import MarkerSet, annotate_clusters


def test_annotate_clusters_assigns_expected_labels():
    cluster_expression = pd.DataFrame(
        {
            "CD3D": [8.0, 0.2, 0.1],
            "IL7R": [6.5, 0.1, 0.2],
            "MS4A1": [0.1, 7.2, 0.2],
            "CD79A": [0.2, 8.0, 0.1],
            "LST1": [0.3, 0.4, 7.8],
            "FCN1": [0.1, 0.3, 6.9],
        },
        index=["0", "1", "2"],
    )

    marker_db = {
        "T_cells": MarkerSet(positive=["CD3D", "IL7R"], negative=["MS4A1"]),
        "B_cells": MarkerSet(positive=["MS4A1", "CD79A"], negative=["CD3D"]),
        "Monocytes": MarkerSet(positive=["LST1", "FCN1"], negative=["CD3D", "MS4A1"]),
    }

    result = annotate_clusters(cluster_expression, marker_db, min_score_gap=0.1)

    assert result.loc["0", "assigned_label"] == "T_cells"
    assert result.loc["1", "assigned_label"] == "B_cells"
    assert result.loc["2", "assigned_label"] == "Monocytes"
