# Single-cell RNA-seq annotation pipeline

This project provides a small Python CLI for:

- loading a `10x` directory, `.h5ad`, or `.mtx`
- running QC, normalization, HVG selection, PCA, neighbors, UMAP, and Leiden clustering
- calling cluster markers
- assigning cluster labels from a marker database
- exporting an annotated `.h5ad` plus summary tables

## Install

```bash
pip install -e .[dev]
```

## Quick start

```bash
scrna-annotate ^
  --input path\to\filtered_feature_bc_matrix ^
  --output-dir results ^
  --markers config\marker_db.yaml
```

Optional config file:

```bash
scrna-annotate ^
  --input path\to\data.h5ad ^
  --output-dir results ^
  --markers config\marker_db.yaml ^
  --config config\pipeline_config.yaml
```

## Outputs

- `annotated.h5ad`: processed AnnData object
- `cluster_annotation_summary.csv`: cluster-level label assignments and marker scores
- `rank_genes_groups.csv`: top marker genes per cluster

## Marker database format

```yaml
T_cells:
  positive: [CD3D, CD3E, TRBC1, IL7R]
  negative: [MS4A1, LST1]
NK_cells:
  positive: [NKG7, GNLY, PRF1]
```

Positive markers increase a cell type score. Negative markers penalize it.

## Notes

- Leiden clustering requires an installed backend such as `igraph` and `leidenalg` in many environments.
- The included marker database is a starter set for PBMC-like datasets and should usually be adapted for your tissue.
