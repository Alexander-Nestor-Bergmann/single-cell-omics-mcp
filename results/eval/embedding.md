# Analysis report

**Question.** Which cell representation gives the higher macro-F1 when transferring cell-type labels to held-out donors: PCA or Geneformer? Answer with 'PCA' or 'Geneformer'.

**Answer.** PCA gives the higher macro-F1. With default settings, it scored 0.881 and Geneformer scored 0.493.

The test was a 15-nearest-neighbour label-transfer, run in 5 folds so that each cell's label is predicted only from other donors' cells. It used 21,621 cells after quality control.

| Representation | Dimensions | Macro-F1 (spread across folds) | Accuracy | Balanced accuracy |
|---|---|---|---|---|
| PCA of highly variable genes | 50 | 0.881 (±0.056) | 0.990 | 0.885 |
| Geneformer, zero-shot | 256 | 0.493 (±0.033) | 0.933 | 0.472 |

Geneformer's overall accuracy is still fairly high. That's mostly because 75% of cells belong to the largest cell type (the tool reports a majority-class accuracy of 0.749). Its low macro-F1 and balanced accuracy show that it does poorly on the rarer cell types.

The comparison isn't fully even. The PCA was fitted on this dataset, without using the labels. Geneformer was used as pretrained and was not trained on this dataset at all.

**Value.** `PCA`

## How this was produced

### Data

- Dataset: Living donor kidney (CZ CELLxGENE Discover)
- Dataset id: `0bae7ebf-eb54-46a6-be9a-3461cecefa4c`
- Dataset version id: `a305d1c6-2e04-42af-8643-ff300cfafacf`
- File SHA-256: `b4b31a4bf1c7448ec818f8831553d69a10fffdbd4cbdbccdd4fa6374f86c2565`
- Publication: https://doi.org/10.1038/s41467-022-35297-z
- Licence: CC BY 4.0 (all data on CZ CELLxGENE Discover)

### Steps run by the server, in order

| # | Step | Parameters | Result | Seconds |
|---|---|---|---|---|
| 1 | load_dataset | `{"dataset_version_id": "a305d1c6-2e04-42af-8643-ff300cfafacf", "sha256": "b4b31a4bf1c7448ec818f8831553d69a10fffdbd4cbdbccdd4fa6374f86c2565"}` | `{"n_cells": 27675, "n_genes": 26791}` | 4.51 |
| 2 | run_qc | `{"min_genes": 200, "min_counts": 500, "max_pct_mt": 40, "min_cells_per_gene": 3}` | `{"n_cells_before": 27675, "n_cells_after": 21797, "n_genes_before": 26791, "n_genes_after": 22626, "removed_low_genes": 0, "removed_low_counts": 0, "removed_high_mt": 5878, "n_doublets_removed": 0, "median_genes_per_cel…` | 0.86 |
| 3 | remove_doublets | `{"method": "scrublet", "batch_key": "donor_id", "seed": 0}` | `{"n_cells_before": 21797, "n_doublets": 77, "doublet_rate": 0.003532596228838831, "removed": true}` | 10.99 |
| 4 | normalise | `{"target_sum": 10000}` | `{"target_sum": 10000, "transform": "log1p(counts / total * target_sum)"}` | 0.23 |
| 5 | select_hvg | `{"n_top_genes": 2000, "flavor": "seurat_v3", "batch_key": "donor_id"}` | `{"n_top_genes": 2000, "flavor": "seurat_v3", "batch_key": "donor_id", "top_genes": ["MALAT1", "UMOD", "DEFB1", "TMSB4X", "IGFBP5", "WFDC2", "SLC12A1", "ATP6V1G3", "SLC26A7", "AQP2"]}` | 1.23 |
| 6 | pca_and_neighbour_graph | `{"n_pcs": 50, "n_neighbors": 15, "seed": 0}` | `{"n_pcs": 50, "n_neighbors": 15, "variance_explained": 0.37971499852864793}` | 4.65 |
| 7 | leiden | `{"resolution": 1, "seed": 0}` | `{"n_clusters": 30, "nmi_with_donor": 0.2691960562745575}` | 0.45 |
| 8 | foundation_model_embeddings | `{"key": "X_geneformer"}` | `{"model": "Geneformer V1 (6 layers, 256-d, about 10M parameters)", "repository": "https://huggingface.co/ctheodoris/Geneformer", "revision": "1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5", "subfolder": "Geneformer-V1-10M", …` | 0.01 |
| 9 | compare_embeddings | `{"k": 15, "n_folds": 5, "metric": "cosine"}` | `{"PCA of highly variable genes": {"macro_f1": 0.8810811147037256, "accuracy": 0.9901022154386938, "balanced_accuracy": 0.8854818737275284}, "Geneformer zero-shot": {"macro_f1": 0.49300963790725816, "accuracy": 0.9326118…` | 13.7 |

### Tool calls requested by the model

1. `load_dataset({})` - ok, 0.0s
2. `run_qc({})` - ok, 0.0s
3. `cluster_cells({})` - ok, 0.0s
4. `compare_embeddings({})` - ok, 0.0s

### Software

- Language model: `claude-opus-5-5[1m] (via Claude Code)` (7 turns, 14 input and 875 output tokens)
- Random seed: 0
- Python 3.12.12 on macOS-26.7.3-arm64-arm-64bit
- Packages: single-cell-omics-mcp 0.1.0, scanpy 1.12.6, anndata 0.13.5, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, scikit-learn 1.9.1, igraph 1.0.0, leidenalg 0.12.0, pydeseq2 0.7.0, scikit-image 0.26.0, torch 2.15.0, transformers 5.26.0, mcp 2.3.0, anthropic 2.17.0

Report written 2026-12-07T14:08:00+00:00.
