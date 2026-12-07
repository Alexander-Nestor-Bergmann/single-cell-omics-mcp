# Analysis report

**Question.** With default settings, what is the balanced accuracy of the marker-based annotation against the authors' cell-type labels?

**Answer.** With default settings, the marker-based annotation has a balanced accuracy of **0.6407** (0.6406719024268406) against the authors' cell-type labels.

I ran the default pipeline: load the dataset, quality control (21,720 cells kept), clustering (30 Leiden clusters), marker annotation, then the comparison, which covered 21,621 cells.

- **Balanced accuracy is the mean recall over the authors' labels**, so rare and common cell types count equally.
- **Plain accuracy is 0.695, below the 0.749 you'd get by calling every cell the most common type** (proximal tubule).
- **Five reference types are almost never recovered.** Connecting tubule, cortex collecting duct and podocyte cells have a recall of 0. Loop of Henle descending limb has 0.001 and distal convoluted tubule has 0.014.
- **The descending-limb label is the main source of error.** It was given to 5,276 cells, but only 688 cells carry it in the authors' labels. Most of the rest appear to be proximal tubule cells, whose recall is only 0.678.

**Value.** `0.6406719024268406`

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
| 1 | load_dataset | `{"dataset_version_id": "a305d1c6-2e04-42af-8643-ff300cfafacf", "sha256": "b4b31a4bf1c7448ec818f8831553d69a10fffdbd4cbdbccdd4fa6374f86c2565"}` | `{"n_cells": 27675, "n_genes": 26791}` | 5.78 |
| 2 | run_qc | `{"min_genes": 200, "min_counts": 500, "max_pct_mt": 40, "min_cells_per_gene": 3}` | `{"n_cells_before": 27675, "n_cells_after": 21797, "n_genes_before": 26791, "n_genes_after": 22626, "removed_low_genes": 0, "removed_low_counts": 0, "removed_high_mt": 5878, "n_doublets_removed": 0, "median_genes_per_cel…` | 1.18 |
| 3 | remove_doublets | `{"method": "scrublet", "batch_key": "donor_id", "seed": 0}` | `{"n_cells_before": 21797, "n_doublets": 77, "doublet_rate": 0.003532596228838831, "removed": true}` | 12.52 |
| 4 | normalise | `{"target_sum": 10000}` | `{"target_sum": 10000, "transform": "log1p(counts / total * target_sum)"}` | 0.22 |
| 5 | select_hvg | `{"n_top_genes": 2000, "flavor": "seurat_v3", "batch_key": "donor_id"}` | `{"n_top_genes": 2000, "flavor": "seurat_v3", "batch_key": "donor_id", "top_genes": ["MALAT1", "UMOD", "DEFB1", "TMSB4X", "IGFBP5", "WFDC2", "SLC12A1", "ATP6V1G3", "SLC26A7", "AQP2"]}` | 1.36 |
| 6 | pca_and_neighbour_graph | `{"n_pcs": 50, "n_neighbors": 15, "seed": 0}` | `{"n_pcs": 50, "n_neighbors": 15, "variance_explained": 0.37971499852864793}` | 5.3 |
| 7 | leiden | `{"resolution": 1, "seed": 0}` | `{"n_clusters": 30, "nmi_with_donor": 0.2691960562745575}` | 0.51 |
| 8 | annotate_clusters | `{"panel": "KIDNEY_CORTEX_PANEL (src/single_cell_omics_mcp/markers.py)", "n_labels": 16, "min_score": 0.5}` | `{"cells_per_label": {"epithelial cell of proximal tubule": 10985, "kidney loop of Henle descending limb epithelial cell": 5276, "mononuclear phagocyte": 1011, "kidney loop of Henle cortical thick ascending limb epitheli…` | 2.15 |
| 9 | compare_annotations | `{"prediction": "marker_annotation", "reference": "cell_type"}` | `{"prediction_key": "marker_annotation", "reference_key": "cell_type", "n_cells": 21621, "accuracy": 0.6950187317885389, "balanced_accuracy": 0.6406719024268406, "macro_f1": 0.5980976068001177, "majority_class_accuracy":…` | 0.09 |

### Tool calls requested by the model

1. `load_dataset({})` - ok, 0.0s
2. `run_qc({})` - ok, 0.0s
3. `cluster_cells({})` - ok, 0.0s
4. `annotate_clusters({})` - ok, 0.0s
5. `compare_annotations({})` - ok, 0.0s

### Software

- Language model: `claude-opus-5-5[1m] (via Claude Code)` (8 turns, 16 input and 831 output tokens)
- Random seed: 0
- Python 3.12.12 on macOS-26.7.3-arm64-arm-64bit
- Packages: single-cell-omics-mcp 0.1.0, scanpy 1.12.6, anndata 0.13.5, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, scikit-learn 1.9.1, igraph 1.0.0, leidenalg 0.12.0, pydeseq2 0.7.0, scikit-image 0.26.0, torch 2.15.0, transformers 5.26.0, mcp 2.3.0, anthropic 2.17.0

Report written 2026-12-07T14:06:48+00:00.
