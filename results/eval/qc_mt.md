# Analysis report

**Question.** With the default quality-control thresholds, how many cells are flagged for exceeding the mitochondrial threshold?

**Answer.** With the default QC thresholds (more than 40% mitochondrial counts, at least 200 genes, at least 500 counts, and genes kept only if detected in at least 3 cells), **5,878 cells** are flagged for exceeding the mitochondrial threshold.

- **Starting point:** the dataset has 27,675 cells, and no cells were removed for having too few genes or too few counts.
- **After the mitochondrial filter:** 21,797 cells remain.
- **Doublet removal:** `run_qc` also ran a doublet-removal step on its own (scrublet, by donor). It removed 77 more cells, leaving 21,720. Those 77 are not counted in the 5,878.

**Value.** `5878`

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
| 1 | load_dataset | `{"dataset_version_id": "a305d1c6-2e04-42af-8643-ff300cfafacf", "sha256": "b4b31a4bf1c7448ec818f8831553d69a10fffdbd4cbdbccdd4fa6374f86c2565"}` | `{"n_cells": 27675, "n_genes": 26791}` | 4.56 |
| 2 | run_qc | `{"min_genes": 200, "min_counts": 500, "max_pct_mt": 40, "min_cells_per_gene": 3}` | `{"n_cells_before": 27675, "n_cells_after": 21797, "n_genes_before": 26791, "n_genes_after": 22626, "removed_low_genes": 0, "removed_low_counts": 0, "removed_high_mt": 5878, "n_doublets_removed": 0, "median_genes_per_cel…` | 0.9 |
| 3 | remove_doublets | `{"method": "scrublet", "batch_key": "donor_id", "seed": 0}` | `{"n_cells_before": 21797, "n_doublets": 77, "doublet_rate": 0.003532596228838831, "removed": true}` | 10.51 |

### Tool calls requested by the model

1. `load_dataset({})` - ok, 0.0s
2. `run_qc({})` - ok, 0.0s

### Software

- Language model: `claude-opus-5-5[1m] (via Claude Code)` (5 turns, 10 input and 517 output tokens)
- Random seed: 0
- Python 3.12.12 on macOS-26.7.3-arm64-arm-64bit
- Packages: single-cell-omics-mcp 0.1.0, scanpy 1.12.6, anndata 0.13.5, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, scikit-learn 1.9.1, igraph 1.0.0, leidenalg 0.12.0, pydeseq2 0.7.0, scikit-image 0.26.0, torch 2.15.0, transformers 5.26.0, mcp 2.3.0, anthropic 2.17.0

Report written 2026-12-07T14:00:17+00:00.
