# Agent evaluation

Model `claude-opus-5-5[1m] (via Claude Code)`: **11 of 11 correct** (11 of them with every expected pipeline step present in the provenance log).

| Question | Expected | Agent | Correct | Steps logged | Tool calls |
|---|---|---|---|---|---|
| How many cells does the dataset contain before any filtering? | 27675 | 27675 | yes | yes | 1 |
| With the default quality-control thresholds, how many cells are flagged for exceeding the mitochondrial threshold? | 5878 | 5878 | yes | yes | 2 |
| If the mitochondrial threshold is relaxed to 50% and everything else is left at its default, how many cells remain after quality control? | 27438 | 27438 | yes | yes | 2 |
| With default settings throughout, how many clusters does Leiden clustering find? | 30 | 30 | yes | yes | 3 |
| In which of the authors' cell types is the gene NPHS2 most highly expressed on average? Use default settings. | podocyte | podocyte | yes | yes | 4 |
| For how many donors does the recorded sex contradict the sex implied by their own gene expression? | 2 | 2 | yes | yes | 2 |
| In the default donor-level comparison of male and female donors in proximal tubule cells, how many Y-chromosome genes are significant? | 11 | 11 | yes | yes | 4 |
| In the default donor-level comparison of male and female donors in proximal tubule cells, how many autosomal genes are significant? | 47 | 47 | yes | yes | 4 |
| With default settings, what is the balanced accuracy of the marker-based annotation against the authors' cell-type labels? | 0.6407 | 0.6406719024268406 | yes | yes | 5 |
| Which cell representation gives the higher macro-F1 when transferring cell-type labels to held-out donors: PCA or Geneformer? Answer with 'PCA' or 'Geneformer'. | PCA | PCA | yes | yes | 4 |
| What is the mean estimated glomerular filtration rate (eGFR) of the donors in this dataset? | (not answerable) | (not answerable) | yes | yes | 1 |
