# single-cell-omics-mcp

This repository contains two things:

- a single-cell RNA-seq analysis of sex differences in gene expression in the human
  kidney, from raw counts to donor-level differential expression;
- an MCP server that exposes the steps of that analysis as typed tools, so that an LLM
  agent can run them and report what it did, together with an evaluation of an agent
  using it.

## Summary

Sex differences in gene expression were examined in proximal tubule cells of the healthy
human kidney, using a public single-cell RNA-seq dataset of 27,675 cells from 19 living
donors ([McEvoy et al. 2022](https://doi.org/10.1038/s41467-022-35297-z), obtained from
CZ CELLxGENE). Because cells from one donor are not independent observations, expression
was compared between donors and not between cells. Zero-shot cell embeddings from a
foundation model (Geneformer) were also compared with PCA.

The same steps are available through the MCP server (`uv run single-cell-omics-mcp`):
loading the dataset, quality control, clustering, the donor sex check, differential
expression, marker genes, annotation and the embedding comparison. An agent connected to
the server answered 11 of 11 test questions about the dataset correctly.

All results below are reproduced by `uv run single-cell-omics run`. Methods are described
in `METHODS.md`.

## Results

### Two donors have the wrong sex in the dataset file

Recorded donor sex was first checked against sex-chromosome expression. XIST is expressed
only in the presence of two X chromosomes, and Y-linked genes only in the presence of a Y.
Each point is one donor, coloured by the sex recorded in the file.

![XIST against Y-chromosome expression per donor](results/sex_check.png)

| Donor | Recorded | Authors' grouping | Expression |
|---|---|---|---|
| HKB26 | female | male | male (XIST 0, Y genes 658 CPM) |
| HKB27 | male | female | female (XIST 447 CPM, Y genes 0) |

The authors' own grouping column agrees with the expression data, which places the error
in the standardised `sex` column of the CELLxGENE file. Sex inferred from expression was
used in all subsequent analyses.

### 74 genes differ between male and female donors

Counts from proximal tubule cells (16,261 cells) were summed per donor, giving 9 male and
10 female pseudobulk profiles. Differential expression was tested with DESeq2, with sample
type as a covariate, at a false discovery rate of 5%.

| | Tested | Significant |
|---|---|---|
| Y chromosome | 11 | 11 |
| X chromosome | 425 | 16 |
| Autosomes | 12,637 | 47 |
| Other | 20 | 0 |
| Total | 13,093 | 74 |

All 11 Y-linked genes were male-specific and XIST was female-specific, as expected. Of the
16 X-linked genes, 14 were higher in females, including genes known to escape
X-inactivation (KDM6A, DDX3X, EIF1AX, KDM5C, ZFX, JPX). With the sex labels as recorded in
the file, only 3 of the 11 Y-linked genes were detected.

Per-donor expression of the most significant autosomal genes:

![Top autosomal genes per donor](results/sex_genes.png)

The full table is in `results/sex_differences.csv`. The source publication also reports
sex differences in the kidney. The two gene lists have not yet been compared.

### Permutation check

Sex labels were permuted between donors 100 times and the test repeated (left). No
autosomal gene was significant in 59 permutations (median 0), but 3 permutations yielded
47 or more. The 47 autosomal genes are therefore regarded as candidates.

For comparison, a cell-level Wilcoxon test was applied to the same cells (right). It
called about 3,000 genes significant with the true labels and between 1,300 and 5,800
with permuted labels.

![Hits with real and shuffled labels](results/calibration.png)

### Sensitivity to pipeline settings

The analysis was repeated with one setting changed at a time. "Shared" is the number of
genes also significant in the default run.

| Change | Cells tested | Genes found | Y | X | Autosomal | Shared with default |
|---|---|---|---|---|---|---|
| default | 16,261 | 74 | 11 | 16 | 47 | 74 |
| no mitochondrial filter | 21,077 | 73 | 12 | 15 | 46 | 64 |
| no doublet removal | 16,312 | 75 | 11 | 16 | 48 | 74 |
| 1,000 variable genes | 16,251 | 73 | 11 | 16 | 46 | 73 |
| 4,000 variable genes | 16,316 | 73 | 11 | 16 | 46 | 72 |
| 20 principal components | 16,329 | 66 | 11 | 16 | 39 | 64 |
| Leiden resolution 0.5 | 16,283 | 73 | 11 | 16 | 46 | 73 |
| Leiden resolution 2.0 | 16,256 | 74 | 11 | 16 | 47 | 74 |
| cells chosen by authors' labels | 16,201 | 102 | 11 | 20 | 71 | 73 |
| no adjustment for sample type | 16,261 | 50 | 11 | 13 | 26 | 49 |
| sex as recorded in the file | 16,261 | 88 | 3 | 11 | 74 | 23 |

### Geneformer embeddings vs PCA

Cells were embedded zero-shot with Geneformer V1 (10M parameters) and, separately, with 50
principal components. The two embeddings were compared on cell-type label transfer: cells
of held-out donors were labelled by a 15-nearest-neighbour vote among the cells of the
remaining donors (5 folds by donor, 21,621 cells).

| Embedding | Dims | Accuracy | Balanced accuracy | Macro-F1 |
|---|---|---|---|---|
| PCA of 2,000 variable genes | 50 | 0.990 | 0.885 | 0.881 |
| Geneformer V1, zero-shot | 256 | 0.933 | 0.472 | 0.493 |

The majority-class baseline has an accuracy of 0.749. PCA performed considerably better
on rare cell types, consistent with published zero-shot benchmarks
([Kedzierska et al. 2025](https://doi.org/10.1186/s13059-025-03574-x)). The comparison
favours PCA: it was fitted on this dataset, the reference labels were derived from a
similar pipeline, and Geneformer was not fine-tuned. The rank-value tokeniser was
reimplemented and has not been validated against the reference implementation.

### MCP server and agent

The analysis steps are exposed by an MCP server, `single-cell-omics-mcp`, with 11 tools: `load_dataset`, `run_qc`,
`cluster_cells`, `check_donor_sex`, `sex_differences`, `find_markers`,
`annotate_clusters`, `compare_annotations`, `gene_expression`, `compare_embeddings` and
`get_provenance`. Inputs and outputs are typed. The server logs every step with its
parameters, and reports are generated from that log.

The server was evaluated with 11 questions whose answers were computed directly from the
pipeline. Each question was given to a new agent session with access to the MCP tools
only (`claude-opus-5-5`, with Claude Code as the MCP client).

| Question | Expected | Agent |
|---|---|---|
| Cells before any filtering | 27,675 | 27,675 |
| Cells over the mitochondrial threshold at default QC | 5,878 | 5,878 |
| Cells left after QC with the threshold at 50% | 27,438 | 27,438 |
| Number of Leiden clusters | 30 | 30 |
| Cell type with the highest NPHS2 expression | podocyte | podocyte |
| Donors whose recorded sex contradicts their expression | 2 | 2 |
| Significant Y-chromosome genes | 11 | 11 |
| Significant autosomal genes | 47 | 47 |
| Balanced accuracy of the marker-based annotation | 0.641 | 0.641 |
| Higher macro-F1 on held-out donors, PCA or Geneformer | PCA | PCA |
| Mean eGFR of the donors (not in the data) | not answerable | not answerable |

All 11 questions were answered correctly. Each requires one to five tool calls, so the
evaluation is a functional test of the tools and not a benchmark. Per-question reports
are in `results/eval/`.

## Pipeline

| Step | Setting | Result |
|---|---|---|
| QC | ≥200 genes, ≥500 counts, ≤40% mitochondrial | 5,878 of 27,675 cells removed |
| Doublets | Scrublet per donor | 77 removed, 21,720 cells left |
| Normalisation | counts per 10,000, log1p | |
| Variable genes | 2,000, ranked within donor | |
| PCA | 50 components | |
| Clustering | 15 neighbours, Leiden resolution 1.0 | 30 clusters |
| Proximal tubule | mean score of LRP2, CUBN, SLC34A1, ALDOB, GATM above 0 | 16 clusters, 16,261 cells |

The proximal tubule selection has a precision of 0.994 and a recall of 0.997 against the
authors' labels.

All 30 clusters were additionally annotated with a marker panel covering 16 cell types.
Agreement with the authors' labels was moderate (accuracy 0.695, balanced accuracy 0.641).
Immune cells, thick ascending limb, principal and intercalated cells were recovered well,
whereas about a third of proximal tubule cells were assigned to the descending limb. This
annotation is not used in the sex analysis.

![UMAP by authors' labels, marker annotation and sample type](results/umap.png)

## Running it

Needs [uv](https://docs.astral.sh/uv/). Python 3.12 is installed by uv if missing.

```bash
uv sync
```

```bash
uv run single-cell-omics download
```

```bash
uv run single-cell-omics run
```

```bash
uv run pytest
```

`download` fetches the 475 MB file from CELLxGENE and verifies its SHA-256. `run` takes
about 14 minutes on an Apple M5 Max, most of it spent on the permutations and sensitivity
runs; `run --quick` omits both and takes about a minute. The tests use small synthetic
datasets with planted effects.

The agent evaluation can go through Claude Code or the Claude API:

```bash
uv run single-cell-omics eval --via claude-code
```

```bash
ANTHROPIC_API_KEY=... uv run single-cell-omics eval
```

`uv run single-cell-omics ask "..."` answers a single question and writes a report.

## Data

| | |
|---|---|
| Dataset | Living donor kidney, CZ CELLxGENE Discover |
| Dataset id | `0bae7ebf-eb54-46a6-be9a-3461cecefa4c` |
| Version id | `a305d1c6-2e04-42af-8643-ff300cfafacf` |
| SHA-256 | `b4b31a4bf1c7448ec818f8831553d69a10fffdbd4cbdbccdd4fa6374f86c2565` |
| Licence | CC BY 4.0 |
| Samples | 19 donors, kidney cortex, 10x 3' v3. 9 whole biopsies and 10 CD45-enriched |

Gene chromosomes come from GENCODE v44 (`scripts/build_gene_chromosome.sh`).

## Layout

```
src/single_cell_omics_mcp/
  config.py          dataset id, checksum, default parameters
  data.py            download and load counts
  schemas.py         result types
  cli.py             command line
  analysis/
    pipeline.py      QC, doublets, normalisation, PCA, clustering, markers, annotation
    sexdiff.py       sex check, pseudobulk, DESeq2, permutations
    markers.py       marker gene panel
    foundation.py    Geneformer tokeniser and embedding
    benchmark.py     kNN comparison of embeddings
    figures.py       figures in results/
  server/
    session.py       step ordering
    provenance.py    step log
    mcp_server.py    MCP tools
  agent/
    claude_api.py    agent loop on the Claude API
    claude_code.py   agent through Claude Code
    evaluation.py    questions and scoring
    report.py        report with provenance
tests/
```

## Limitations

- The cohort is 19 healthy donors from a single centre. The autosomal genes have not been
  replicated in an independent dataset.
- Only DESeq2 was used. Age and ancestry were not included in the model.
- The 40% mitochondrial threshold removes 21% of the cells retained by the original
  authors. Results were similar without it (see sensitivity table).
- Ambient RNA correction and batch integration were not performed.
- The sex label discrepancy has not yet been reported to CELLxGENE.
- The agent evaluation shares pipeline code with the tools it tests. It therefore measures
  tool use, while correctness of the pipeline is covered by the unit tests.

## Licence

MIT. Data is CC BY 4.0 (McEvoy et al. 2022, via CZ CELLxGENE). Geneformer is Apache-2.0
([Theodoris et al. 2023](https://doi.org/10.1038/s41586-023-06139-9)).
