"""Analysis session: data, step ordering and provenance log."""

from __future__ import annotations

import time
from collections.abc import Callable
from pathlib import Path

import anndata as ad

from .. import schemas as S
from ..analysis import benchmark, foundation, pipeline, sexdiff
from ..analysis.markers import KIDNEY_CORTEX_PANEL
from ..config import DEFAULTS, KIDNEY, DatasetCard
from ..data import download_dataset, load_counts
from .provenance import Provenance, StepLog, environment


class StepOrderError(RuntimeError):
    """A step was requested before the step it depends on."""


Loader = Callable[[], ad.AnnData]


class AnalysisSession:
    def __init__(
        self,
        card: DatasetCard = KIDNEY,
        loader: Loader | None = None,
        panel: dict[str, list[str]] | None = None,
        hvg_flavor: str = "seurat_v3",
        embedder: Callable[[ad.AnnData], dict] | None = None,
        seed: int = DEFAULTS.seed,
        doublets: bool = True,
        target_cell_type: str = "epithelial cell of proximal tubule",
    ) -> None:
        self.card = card
        self.panel = panel or KIDNEY_CORTEX_PANEL
        self.hvg_flavor = hvg_flavor
        self.seed = seed
        self.doublets = doublets
        self.target_cell_type = target_cell_type
        self.de_table = None  # full gene table of the last sex_differences call
        self.adata: ad.AnnData | None = None
        self.log = StepLog()
        self._loader = loader or self._default_loader
        self._embedder = embedder or foundation.geneformer_embeddings
        self._done: set[str] = set()

    def _default_loader(self) -> ad.AnnData:
        return load_counts(download_dataset(self.card), self.card)

    def _require(self, *steps: str) -> ad.AnnData:
        missing = [s for s in steps if s not in self._done]
        if missing or self.adata is None:
            raise StepOrderError(
                f"Run {' and '.join(missing or ['load_dataset'])} first. "
                "Order: load_dataset -> run_qc -> cluster_cells -> everything else."
            )
        return self.adata

    def _invalidate(self, *steps: str) -> None:
        self._done -= set(steps)

    def load_dataset(self) -> S.DatasetSummary:
        t = time.time()
        self.adata = self._loader()
        self._done = {"load_dataset"}
        a = self.adata
        summary = S.DatasetSummary(
            name=self.card.name,
            source=self.card.source,
            dataset_id=self.card.dataset_id,
            dataset_version_id=self.card.dataset_version_id,
            licence=self.card.licence,
            publication_doi=self.card.publication_doi,
            n_cells=a.n_obs,
            n_genes=a.n_vars,
            n_donors=int(a.obs[self.card.donor_column].nunique()),
            cells_per_label={
                str(k): int(v) for k, v in a.obs[self.card.label_column].value_counts().items()
            },
        )
        self.log.record(
            "load_dataset",
            {"dataset_version_id": self.card.dataset_version_id, "sha256": self.card.sha256},
            {"n_cells": a.n_obs, "n_genes": a.n_vars},
            t,
        )
        return summary

    def run_qc(
        self,
        min_genes: int = DEFAULTS.min_genes,
        min_counts: int = DEFAULTS.min_counts,
        max_pct_mt: float = DEFAULTS.max_pct_mt,
        min_cells_per_gene: int = DEFAULTS.min_cells_per_gene,
    ) -> S.QCResult:
        if "run_qc" in self._done:
            # QC is destructive; reload before running it again
            self.load_dataset()
        a = self._require("load_dataset")
        t = time.time()
        params = {
            "min_genes": min_genes,
            "min_counts": min_counts,
            "max_pct_mt": max_pct_mt,
            "min_cells_per_gene": min_cells_per_gene,
        }
        res = pipeline.quality_control(a, **params)
        self._done.add("run_qc")
        self.log.record("run_qc", params, res.model_dump(), t)
        if self.doublets:
            t = time.time()
            donor = self.card.donor_column if self.card.donor_column in a.obs else None
            dbl = pipeline.remove_doublets(a, batch_key=donor, seed=self.seed)
            self.log.record(
                "remove_doublets",
                {"method": "scrublet", "batch_key": donor, "seed": self.seed},
                dbl.model_dump(),
                t,
            )
            res.n_doublets_removed = dbl.n_doublets
            res.n_cells_after = a.n_obs
        return res

    def cluster_cells(
        self,
        n_top_genes: int = DEFAULTS.n_top_genes,
        n_pcs: int = DEFAULTS.n_pcs,
        n_neighbors: int = DEFAULTS.n_neighbors,
        resolution: float = DEFAULTS.resolution,
        compute_umap: bool = False,
    ) -> S.ClusterResult:
        """normalise -> variable genes -> PCA -> neighbour graph -> Leiden."""
        a = self._require("load_dataset", "run_qc")
        self._invalidate(
            "find_markers",
            "annotate_clusters",
            "embeddings",
            "flag_target_cells",
            "sex_differences",
        )

        t = time.time()
        norm = pipeline.normalise(a, target_sum=DEFAULTS.target_sum)
        self.log.record("normalise", {"target_sum": DEFAULTS.target_sum}, norm.model_dump(), t)

        t = time.time()
        donor = self.card.donor_column if self.card.donor_column in a.obs else None
        hvg = pipeline.select_hvg(
            a, n_top_genes=n_top_genes, flavor=self.hvg_flavor, batch_key=donor
        )
        self.log.record(
            "select_hvg",
            {"n_top_genes": n_top_genes, "flavor": self.hvg_flavor, "batch_key": donor},
            hvg.model_dump(),
            t,
        )

        t = time.time()
        emb = pipeline.embed(
            a, n_pcs=n_pcs, n_neighbors=n_neighbors, seed=self.seed, compute_umap=compute_umap
        )
        self.log.record(
            "pca_and_neighbour_graph",
            {"n_pcs": n_pcs, "n_neighbors": n_neighbors, "seed": self.seed},
            emb.model_dump(),
            t,
        )

        t = time.time()
        res = pipeline.cluster(a, resolution=resolution, seed=self.seed)
        self.log.record(
            "leiden",
            {"resolution": resolution, "seed": self.seed},
            {"n_clusters": res.n_clusters, "nmi_with_donor": res.nmi_with_donor},
            t,
        )
        self._done.add("cluster_cells")
        return res

    def find_markers(self, n_genes: int = 5, clusters: list[str] | None = None) -> S.MarkerResult:
        a = self._require("load_dataset", "run_qc", "cluster_cells")
        t = time.time()
        res = pipeline.find_markers(a, groupby="leiden", n_genes=n_genes, clusters=clusters)
        self._done.add("find_markers")
        self.log.record(
            "find_markers",
            {"groupby": "leiden", "method": res.method, "n_genes": n_genes, "clusters": clusters},
            {"n_markers": len(res.markers)},
            t,
        )
        return res

    def annotate_clusters(self, min_score: float = 0.5) -> S.AnnotationResult:
        a = self._require("load_dataset", "run_qc", "cluster_cells")
        t = time.time()
        res = pipeline.annotate_clusters(a, self.panel, min_score=min_score, seed=self.seed)
        self._done.add("annotate_clusters")
        self.log.record(
            "annotate_clusters",
            {
                "panel": "KIDNEY_CORTEX_PANEL (src/single_cell_omics_mcp/analysis/markers.py)",
                "n_labels": len(self.panel),
                "min_score": min_score,
            },
            {"cells_per_label": res.cells_per_label},
            t,
        )
        return res

    def compare_annotations(
        self, prediction: str = "marker_annotation", reference: str = "cell_type"
    ) -> S.ComparisonResult:
        needs = {"marker_annotation": "annotate_clusters", "leiden": "cluster_cells"}
        a = self._require(
            "load_dataset",
            "run_qc",
            "cluster_cells",
            *([needs[prediction]] if prediction in needs else []),
        )
        for key in (prediction, reference):
            if key not in a.obs:
                raise KeyError(f"No column '{key}'. Available: {sorted(a.obs.columns)}")
        t = time.time()
        res = pipeline.compare_annotations(a, prediction, reference)
        self.log.record(
            "compare_annotations",
            {"prediction": prediction, "reference": reference},
            res.model_dump(exclude={"per_label", "note"}),
            t,
        )
        return res

    def gene_expression(self, gene_symbol: str, groupby: str = "cell_type") -> S.ExpressionResult:
        a = self._require("load_dataset", "run_qc", "cluster_cells")
        if groupby not in a.obs:
            raise KeyError(
                f"No column '{groupby}'. Run annotate_clusters first if you "
                "want 'marker_annotation'."
            )
        t = time.time()
        res = pipeline.gene_expression(a, gene_symbol, groupby)
        top = res.rows[0]
        self.log.record(
            "gene_expression",
            {"gene_symbol": gene_symbol, "groupby": groupby},
            {"top_group": top.group, "top_mean": top.mean_log_expression},
            t,
        )
        return res

    def check_donor_sex(self) -> S.DonorSexCheck:
        a = self._require("load_dataset")
        t = time.time()
        res = sexdiff.check_donor_sex(a, donor_key=self.card.donor_column)
        self._done.add("check_donor_sex")
        self.log.record(
            "check_donor_sex",
            {"xist_present_cpm": sexdiff.XIST_PRESENT_CPM, "y_present_cpm": sexdiff.Y_PRESENT_CPM},
            {"mismatched": res.mismatched, "inferred": {d.donor: d.inferred for d in res.donors}},
            t,
        )
        return res

    def flag_target_cells(self) -> S.CellTypeFlag:
        a = self._require("load_dataset", "run_qc", "cluster_cells")
        t = time.time()
        res = sexdiff.flag_cell_type(a, self.panel[self.target_cell_type], seed=self.seed)
        self._done.add("flag_target_cells")
        self.log.record(
            "flag_target_cells",
            {
                "cell_type": self.target_cell_type,
                "markers": res.markers,
                "rule": "cluster mean marker score > 0",
            },
            {
                "n_cells_flagged": res.n_cells_flagged,
                "clusters_flagged": [c.cluster for c in res.clusters if c.flagged],
            },
            t,
        )
        return res

    def sex_differences(
        self,
        sex_source: str = "inferred",
        adjust_for_sample_type: bool = True,
        cells: str = "marker_clusters",
        n_permutations: int = 0,
        n_cell_level_permutations: int = 0,
    ) -> S.SexDifferenceResult:
        """Donor-level sex comparison in the target cell type."""
        a = self._require("load_dataset", "run_qc", "cluster_cells")
        if "check_donor_sex" not in self._done or "sex_inferred" not in a.obs:
            self.check_donor_sex()
        if cells == "marker_clusters":
            self.flag_target_cells()
            cell_key = "is_proximal_tubule"
        elif cells == "author_labels":
            cell_key = "_author_target"
            a.obs[cell_key] = (
                a.obs[self.card.label_column].astype(str) == self.target_cell_type
            ).to_numpy()
        else:
            raise ValueError("cells must be 'marker_clusters' or 'author_labels'")
        if sex_source not in ("inferred", "recorded"):
            raise ValueError("sex_source must be 'inferred' or 'recorded'")
        group = "sex_inferred" if sex_source == "inferred" else "sex"
        covariate = "sample_type" if adjust_for_sample_type and "sample_type" in a.obs else None
        t = time.time()
        res, table = sexdiff.sex_differences(
            a,
            cell_key=cell_key,
            group=group,
            covariate=covariate,
            n_permutations=n_permutations,
            n_cell_level_permutations=n_cell_level_permutations,
            seed=self.seed,
        )
        self.de_table = table
        self._done.add("sex_differences")
        self.log.record(
            "sex_differences",
            {
                "cells": cells,
                "sex_source": sex_source,
                "design": res.design,
                "test": "DESeq2 Wald (pydeseq2), Benjamini-Hochberg",
                "alpha": res.alpha,
                "gene_filter": f">={sexdiff.MIN_COUNT} counts in at least half the donors of the "
                "smaller group",
                "min_cells_per_donor": sexdiff.MIN_CELLS_PER_DONOR,
                "n_permutations": n_permutations,
                "seed": self.seed,
            },
            {
                "n_genes_tested": res.n_genes_tested,
                "n_significant": res.n_significant,
                "significant_by_chromosome": res.significant_by_chromosome,
                "donors_per_group": res.donors_per_group,
            },
            t,
        )
        return res

    def compare_embeddings(self, k: int = 15, n_folds: int = 5) -> S.EmbeddingComparison:
        a = self._require("load_dataset", "run_qc", "cluster_cells")
        t = time.time()
        info = self._embedder(a)
        self._done.add("embeddings")
        self.log.record("foundation_model_embeddings", {"key": "X_geneformer"}, info, t)

        t = time.time()
        res = benchmark.compare_embeddings(
            a,
            {"PCA of highly variable genes": "X_pca", "Geneformer zero-shot": "X_geneformer"},
            label_key=self.card.label_column,
            donor_key=self.card.donor_column,
            k=k,
            n_folds=n_folds,
            foundation_model=info,
            seed=self.seed,
        )
        self.log.record(
            "compare_embeddings",
            {"k": k, "n_folds": n_folds, "metric": "cosine"},
            {
                s.embedding: {
                    "macro_f1": s.macro_f1,
                    "accuracy": s.accuracy,
                    "balanced_accuracy": s.balanced_accuracy,
                }
                for s in res.scores
            },
            t,
        )
        return res

    def provenance(self) -> Provenance:
        return Provenance(
            dataset=self.card.as_dict() if "load_dataset" in self._done else None,
            seed=self.seed,
            environment=environment(),
            steps=list(self.log.steps),
        )

    def save(self, path: Path) -> None:
        self._require("load_dataset").write_h5ad(path)
