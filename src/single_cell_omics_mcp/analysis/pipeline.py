"""QC, normalisation, clustering, marker genes and annotation."""

from __future__ import annotations

import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn import metrics

from .. import schemas as S
from ..config import DEFAULTS, UNLABELLED

UNASSIGNED = "unassigned"


def quality_control(
    adata: ad.AnnData,
    min_genes: int = DEFAULTS.min_genes,
    min_counts: int = DEFAULTS.min_counts,
    max_pct_mt: float = DEFAULTS.max_pct_mt,
    min_cells_per_gene: int = DEFAULTS.min_cells_per_gene,
) -> S.QCResult:
    """Filter cells by gene count, total counts and mitochondrial fraction, and genes by number of
    cells.
    """
    n_cells, n_genes = adata.shape
    adata.var["mt"] = adata.var["gene_symbol"].str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    low_genes = adata.obs["n_genes_by_counts"] < min_genes
    low_counts = adata.obs["total_counts"] < min_counts
    high_mt = adata.obs["pct_counts_mt"] > max_pct_mt
    keep_cells = ~(low_genes | low_counts | high_mt)
    adata._inplace_subset_obs(keep_cells.to_numpy())

    cells_per_gene = np.asarray((adata.X > 0).sum(axis=0)).ravel()
    adata._inplace_subset_var(cells_per_gene >= min_cells_per_gene)

    return S.QCResult(
        n_cells_before=n_cells,
        n_cells_after=adata.n_obs,
        n_genes_before=n_genes,
        n_genes_after=adata.n_vars,
        removed_low_genes=int(low_genes.sum()),
        removed_low_counts=int(low_counts.sum()),
        removed_high_mt=int(high_mt.sum()),
        median_genes_per_cell=float(adata.obs["n_genes_by_counts"].median()),
        median_counts_per_cell=float(adata.obs["total_counts"].median()),
        median_pct_mt=float(adata.obs["pct_counts_mt"].median()),
    )


def remove_doublets(
    adata: ad.AnnData,
    batch_key: str | None = "donor_id",
    seed: int = DEFAULTS.seed,
    remove: bool = True,
) -> S.DoubletResult:
    """Flag doublets with Scrublet, per batch, and optionally remove them."""
    n = adata.n_obs
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc.pp.scrublet(adata, batch_key=batch_key, random_state=seed)
    flagged = adata.obs["predicted_doublet"].fillna(False).to_numpy().astype(bool)
    if remove:
        adata._inplace_subset_obs(~flagged)
    return S.DoubletResult(
        n_cells_before=n,
        n_doublets=int(flagged.sum()),
        doublet_rate=float(flagged.mean()),
        removed=remove,
    )


def normalise(adata: ad.AnnData, target_sum: float = DEFAULTS.target_sum) -> S.NormaliseResult:
    """Normalise counts per cell to ``target_sum`` and log1p. Starts from ``layers['counts']``."""
    adata.X = adata.layers["counts"].copy()
    sc.pp.normalize_total(adata, target_sum=target_sum)
    sc.pp.log1p(adata)
    return S.NormaliseResult(target_sum=target_sum, transform="log1p(counts / total * target_sum)")


def select_hvg(
    adata: ad.AnnData,
    n_top_genes: int = DEFAULTS.n_top_genes,
    flavor: str = "seurat_v3",
    batch_key: str | None = "donor_id",
) -> S.HVGResult:
    """Select highly variable genes, ranked within ``batch_key``."""
    kwargs = {"n_top_genes": n_top_genes, "flavor": flavor, "batch_key": batch_key}
    if flavor == "seurat_v3":
        kwargs["layer"] = "counts"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc.pp.highly_variable_genes(adata, **kwargs)
    hv = adata.var[adata.var["highly_variable"]]
    rank_col = "highly_variable_rank" if "highly_variable_rank" in hv else "dispersions_norm"
    ascending = rank_col == "highly_variable_rank"
    top = hv.sort_values(rank_col, ascending=ascending)["gene_symbol"].head(10).tolist()
    return S.HVGResult(
        n_top_genes=int(adata.var["highly_variable"].sum()),
        flavor=flavor,
        batch_key=batch_key,
        top_genes=top,
    )


def embed(
    adata: ad.AnnData,
    n_pcs: int = DEFAULTS.n_pcs,
    n_neighbors: int = DEFAULTS.n_neighbors,
    seed: int = DEFAULTS.seed,
    compute_umap: bool = True,
) -> S.EmbedResult:
    """PCA on scaled variable genes, neighbour graph, optional UMAP."""
    hv = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(hv, max_value=10)
    n_pcs = min(n_pcs, hv.n_vars - 1, hv.n_obs - 1)
    sc.pp.pca(hv, n_comps=n_pcs, svd_solver="arpack", random_state=seed)
    adata.obsm["X_pca"] = hv.obsm["X_pca"]
    explained = float(hv.uns["pca"]["variance_ratio"].sum())
    build_graph(adata, use_rep="X_pca", n_neighbors=n_neighbors, seed=seed)
    if compute_umap:
        sc.tl.umap(adata, random_state=seed)
    return S.EmbedResult(n_pcs=n_pcs, n_neighbors=n_neighbors, variance_explained=explained)


def build_graph(
    adata: ad.AnnData,
    use_rep: str,
    n_neighbors: int = DEFAULTS.n_neighbors,
    seed: int = DEFAULTS.seed,
    key_added: str | None = None,
    metric: str = "euclidean",
) -> None:
    """kNN graph on an embedding in ``adata.obsm``."""
    sc.pp.neighbors(
        adata,
        n_neighbors=min(n_neighbors, adata.n_obs - 1),
        use_rep=use_rep,
        random_state=seed,
        key_added=key_added,
        metric=metric,
    )


def cluster(
    adata: ad.AnnData,
    resolution: float = DEFAULTS.resolution,
    seed: int = DEFAULTS.seed,
    key_added: str = "leiden",
    neighbors_key: str | None = None,
) -> S.ClusterResult:
    """Leiden clustering on the neighbour graph."""
    sc.tl.leiden(
        adata,
        resolution=resolution,
        random_state=seed,
        key_added=key_added,
        neighbors_key=neighbors_key,
        flavor="igraph",
        n_iterations=2,
        directed=False,
    )
    counts = adata.obs[key_added].value_counts()
    nmi = (
        float(metrics.normalized_mutual_info_score(adata.obs["donor_id"], adata.obs[key_added]))
        if "donor_id" in adata.obs
        else float("nan")
    )
    return S.ClusterResult(
        key=key_added,
        resolution=resolution,
        n_clusters=int(counts.size),
        sizes=[S.ClusterSize(cluster=str(c), n_cells=int(n)) for c, n in counts.items()],
        nmi_with_donor=nmi,
    )


def find_markers(
    adata: ad.AnnData,
    groupby: str = "leiden",
    method: str = DEFAULTS.marker_method,
    n_genes: int = DEFAULTS.n_marker_genes,
    clusters: list[str] | None = None,
) -> S.MarkerResult:
    """Top over-expressed genes per group (Wilcoxon, one group against the rest)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc.tl.rank_genes_groups(adata, groupby=groupby, method=method, pts=True, use_raw=False)
    df = sc.get.rank_genes_groups_df(adata, group=None)
    if "group" not in df:  # single group
        df["group"] = adata.obs[groupby].cat.categories[0]
    df = df[df["logfoldchanges"] > 0]
    if clusters is not None:
        df = df[df["group"].astype(str).isin([str(c) for c in clusters])]
    df = df.groupby("group", observed=True).head(n_genes)
    symbols = adata.var["gene_symbol"]
    markers = [
        S.MarkerGene(
            cluster=str(r.group),
            gene_symbol=str(symbols[r.names]),
            ensembl_id=str(r.names),
            log2_fold_change=float(r.logfoldchanges),
            p_adj=float(r.pvals_adj),
            pct_in=float(r.pct_nz_group),
            pct_out=float(r.pct_nz_reference),
        )
        for r in df.itertuples()
    ]
    return S.MarkerResult(groupby=groupby, method=method, markers=markers)


def annotate_clusters(
    adata: ad.AnnData,
    panel: dict[str, list[str]],
    groupby: str = "leiden",
    key_added: str = "marker_annotation",
    min_score: float = 0.5,
    seed: int = DEFAULTS.seed,
) -> S.AnnotationResult:
    """Assign each cluster the cell type with the highest marker score, standardised across clusters."""
    symbol_to_id = _symbol_lookup(adata)
    scores: dict[str, np.ndarray] = {}
    missing: dict[str, list[str]] = {}
    for label, genes in panel.items():
        ids = [symbol_to_id[g] for g in genes if g in symbol_to_id]
        absent = [g for g in genes if g not in symbol_to_id]
        if absent:
            missing[label] = absent
        if not ids:
            continue
        sc.tl.score_genes(adata, ids, score_name="_score", random_state=seed, use_raw=False)
        scores[label] = adata.obs.pop("_score").to_numpy()
    if len(scores) < 2:
        raise ValueError("Need marker genes for at least two labels present in the data.")

    per_cell = pd.DataFrame(scores, index=adata.obs_names)
    groups = adata.obs[groupby].astype(str)
    per_cluster = per_cell.groupby(groups.to_numpy()).mean()
    sd = per_cluster.std(ddof=0).replace(0, np.nan)
    per_cluster = ((per_cluster - per_cluster.mean()) / sd).fillna(0.0)
    sizes = groups.value_counts()

    rows, mapping = [], {}
    for cl, row in per_cluster.iterrows():
        ranked = row.sort_values(ascending=False)
        best, second = ranked.index[0], ranked.index[1]
        label = best if ranked.iloc[0] >= min_score else UNASSIGNED
        mapping[cl] = label
        rows.append(
            S.ClusterAnnotation(
                cluster=str(cl),
                n_cells=int(sizes[cl]),
                label=label,
                score=float(ranked.iloc[0]),
                runner_up=str(second),
                margin=float(ranked.iloc[0] - ranked.iloc[1]),
            )
        )
    adata.obs[key_added] = pd.Categorical(adata.obs[groupby].astype(str).map(mapping))
    rows.sort(key=lambda r: -r.n_cells)
    return S.AnnotationResult(
        key=key_added,
        method="cluster-mean marker-gene score, standardised across clusters",
        clusters=rows,
        cells_per_label={k: int(v) for k, v in adata.obs[key_added].value_counts().items()},
        markers_missing=missing,
    )


def compare_annotations(
    adata: ad.AnnData,
    prediction_key: str,
    reference_key: str = "cell_type",
) -> S.ComparisonResult:
    """Agreement between two labellings. Label metrics are computed only if label names overlap."""
    keep = (adata.obs[reference_key].astype(str) != UNLABELLED).to_numpy()
    truth = adata.obs[reference_key].astype(str).to_numpy()[keep]
    pred = adata.obs[prediction_key].astype(str).to_numpy()[keep]
    labels = sorted(set(truth))
    shared = set(labels) & set(pred)
    majority = float(pd.Series(truth).value_counts(normalize=True).iloc[0])

    acc = bal = f1 = None
    per_label: list[S.LabelScore] = []
    if shared:
        acc = float(metrics.accuracy_score(truth, pred))
        p, r, f, s = metrics.precision_recall_fscore_support(
            truth, pred, labels=labels, zero_division=0
        )
        bal, f1 = float(r.mean()), float(f.mean())
        per_label = [
            S.LabelScore(
                label=lab,
                support=int(s[i]),
                precision=float(p[i]),
                recall=float(r[i]),
                f1=float(f[i]),
            )
            for i, lab in enumerate(labels)
        ]
        note = (
            "Balanced accuracy is the mean recall over reference labels; macro-F1 is the "
            "mean F1 over reference labels. Both weight a rare cell type like a common one."
        )
    else:
        note = "No shared label names: only grouping agreement (ARI, NMI) is reported."
    return S.ComparisonResult(
        prediction_key=prediction_key,
        reference_key=reference_key,
        n_cells=int(keep.sum()),
        accuracy=acc,
        balanced_accuracy=bal,
        macro_f1=f1,
        majority_class_accuracy=majority,
        adjusted_rand_index=float(metrics.adjusted_rand_score(truth, pred)),
        normalised_mutual_information=float(metrics.normalized_mutual_info_score(truth, pred)),
        per_label=per_label,
        note=note,
    )


def gene_expression(adata: ad.AnnData, gene_symbol: str, groupby: str) -> S.ExpressionResult:
    """Mean log-normalised expression and fraction of expressing cells per group."""
    lookup = _symbol_lookup(adata)
    if gene_symbol not in lookup:
        raise KeyError(f"Gene '{gene_symbol}' is not in the data (after QC).")
    gid = lookup[gene_symbol]
    j = adata.var_names.get_loc(gid)
    col = adata.X[:, j]
    values = np.asarray(col.todense()).ravel() if sp.issparse(col) else np.asarray(col).ravel()
    df = pd.DataFrame({"g": adata.obs[groupby].astype(str).to_numpy(), "v": values})
    agg = df.groupby("g")["v"].agg(n="size", mean="mean", frac=lambda x: float((x > 0).mean()))
    agg = agg.sort_values("mean", ascending=False)
    return S.ExpressionResult(
        gene_symbol=gene_symbol,
        ensembl_id=gid,
        groupby=groupby,
        rows=[
            S.ExpressionRow(
                group=str(g),
                n_cells=int(r.n),
                mean_log_expression=float(r["mean"]),
                fraction_expressing=float(r.frac),
            )
            for g, r in agg.iterrows()
        ],
    )


def _symbol_lookup(adata: ad.AnnData) -> dict[str, str]:
    """Gene symbol -> Ensembl id (first occurrence)."""
    out: dict[str, str] = {}
    for gid, sym in zip(adata.var_names, adata.var["gene_symbol"]):
        out.setdefault(str(sym), str(gid))
    return out
