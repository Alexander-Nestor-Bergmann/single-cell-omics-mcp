"""Donor sex check and donor-level (pseudobulk) differential expression between sexes."""

from __future__ import annotations

import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from .. import schemas as S
from ..config import DEFAULTS
from ..data import gene_chromosomes

ALPHA = 0.05  # FDR threshold
MIN_COUNT = 10  # minimum counts per donor for a gene to count as expressed
MIN_CELLS_PER_DONOR = 50
XIST_PRESENT_CPM, Y_PRESENT_CPM = 10.0, 50.0


def chromosome_class(chromosome: str | float) -> str:
    """'X', 'Y', 'autosome', 'mitochondrial' or 'unknown'."""
    return {"chrX": "X", "chrY": "Y", "chrM": "mitochondrial"}.get(
        chromosome, "autosome" if isinstance(chromosome, str) else "unknown"
    )


def annotate_chromosomes(adata: ad.AnnData, chromosomes: pd.Series | None = None) -> None:
    if "chromosome" not in adata.var:
        chromosomes = gene_chromosomes() if chromosomes is None else chromosomes
        adata.var["chromosome"] = chromosomes.reindex(adata.var_names).to_numpy()


def _sum_by_group(matrix: sp.spmatrix, groups: pd.Series) -> pd.DataFrame:
    """Sum rows of ``matrix`` within each group. Returns groups x columns."""
    cats = pd.Categorical(groups.astype(str))
    indicator = sp.csr_matrix(
        (np.ones(len(cats)), (cats.codes, np.arange(len(cats)))),
        shape=(len(cats.categories), len(cats)),
    )
    return pd.DataFrame(np.asarray((indicator @ matrix).todense()), index=cats.categories)


def check_donor_sex(
    adata: ad.AnnData,
    donor_key: str = "donor_id",
    recorded_key: str = "sex",
    chromosomes: pd.Series | None = None,
) -> S.DonorSexCheck:
    """Infer donor sex from XIST and Y-linked counts and compare with the recorded sex."""
    annotate_chromosomes(adata, chromosomes)
    counts = adata.layers["counts"]
    sums = _sum_by_group(counts, adata.obs[donor_key])
    total = sums.sum(axis=1)
    is_y = (adata.var["chromosome"] == "chrY").to_numpy()
    is_xist = (adata.var["gene_symbol"] == "XIST").to_numpy()
    y_cpm = sums.loc[:, is_y].sum(axis=1) / total * 1e6
    xist_cpm = sums.loc[:, is_xist].sum(axis=1) / total * 1e6

    obs = adata.obs
    rows, inferred = [], {}
    for donor in sums.index:
        has_y, has_xist = y_cpm[donor] >= Y_PRESENT_CPM, xist_cpm[donor] >= XIST_PRESENT_CPM
        call = (
            "male"
            if has_y and not has_xist
            else "female"
            if has_xist and not has_y
            else "ambiguous"
        )
        inferred[donor] = call
        of_donor = obs[donor_key].astype(str) == donor
        recorded = str(obs.loc[of_donor, recorded_key].iloc[0])
        authors = str(obs.loc[of_donor, "authors_sex"].iloc[0]) if "authors_sex" in obs else None
        rows.append(
            S.DonorSex(
                donor=donor,
                n_cells=int(of_donor.sum()),
                recorded=recorded,
                authors=authors,
                inferred=call,
                xist_cpm=float(xist_cpm[donor]),
                y_cpm=float(y_cpm[donor]),
                agrees=recorded == call,
            )
        )
    adata.obs["sex_inferred"] = pd.Categorical(obs[donor_key].astype(str).map(inferred))
    return S.DonorSexCheck(
        donors=rows,
        n_y_genes=int(is_y.sum()),
        mismatched=[r.donor for r in rows if not r.agrees],
        note=(
            "recorded = the standardised 'sex' column of the file; authors = the grouping "
            "the dataset's authors used; inferred = from XIST and Y-chromosome counts."
        ),
    )


def flag_cell_type(
    adata: ad.AnnData,
    marker_symbols: list[str],
    groupby: str = "leiden",
    key_added: str = "is_proximal_tubule",
    seed: int = DEFAULTS.seed,
) -> S.CellTypeFlag:
    """Flag clusters whose mean marker score is above zero."""
    symbols = adata.var["gene_symbol"]
    ids = [g for g in adata.var_names if symbols[g] in set(marker_symbols)]
    if not ids:
        raise ValueError("None of the marker genes is in the data.")
    sc.tl.score_genes(adata, ids, score_name="_score", random_state=seed, use_raw=False)
    score = adata.obs.pop("_score")
    groups = adata.obs[groupby].astype(str)
    per_cluster = score.groupby(groups.to_numpy()).mean()
    flagged = per_cluster > 0
    adata.obs[key_added] = groups.map(flagged).to_numpy().astype(bool)
    sizes = groups.value_counts()
    return S.CellTypeFlag(
        key=key_added,
        markers=[str(symbols[g]) for g in ids],
        clusters=[
            S.ClusterFlag(
                cluster=str(c), n_cells=int(sizes[c]), score=float(v), flagged=bool(flagged[c])
            )
            for c, v in per_cluster.sort_values().items()
        ],
        n_cells_flagged=int(adata.obs[key_added].sum()),
    )


def pseudobulk(
    adata: ad.AnnData,
    cell_mask: np.ndarray,
    donor_key: str = "donor_id",
    covariates: tuple[str, ...] = ("sex_inferred", "sample_type"),
    min_cells: int = MIN_CELLS_PER_DONOR,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum raw counts per donor over the selected cells. Returns (counts, metadata)."""
    sub = adata[np.asarray(cell_mask, dtype=bool)]
    counts = _sum_by_group(sub.layers["counts"], sub.obs[donor_key])
    counts.columns = sub.var_names
    counts = counts.round().astype(int)
    grouped = sub.obs.groupby(sub.obs[donor_key].astype(str), observed=True)
    meta = pd.DataFrame({"n_cells": grouped.size()})
    for col in covariates:
        if col in sub.obs:
            meta[col] = grouped[col].first().astype(str)
    meta = meta.loc[counts.index]
    keep = meta["n_cells"] >= min_cells
    return counts.loc[keep], meta.loc[keep]


def min_donors_expressing(groups: pd.Series) -> int:
    """Half the size of the smaller group, at least 2, so that single-sex genes pass."""
    return max(2, int(groups.value_counts().min()) // 2)


def expressed_genes(counts: pd.DataFrame, min_donors: int, min_count: int = MIN_COUNT) -> pd.Index:
    """Genes with at least ``min_count`` counts in at least ``min_donors`` donors."""
    return counts.columns[(counts >= min_count).sum(axis=0) >= min(min_donors, len(counts))]


def deseq(
    counts: pd.DataFrame,
    meta: pd.DataFrame,
    group: str = "sex_inferred",
    covariate: str | None = "sample_type",
) -> pd.DataFrame:
    """DESeq2 Wald test, male against female, with an optional covariate."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    design = (
        f"~{covariate} + {group}" if covariate and meta[covariate].nunique() > 1 else f"~{group}"
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dds = DeseqDataSet(counts=counts, metadata=meta, design=design, quiet=True)
        dds.deseq2()
        stats = DeseqStats(dds, contrast=[group, "male", "female"], alpha=ALPHA, quiet=True)
        stats.summary()
    out = stats.results_df.rename(
        columns={
            "baseMean": "base_mean",
            "log2FoldChange": "log2_fold_change",
            "pvalue": "p_value",
            "padj": "p_adj",
        }
    )[["base_mean", "log2_fold_change", "p_value", "p_adj"]]
    out.attrs["design"] = design
    return out


def permuted_labels(
    meta: pd.DataFrame, group: str, strata: str | None, rng: np.random.Generator
) -> pd.Series:
    """Permute group labels within strata, excluding the true labelling and its mirror."""
    truth = meta[group].to_numpy()
    flipped = np.where(truth == "male", "female", "male")
    for _ in range(1000):
        out = meta[group].copy()
        blocks = (
            [meta.index]
            if not strata or strata not in meta
            else [idx for _, idx in meta.groupby(strata).groups.items()]
        )
        for idx in blocks:
            out.loc[idx] = rng.permutation(out.loc[idx].to_numpy())
        if not (out.to_numpy() == truth).all() and not (out.to_numpy() == flipped).all():
            return out
    raise RuntimeError("Could not find a labelling different from the true one.")


def permutation_null(
    counts: pd.DataFrame,
    meta: pd.DataFrame,
    autosomal: pd.Index,
    n_permutations: int,
    group: str = "sex_inferred",
    covariate: str | None = "sample_type",
    seed: int = DEFAULTS.seed,
) -> list[int]:
    """Number of significant autosomal genes in each label permutation."""
    rng = np.random.default_rng(seed)
    hits = []
    for _ in range(n_permutations):
        shuffled = meta.copy()
        shuffled[group] = permuted_labels(meta, group, covariate, rng)
        res = deseq(counts, shuffled, group, covariate)
        hits.append(int((res.loc[res.index.intersection(autosomal), "p_adj"] < ALPHA).sum()))
    return hits


def cell_level_test(
    adata: ad.AnnData,
    cell_mask: np.ndarray,
    genes: pd.Index,
    donor_sex: pd.Series,
    donor_key: str = "donor_id",
) -> int:
    """Number of genes significant in a cell-level Wilcoxon test."""
    sub = adata[np.asarray(cell_mask, dtype=bool), genes].copy()
    labels = sub.obs[donor_key].astype(str).map(donor_sex)
    sub = sub[labels.notna().to_numpy()].copy()
    sub.obs["_group"] = pd.Categorical(labels.dropna().to_numpy())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sc.tl.rank_genes_groups(
            sub, "_group", groups=["male"], reference="female", method="wilcoxon", use_raw=False
        )
    return int((sc.get.rank_genes_groups_df(sub, "male")["pvals_adj"] < ALPHA).sum())


def sex_differences(
    adata: ad.AnnData,
    cell_key: str = "is_proximal_tubule",
    group: str = "sex_inferred",
    covariate: str | None = "sample_type",
    n_permutations: int = 0,
    n_cell_level_permutations: int = 0,
    seed: int = DEFAULTS.seed,
) -> tuple[S.SexDifferenceResult, pd.DataFrame]:
    """Donor-level comparison with permutation and cell-level checks. Returns (summary, gene table)."""
    annotate_chromosomes(adata)
    mask = adata.obs[cell_key].to_numpy().astype(bool)
    counts, meta = pseudobulk(adata, mask, covariates=tuple(c for c in (group, covariate) if c))
    usable = meta[group].isin(["male", "female"])
    counts, meta = counts.loc[usable], meta.loc[usable]
    counts = counts[expressed_genes(counts, min_donors_expressing(meta[group]))]

    table = deseq(counts, meta, group, covariate)
    design = table.attrs["design"]
    table["gene_symbol"] = adata.var["gene_symbol"].reindex(table.index)
    table["chromosome"] = adata.var["chromosome"].reindex(table.index)
    table["chromosome_class"] = table["chromosome"].map(chromosome_class)
    table["significant"] = table["p_adj"] < ALPHA

    # per-stratum fold changes, to check direction of effect
    if covariate and meta[covariate].nunique() > 1:
        for level, idx in meta.groupby(covariate).groups.items():
            if meta.loc[idx, group].value_counts().min() >= 2:
                part = deseq(counts.loc[idx], meta.loc[idx], group, None)
                table[f"log2_fold_change_{level}"] = part["log2_fold_change"]
    strata_cols = [c for c in table.columns if c.startswith("log2_fold_change_")]

    table = table.sort_values("p_adj")
    sig = table[table["significant"]]
    autosomal = table.index[table["chromosome_class"] == "autosome"]
    sig_auto = sig[sig["chromosome_class"] == "autosome"]
    same_direction = None
    if len(strata_cols) == 2 and len(sig_auto):
        signs = np.sign(sig_auto[strata_cols])
        same_direction = float((signs.iloc[:, 0] == signs.iloc[:, 1]).mean())

    null_hits = (
        permutation_null(counts, meta, autosomal, n_permutations, group, covariate, seed)
        if n_permutations
        else []
    )
    donor_sex = meta[group]
    cell_hits = (
        cell_level_test(adata, mask, counts.columns, donor_sex)
        if n_cell_level_permutations
        else None
    )
    rng = np.random.default_rng(seed)
    cell_null = [
        cell_level_test(adata, mask, counts.columns, permuted_labels(meta, group, covariate, rng))
        for _ in range(n_cell_level_permutations)
    ]

    def genes(frame: pd.DataFrame) -> list[S.DEGene]:
        return [
            S.DEGene(
                gene_symbol=str(r.gene_symbol),
                ensembl_id=str(i),
                chromosome=str(r.chromosome),
                base_mean=float(r.base_mean),
                log2_fold_change=float(r.log2_fold_change),
                p_adj=float(r.p_adj),
            )
            for i, r in frame.iterrows()
        ]

    by_class = sig["chromosome_class"].value_counts()
    tested_by_class = table["chromosome_class"].value_counts()
    summary = S.SexDifferenceResult(
        question=(
            "Which genes differ between male and female donors in proximal tubule "
            "cells, with donors as the unit of replication?"
        ),
        cell_key=cell_key,
        group=group,
        design=design,
        n_cells=int(meta["n_cells"].sum()),
        donors_per_group={str(k): int(v) for k, v in meta[group].value_counts().items()},
        donors_per_stratum=(
            {f"{a}/{b}": int(n) for (a, b), n in meta.groupby([covariate, group]).size().items()}
            if covariate
            else {}
        ),
        min_cells_per_donor=int(meta["n_cells"].min()),
        n_genes_tested=len(table),
        tested_by_chromosome={str(k): int(v) for k, v in tested_by_class.items()},
        n_significant=len(sig),
        significant_by_chromosome={str(k): int(v) for k, v in by_class.items()},
        n_significant_large=int((sig["log2_fold_change"].abs() > 1).sum()),
        y_genes_tested=int(tested_by_class.get("Y", 0)),
        y_genes_significant=int(by_class.get("Y", 0)),
        xist_log2_fold_change=(
            float(table.loc[table["gene_symbol"] == "XIST", "log2_fold_change"].iloc[0])
            if (table["gene_symbol"] == "XIST").any()
            else None
        ),
        autosomal_same_direction_in_both_strata=same_direction,
        top_autosomal=genes(sig_auto.head(15)),
        top_sex_chromosome=genes(sig[sig["chromosome_class"].isin(["X", "Y"])].head(30)),
        permutation_autosomal_hits=null_hits,
        cell_level_hits=cell_hits,
        cell_level_hits_shuffled=cell_null,
        alpha=ALPHA,
        note=(
            "log2_fold_change > 0 means higher in males. A gene is 'significant' at "
            f"Benjamini-Hochberg adjusted p < {ALPHA}. permutation_autosomal_hits: number "
            "of autosomal genes significant when sex is shuffled between donors (one "
            "number per shuffle). cell_level_hits: the same comparison with a "
            "cell-level Wilcoxon test."
        ),
    )
    return summary, table
