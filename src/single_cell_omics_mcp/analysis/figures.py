"""Figures written to results/."""

from __future__ import annotations

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .. import schemas as S
from .sexdiff import pseudobulk

COLOURS = {"female": "#b2452f", "male": "#2f6db2", "ambiguous": "#777777"}


def plot_sex_check(check: S.DonorSexCheck, path: Path) -> None:
    """XIST against Y-linked expression per donor, coloured by recorded sex."""
    fig, ax = plt.subplots(figsize=(6, 5))
    for d in check.donors:
        ax.scatter(
            d.xist_cpm + 1,
            d.y_cpm + 1,
            s=70,
            color=COLOURS[d.recorded],
            edgecolor="black" if not d.agrees else "none",
            linewidth=2,
            zorder=3 if d.agrees else 5,
        )
        if not d.agrees:
            ax.annotate(
                d.donor,
                (d.xist_cpm + 1, d.y_cpm + 1),
                textcoords="offset points",
                xytext=(8, 6),
                fontsize=9,
            )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("XIST, counts per million + 1")
    ax.set_ylabel("Y-chromosome genes, counts per million + 1")
    ax.set_title("Recorded sex against sex-chromosome expression, per donor")
    handles = [
        plt.Line2D([], [], marker="o", ls="", color=COLOURS[s], label=f"recorded {s}")
        for s in ("female", "male")
    ]
    handles.append(
        plt.Line2D(
            [],
            [],
            marker="o",
            ls="",
            markerfacecolor="white",
            markeredgecolor="black",
            markeredgewidth=2,
            label="contradicts its data",
        )
    )
    ax.legend(handles=handles, frameon=False, loc="center")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_top_genes(adata, result: S.SexDifferenceResult, path: Path, n: int = 8) -> None:
    """Per-donor expression of the top autosomal genes."""
    genes = result.top_autosomal[:n]
    if not genes:
        return
    mask = adata.obs[result.cell_key].to_numpy().astype(bool)
    counts, meta = pseudobulk(adata, mask, covariates=(result.group, "sample_type"))
    cpm = np.log2(counts.div(counts.sum(axis=1), axis=0) * 1e6 + 1)
    rng = np.random.default_rng(0)
    cols = 4
    rows = int(np.ceil(len(genes) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(3.1 * cols, 3.0 * rows), squeeze=False)
    for ax, g in zip(axes.ravel(), genes):
        for x, sex in enumerate(("female", "male")):
            for stype, marker in (("Total", "o"), ("CD45", "^")):
                sel = meta[result.group] == sex
                if "sample_type" in meta:
                    sel &= meta["sample_type"] == stype
                elif stype == "CD45":
                    continue
                y = cpm.loc[sel, g.ensembl_id]
                ax.scatter(
                    x + rng.uniform(-0.12, 0.12, len(y)),
                    y,
                    color=COLOURS[sex],
                    marker=marker,
                    s=36,
                    alpha=0.85,
                )
        ax.set_xticks([0, 1], ["female", "male"])
        ax.set_xlim(-0.5, 1.5)
        ax.set_title(f"{g.gene_symbol}  (log2FC {g.log2_fold_change:+.1f})", fontsize=10)
        ax.set_ylabel("log2(CPM + 1)")
    for ax in axes.ravel()[len(genes) :]:
        ax.axis("off")
    fig.suptitle(
        "Top autosomal genes, proximal tubule, one point per donor "
        "(circle: total kidney sample, triangle: CD45-enriched sample)",
        fontsize=10,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_calibration(result: S.SexDifferenceResult, path: Path) -> None:
    """Hits with true and permuted labels, donor-level and cell-level."""
    n_auto = result.significant_by_chromosome.get("autosome", 0)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    null = result.permutation_autosomal_hits
    if null:
        axes[0].hist(null, bins=range(max(max(null), n_auto) + 3), color="#999999")
        axes[0].axvline(n_auto, color="black", lw=2)
        axes[0].text(
            n_auto,
            axes[0].get_ylim()[1] * 0.9,
            f" true labels: {n_auto}",
            ha="right" if n_auto > max(null) else "left",
        )
    axes[0].set_title(f"Donor-level test: autosomal hits in {len(null)} label shuffles")
    axes[0].set_xlabel("autosomal genes with adjusted p < 0.05")
    axes[0].set_ylabel("number of shuffles")
    shuffled = result.cell_level_hits_shuffled
    if result.cell_level_hits is not None:
        names = ["true labels"] + [f"shuffle {i + 1}" for i in range(len(shuffled))]
        values = [result.cell_level_hits, *shuffled]
        axes[1].bar(names, values, color=["black"] + ["#999999"] * len(shuffled))
        axes[1].tick_params(axis="x", rotation=30)
    axes[1].set_title("Cell-level test (wrong unit): genes called significant")
    axes[1].set_ylabel(f"genes with adjusted p < 0.05 (of {result.n_genes_tested})")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_umap(adata, path: Path) -> None:
    import scanpy as sc

    keys = [k for k in ("cell_type", "marker_annotation", "sample_type") if k in adata.obs]
    fig, axes = plt.subplots(1, len(keys), figsize=(11 * len(keys), 7), squeeze=False)
    titles = {
        "cell_type": "Authors' labels",
        "marker_annotation": "Marker-based annotation",
        "sample_type": "Sample type",
    }
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for ax, key in zip(axes.ravel(), keys):
            sc.pl.umap(adata, color=key, ax=ax, show=False, title=titles[key], legend_fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def spearman(a: pd.Series, b: pd.Series) -> float:
    joined = pd.concat([a, b], axis=1).dropna()
    return float(joined.iloc[:, 0].rank().corr(joined.iloc[:, 1].rank()))
