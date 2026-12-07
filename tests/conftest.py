"""Synthetic count matrix with four planted cell types, three donors and ten low-quality cells."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from single_cell_omics_mcp.server.session import AnalysisSession

CELL_TYPES = ["alpha cell", "beta cell", "gamma cell", "delta cell"]
N_PER_TYPE = 90
N_GENES = 300
N_MARKERS = 5
N_MT = 5
N_BAD_EMPTY = 5  # almost no counts
N_BAD_MT = 5  # mostly mitochondrial counts


def marker_symbols(type_index: int) -> list[str]:
    return [f"MARK{type_index}_{j}" for j in range(N_MARKERS)]


FIXTURE_PANEL = {ct: marker_symbols(i) for i, ct in enumerate(CELL_TYPES)}


def make_counts(seed: int = 0) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    n_good = N_PER_TYPE * len(CELL_TYPES)
    symbols = [f"GENE{j}" for j in range(N_GENES)]
    for i in range(len(CELL_TYPES)):
        for j, name in enumerate(marker_symbols(i)):
            symbols[i * N_MARKERS + j] = name
    for j in range(N_MT):
        symbols[N_GENES - 1 - j] = f"MT-G{j}"
    mt_cols = np.arange(N_GENES - N_MT, N_GENES)

    base = rng.gamma(2.0, 1.0, size=N_GENES)  # background mean per gene
    base[: len(CELL_TYPES) * N_MARKERS] = 0.05  # markers are silent by default
    base[mt_cols] = 1.0
    labels = np.repeat(CELL_TYPES, N_PER_TYPE)
    means = np.tile(base, (n_good, 1))
    for i in range(len(CELL_TYPES)):
        rows = slice(i * N_PER_TYPE, (i + 1) * N_PER_TYPE)
        means[rows, i * N_MARKERS : (i + 1) * N_MARKERS] = 25.0
    depth = rng.uniform(0.7, 1.4, size=(n_good, 1))  # cells differ in sequencing depth
    good = rng.poisson(means * depth)

    empty = rng.poisson(0.02, size=(N_BAD_EMPTY, N_GENES))
    broken = rng.poisson(base * 0.3, size=(N_BAD_MT, N_GENES))
    broken[:, mt_cols] = rng.poisson(400, size=(N_BAD_MT, N_MT))

    X = np.vstack([good, empty, broken]).astype(np.float32)
    n = X.shape[0]
    obs = pd.DataFrame(
        {
            "cell_type": pd.Categorical(list(labels) + ["unknown"] * (N_BAD_EMPTY + N_BAD_MT)),
            "donor_id": pd.Categorical([f"D{i % 3}" for i in range(n)]),
        },
        index=[f"cell{i}" for i in range(n)],
    )
    var = pd.DataFrame({"gene_symbol": symbols}, index=[f"ENSG{j:011d}" for j in range(N_GENES)])
    adata = ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=var)
    adata.layers["counts"] = adata.X.copy()
    return adata


@pytest.fixture
def counts() -> ad.AnnData:
    return make_counts()


def fake_embedder(adata: ad.AnnData) -> dict:
    """Noisy copy of the PCA in place of Geneformer."""
    rng = np.random.default_rng(0)
    pca = adata.obsm["X_pca"]
    adata.obsm["X_geneformer"] = pca + rng.normal(0, pca.std() * 3, size=pca.shape)
    return {"model": "fake", "n_dims": int(pca.shape[1])}


def make_session() -> AnalysisSession:
    return AnalysisSession(
        loader=make_counts,
        panel=FIXTURE_PANEL,
        doublets=False,
        target_cell_type=CELL_TYPES[0],
        embedder=fake_embedder,
    )


@pytest.fixture
def session() -> AnalysisSession:
    return make_session()


@pytest.fixture
def clustered(session) -> AnalysisSession:
    session.load_dataset()
    session.run_qc(min_genes=50, min_counts=100, max_pct_mt=40)
    session.cluster_cells(n_top_genes=100, n_pcs=10, resolution=0.3)
    return session
