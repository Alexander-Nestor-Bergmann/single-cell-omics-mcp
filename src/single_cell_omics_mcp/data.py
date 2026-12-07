"""Dataset download, checksum verification and loading."""

from __future__ import annotations

import hashlib
import urllib.request
from importlib import resources
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .config import KIDNEY, DatasetCard, dataset_path

# obs columns kept; the authors' analysis outputs are dropped
OBS_KEEP = ["donor_id", "sex", "development_stage", "cell_type", "author_cell_type"]

# Author columns: Group -> sample_type ("Total" or "CD45"), Male -> authors_sex
AUTHOR_COLUMNS = {"Group": "sample_type", "Male": "authors_sex"}


def sha256_of(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while block := f.read(chunk):
            h.update(block)
    return h.hexdigest()


def download_dataset(card: DatasetCard = KIDNEY, dest: Path | None = None) -> Path:
    """Download the .h5ad file if missing and verify its SHA-256."""
    dest = dest or dataset_path(card)
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".part")
        urllib.request.urlretrieve(card.url, tmp)
        tmp.rename(dest)
    digest = sha256_of(dest)
    if digest != card.sha256:
        raise ValueError(
            f"Checksum mismatch for {dest.name}: expected {card.sha256}, got {digest}. "
            "Delete the file and download it again."
        )
    return dest


def load_counts(path: Path | None = None, card: DatasetCard = KIDNEY) -> ad.AnnData:
    """Load raw counts from ``.raw`` into a new AnnData, keeping donor and label columns."""
    path = path or dataset_path(card)
    full = ad.read_h5ad(path)
    source = full.raw.to_adata() if full.raw is not None else full
    counts = sp.csr_matrix(source.X, dtype=np.float32)
    if not _is_integer_valued(counts):
        raise ValueError("Expected integer counts but found non-integer values.")

    var = source.var[["feature_name", "feature_type", "feature_length"]].copy()
    var = var.rename(columns={"feature_name": "gene_symbol"})
    var["gene_symbol"] = var["gene_symbol"].astype(str)
    var.index = var.index.astype(str)
    var.index.name = "ensembl_id"

    obs = full.obs[[c for c in OBS_KEEP if c in full.obs.columns]].copy()
    if "Group" in full.obs:
        obs["sample_type"] = full.obs["Group"].astype(str).astype("category")
    if "Male" in full.obs:
        # values are 'Female' or 'Male1', 'MaleCD2', ...
        is_female = full.obs["Male"].astype(str).str.startswith("Female")
        obs["authors_sex"] = is_female.map({True: "female", False: "male"}).astype("category")
    adata = ad.AnnData(X=counts, obs=obs, var=var)
    adata.layers["counts"] = adata.X.copy()
    adata.uns["dataset"] = card.as_dict()
    return adata


def gene_chromosomes() -> pd.Series:
    """Ensembl gene id -> chromosome, from GENCODE v44."""
    path = resources.files("single_cell_omics_mcp") / "resources" / "gene_chromosome.tsv.gz"
    with resources.as_file(path) as f:
        table = pd.read_csv(f, sep="\t", header=None, names=["ensembl_id", "chromosome"])
    return table.drop_duplicates("ensembl_id").set_index("ensembl_id")["chromosome"]


def _is_integer_valued(m: sp.csr_matrix, sample: int = 100_000) -> bool:
    values = m.data[:sample]
    return bool(np.allclose(values, np.round(values)))
