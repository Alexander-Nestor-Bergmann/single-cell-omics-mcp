import dataclasses

import anndata as ad
import numpy as np
import pytest

from single_cell_omics_mcp import data
from single_cell_omics_mcp.config import KIDNEY


def write_cellxgene_style(counts, path):
    """Write a file laid out like a CELLxGENE h5ad (counts in .raw)."""
    full = ad.AnnData(
        X=counts.X.copy(),
        obs=counts.obs.copy(),
        var=counts.var.rename(columns={"gene_symbol": "feature_name"}),
    )
    full.var["feature_type"] = "protein_coding"
    full.var["feature_length"] = 1000
    full.obs["authors_cluster"] = "7"
    full.obs["sex"] = "female"
    full.raw = full.copy()
    full.X = full.X.log1p()  # what the authors would have left in X
    full.write_h5ad(path)


def test_load_counts(counts, tmp_path):
    path = tmp_path / "toy.h5ad"
    write_cellxgene_style(counts, path)
    loaded = data.load_counts(path, KIDNEY)
    np.testing.assert_array_equal(loaded.X.toarray(), counts.X.toarray())
    np.testing.assert_array_equal(loaded.layers["counts"].toarray(), counts.X.toarray())
    assert "authors_cluster" not in loaded.obs
    assert {"donor_id", "cell_type", "sex"} <= set(loaded.obs.columns)
    assert loaded.var["gene_symbol"].tolist() == counts.var["gene_symbol"].tolist()
    assert loaded.uns["dataset"]["dataset_version_id"] == KIDNEY.dataset_version_id


def test_load_counts_non_integer(counts, tmp_path):
    counts.X = counts.X * 0.5
    path = tmp_path / "toy.h5ad"
    write_cellxgene_style(counts, path)
    with pytest.raises(ValueError, match="integer"):
        data.load_counts(path, KIDNEY)


def test_checksum(tmp_path):
    path = tmp_path / "file.h5ad"
    path.write_bytes(b"hello")
    good = dataclasses.replace(KIDNEY, sha256=data.sha256_of(path))
    assert data.download_dataset(good, path) == path
    bad = dataclasses.replace(KIDNEY, sha256="0" * 64)
    with pytest.raises(ValueError, match="Checksum mismatch"):
        data.download_dataset(bad, path)
