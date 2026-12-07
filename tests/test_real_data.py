"""Tests on the real dataset (pytest -m slow). Skipped if it is not downloaded."""

import pytest

from single_cell_omics_mcp.config import KIDNEY, dataset_path
from single_cell_omics_mcp.server.session import AnalysisSession

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(not dataset_path().exists(), reason="dataset not downloaded"),
]


def test_dataset_card():
    s = AnalysisSession()
    summary = s.load_dataset()  # also verifies the SHA-256
    assert summary.n_cells == KIDNEY.n_cells
    assert summary.n_donors == KIDNEY.n_donors
    assert summary.cells_per_label["podocyte"] == 16


def test_pipeline_reproducible():
    labels = []
    for _ in range(2):
        s = AnalysisSession()
        s.load_dataset()
        s.run_qc()
        s.cluster_cells()
        labels.append(s.adata.obs["leiden"].astype(str).to_numpy())
    assert (labels[0] == labels[1]).all()
