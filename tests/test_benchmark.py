import numpy as np
import pytest

from single_cell_omics_mcp.analysis import benchmark as B


def blobs(n_per=40, seed=0):
    rng = np.random.default_rng(seed)
    centres = np.array([[5, 0, 0], [0, 5, 0], [0, 0, 5]], dtype=float)
    X = np.vstack([c + rng.normal(0, 0.3, size=(n_per, 3)) for c in centres])
    labels = np.repeat(["a", "b", "c"], n_per)
    donors = np.tile(["d0", "d1", "d2", "d3"], len(labels) // 4)
    return X, labels, donors


def test_label_transfer_separable():
    X, labels, donors = blobs()
    pred, fold_f1 = B.knn_label_transfer(X, labels, donors, k=5, n_folds=4)
    assert (pred == labels).all()
    assert fold_f1 == [1.0] * 4


def test_label_transfer_donor_only_embedding():
    _X, labels, donors = blobs()
    donor_only = np.eye(4)[[int(d[1]) for d in donors]] + 1e-3
    pred, _ = B.knn_label_transfer(donor_only, labels, donors, k=5, n_folds=4)
    assert (pred == labels).mean() < 0.5
    assert B.donor_knn_accuracy(donor_only, donors, k=5) == 1.0


def test_no_donor_leakage():
    # label = donor, so any leakage of same-donor cells would give accuracy > 0
    _X, _, donors = blobs()
    donor_onehot = np.eye(4)[[int(d[1]) for d in donors]] + 1e-3
    pred, _ = B.knn_label_transfer(donor_onehot, donors.copy(), donors, k=5, n_folds=4)
    assert (pred == donors).mean() == 0.0


def test_compare_embeddings(clustered):
    a = clustered.adata
    rng = np.random.default_rng(1)
    a.obsm["X_noise"] = rng.normal(size=(a.n_obs, 10))
    res = B.compare_embeddings(a, {"pca": "X_pca", "noise": "X_noise"}, n_folds=3)
    by = {s.embedding: s for s in res.scores}
    assert by["pca"].macro_f1 == pytest.approx(1.0)
    assert by["noise"].macro_f1 < 0.5
    assert res.majority_class_accuracy == pytest.approx(0.25)
    assert res.n_folds == 3 and res.n_cells == a.n_obs
