"""Comparison of cell embeddings by kNN label transfer between donors."""

from __future__ import annotations

import anndata as ad
import numpy as np
from sklearn import metrics
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.neighbors import KNeighborsClassifier

from .. import schemas as S
from ..config import DEFAULTS, UNLABELLED


def knn_label_transfer(
    X: np.ndarray, labels: np.ndarray, groups: np.ndarray, k: int = 15, n_folds: int = 5
) -> tuple[np.ndarray, list[float]]:
    """Held-out-donor predictions for every cell, and macro-F1 per fold."""
    pred = np.empty(len(labels), dtype=object)
    fold_f1 = []
    n_folds = min(n_folds, len(set(groups)))
    for train, test in GroupKFold(n_splits=n_folds).split(X, labels, groups):
        clf = KNeighborsClassifier(n_neighbors=min(k, len(train)), metric="cosine")
        clf.fit(X[train], labels[train])
        pred[test] = clf.predict(X[test])
        fold_f1.append(
            float(
                metrics.f1_score(
                    labels[test],
                    pred[test],
                    average="macro",
                    labels=sorted(set(labels[test])),
                    zero_division=0,
                )
            )
        )
    return pred, fold_f1


def donor_knn_accuracy(X: np.ndarray, donors: np.ndarray, k: int = 15, seed: int = 0) -> float:
    """Cross-validated accuracy of predicting a cell's donor from its neighbours."""
    n_splits = 5
    if np.unique(donors, return_counts=True)[1].min() < n_splits:
        return float("nan")
    pred = np.empty(len(donors), dtype=object)
    cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for train, test in cv.split(X, donors):
        clf = KNeighborsClassifier(n_neighbors=min(k, len(train)), metric="cosine")
        pred[test] = clf.fit(X[train], donors[train]).predict(X[test])
    return float(metrics.accuracy_score(donors, pred))


def compare_embeddings(
    adata: ad.AnnData,
    embeddings: dict[str, str],
    label_key: str = "cell_type",
    donor_key: str = "donor_id",
    k: int = 15,
    n_folds: int = 5,
    foundation_model: dict | None = None,
    seed: int = DEFAULTS.seed,
) -> S.EmbeddingComparison:
    """Score each embedding (display name -> key in ``adata.obsm``)."""
    keep = (adata.obs[label_key].astype(str) != UNLABELLED).to_numpy()
    labels = adata.obs[label_key].astype(str).to_numpy()[keep]
    donors = adata.obs[donor_key].astype(str).to_numpy()[keep]
    label_set = sorted(set(labels))

    scores = []
    for name, key in embeddings.items():
        X = np.asarray(adata.obsm[key], dtype=np.float32)[keep]
        pred, fold_f1 = knn_label_transfer(X, labels, donors, k=k, n_folds=n_folds)
        scores.append(
            S.EmbeddingScore(
                embedding=name,
                n_dims=int(X.shape[1]),
                accuracy=float(metrics.accuracy_score(labels, pred)),
                balanced_accuracy=float(metrics.balanced_accuracy_score(labels, pred)),
                macro_f1=float(
                    metrics.f1_score(
                        labels, pred, average="macro", labels=label_set, zero_division=0
                    )
                ),
                macro_f1_sd=float(np.std(fold_f1)),
                donor_knn_accuracy=donor_knn_accuracy(X, donors, k=k, seed=seed),
            )
        )
    _values, counts = np.unique(labels, return_counts=True)
    return S.EmbeddingComparison(
        task=f"{k}-nearest-neighbour label transfer to held-out donors ({label_key})",
        n_cells=int(keep.sum()),
        n_folds=min(n_folds, len(set(donors))),
        k=k,
        majority_class_accuracy=float(counts.max() / counts.sum()),
        scores=scores,
        foundation_model=foundation_model or {},
        note=(
            "Every cell is predicted once, by donors other than its own. accuracy, "
            "balanced_accuracy and macro_f1 are computed on those pooled predictions; "
            "macro_f1_sd is the spread of macro-F1 over the donor folds. The PCA was fitted "
            "on this dataset (without labels); the foundation model is used as pretrained, with no training on it."
        ),
    )
