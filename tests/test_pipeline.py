import numpy as np
import pandas as pd
import pytest

from single_cell_omics_mcp.analysis import pipeline as P

from .conftest import CELL_TYPES, FIXTURE_PANEL, N_BAD_EMPTY, N_BAD_MT, N_PER_TYPE, marker_symbols

N_GOOD = N_PER_TYPE * len(CELL_TYPES)


def run_to_clusters(a, resolution=0.3):
    P.quality_control(a, min_genes=50, min_counts=100, max_pct_mt=40)
    P.normalise(a)
    P.select_hvg(a, n_top_genes=100, flavor="seurat_v3", batch_key="donor_id")
    P.embed(a, n_pcs=10, compute_umap=False)
    return P.cluster(a, resolution=resolution)


def test_qc_filters(counts):
    res = P.quality_control(counts, min_genes=50, min_counts=100, max_pct_mt=40)
    assert res.n_cells_before == N_GOOD + N_BAD_EMPTY + N_BAD_MT
    assert res.n_cells_after == N_GOOD
    assert res.removed_low_genes == N_BAD_EMPTY
    assert res.removed_high_mt == N_BAD_MT
    assert "unknown" not in set(counts.obs["cell_type"].astype(str))


def test_qc_no_thresholds(counts):
    res = P.quality_control(counts, min_genes=0, min_counts=0, max_pct_mt=100, min_cells_per_gene=0)
    assert res.n_cells_after == res.n_cells_before
    assert res.n_genes_after == res.n_genes_before


def test_qc_gene_filter(counts):
    counts.X[:, 100] = 0  # silence one gene completely
    counts.X.eliminate_zeros()
    res = P.quality_control(counts, min_genes=0, min_counts=0, max_pct_mt=100)
    assert res.n_genes_after == res.n_genes_before - 1
    assert "GENE100" not in set(counts.var["gene_symbol"])


def test_qc_pct_mt(counts):
    P.quality_control(counts, min_genes=0, min_counts=0, max_pct_mt=100, min_cells_per_gene=0)
    mt = counts.var["gene_symbol"].str.startswith("MT-").to_numpy()
    X = counts.layers["counts"].toarray()
    expected = 100 * X[:, mt].sum(1) / X.sum(1)
    np.testing.assert_allclose(counts.obs["pct_counts_mt"], expected, rtol=1e-5)


def test_normalise_totals(counts):
    P.quality_control(counts, min_genes=50, min_counts=100, max_pct_mt=40)
    P.normalise(counts, target_sum=1e4)
    totals = np.expm1(counts.X.toarray()).sum(axis=1)
    np.testing.assert_allclose(totals, 1e4, rtol=1e-4)


def test_normalise_idempotent(counts):
    P.quality_control(counts, min_genes=50, min_counts=100, max_pct_mt=40)
    before = counts.layers["counts"].toarray().copy()
    P.normalise(counts)
    once = counts.X.toarray().copy()
    P.normalise(counts)
    np.testing.assert_allclose(counts.X.toarray(), once)
    np.testing.assert_array_equal(counts.layers["counts"].toarray(), before)


def test_hvg(counts):
    P.quality_control(counts, min_genes=50, min_counts=100, max_pct_mt=40)
    P.normalise(counts)
    res = P.select_hvg(counts, n_top_genes=40, flavor="seurat_v3", batch_key="donor_id")
    hv = set(counts.var.loc[counts.var["highly_variable"], "gene_symbol"])
    planted = {g for genes in FIXTURE_PANEL.values() for g in genes}
    assert planted <= hv
    assert res.n_top_genes == 40


def test_clustering(counts):
    res = run_to_clusters(counts)
    assert res.n_clusters == len(CELL_TYPES)
    table = pd.crosstab(counts.obs["leiden"], counts.obs["cell_type"].astype(str))
    assert (table.max(axis=1) == table.sum(axis=1)).all()  # every cluster is pure
    assert sum(s.n_cells for s in res.sizes) == N_GOOD


def test_clustering_reproducible(counts):
    other = counts.copy()
    run_to_clusters(counts)
    run_to_clusters(other)
    assert (counts.obs["leiden"].astype(str) == other.obs["leiden"].astype(str)).all()


def test_clustering_resolution(counts):
    other = counts.copy()
    low = run_to_clusters(counts, resolution=0.3)
    high = run_to_clusters(other, resolution=3.0)
    assert high.n_clusters >= low.n_clusters


def test_markers(counts):
    run_to_clusters(counts)
    res = P.find_markers(counts, n_genes=5)
    majority = pd.crosstab(counts.obs["leiden"], counts.obs["cell_type"].astype(str)).idxmax(axis=1)
    for cluster, cell_type in majority.items():
        found = {m.gene_symbol for m in res.markers if m.cluster == str(cluster)}
        assert found == set(marker_symbols(CELL_TYPES.index(cell_type)))
    assert all(m.log2_fold_change > 0 and m.pct_in > m.pct_out for m in res.markers)


def test_markers_subset(counts):
    run_to_clusters(counts)
    res = P.find_markers(counts, n_genes=3, clusters=["0"])
    assert {m.cluster for m in res.markers} == {"0"}
    assert len(res.markers) == 3


def test_annotation(counts):
    run_to_clusters(counts)
    res = P.annotate_clusters(counts, FIXTURE_PANEL)
    assert (
        counts.obs["marker_annotation"].astype(str) == counts.obs["cell_type"].astype(str)
    ).all()
    assert res.cells_per_label == {ct: N_PER_TYPE for ct in CELL_TYPES}
    assert res.markers_missing == {}


def test_annotation_missing_genes_and_unassigned(counts):
    run_to_clusters(counts)
    panel = {"alpha cell": [*marker_symbols(0), "NOT_A_GENE"], "beta cell": marker_symbols(1)}
    res = P.annotate_clusters(counts, panel, min_score=10.0)  # impossible threshold
    assert res.markers_missing == {"alpha cell": ["NOT_A_GENE"]}
    assert set(counts.obs["marker_annotation"].astype(str)) == {P.UNASSIGNED}


def test_annotation_too_few_labels(counts):
    run_to_clusters(counts)
    with pytest.raises(ValueError):
        P.annotate_clusters(counts, {"alpha cell": ["NOT_A_GENE"]})


def _toy(truth, pred):
    import anndata as ad

    obs = pd.DataFrame({"cell_type": truth, "pred": pred})
    obs.index = obs.index.astype(str)
    return ad.AnnData(X=np.zeros((len(truth), 1)), obs=obs)


def test_compare_perfect():
    a = _toy(["x", "x", "y", "y"], ["x", "x", "y", "y"])
    res = P.compare_annotations(a, "pred")
    assert res.accuracy == res.balanced_accuracy == res.macro_f1 == 1.0
    assert res.adjusted_rand_index == 1.0


def test_compare_imbalanced():
    # 8 cells of 'big', 2 of 'small'; the prediction says 'big' for everything.
    a = _toy(["big"] * 8 + ["small"] * 2, ["big"] * 10)
    res = P.compare_annotations(a, "pred")
    assert res.accuracy == pytest.approx(0.8)
    assert res.majority_class_accuracy == pytest.approx(0.8)
    assert res.balanced_accuracy == pytest.approx(0.5)  # recall 1.0 and 0.0
    # F1('big') = 2*0.8*1/(0.8+1) = 0.888..., F1('small') = 0
    assert res.macro_f1 == pytest.approx((2 * 0.8 / 1.8) / 2)
    by_label = {s.label: s for s in res.per_label}
    assert by_label["small"].recall == 0.0 and by_label["small"].support == 2


def test_compare_excludes_unknown():
    a = _toy(["x", "y", "unknown", "unknown"], ["x", "y", "x", "y"])
    res = P.compare_annotations(a, "pred")
    assert res.n_cells == 2 and res.accuracy == 1.0


def test_compare_no_shared_labels():
    a = _toy(["x", "x", "y", "y"], ["0", "0", "1", "1"])
    res = P.compare_annotations(a, "pred")
    assert res.accuracy is None and res.macro_f1 is None
    assert res.adjusted_rand_index == 1.0
    assert res.normalised_mutual_information == pytest.approx(1.0)


def test_gene_expression(counts):
    run_to_clusters(counts)
    res = P.gene_expression(counts, "MARK2_0", "cell_type")
    assert res.rows[0].group == CELL_TYPES[2]
    assert res.rows[0].fraction_expressing == 1.0
    assert res.rows[0].mean_log_expression > 5 * res.rows[1].mean_log_expression


def test_gene_expression_unknown_gene(counts):
    run_to_clusters(counts)
    with pytest.raises(KeyError):
        P.gene_expression(counts, "NOPE", "cell_type")
