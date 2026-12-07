"""Synthetic data: 8 donors (4 male, 4 female), Y genes and XIST, 5 planted sex-DE genes, 40 genes with
donor-level noise, and two donors with swapped recorded sex.
"""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from single_cell_omics_mcp.analysis import pipeline as P
from single_cell_omics_mcp.analysis import sexdiff as X

DONORS = [f"D{i}" for i in range(8)]
TRUE_SEX = dict(zip(DONORS, ["male", "female"] * 4))
RECORDED = {**TRUE_SEX, "D0": "female", "D1": "male"}  # D0 and D1 swapped
SAMPLE_TYPE = dict(zip(DONORS, ["Total"] * 4 + ["CD45"] * 4))
N_PER_DONOR_TYPE = 60
N_GENES = 400
Y_GENES, DE_GENES, MARKERS = (
    ["YG0", "YG1", "YG2"],
    [f"DE{i}" for i in range(5)],
    [f"TUB{i}" for i in range(4)],
)
DONOR_NOISE = [f"NOISY{i}" for i in range(40)]


def make_sex_counts(seed=0):
    rng = np.random.default_rng(seed)
    symbols = [f"GENE{j}" for j in range(N_GENES)]
    special = ["XIST", *Y_GENES, *DE_GENES, *MARKERS, *DONOR_NOISE]
    symbols[: len(special)] = special
    col = {s: j for j, s in enumerate(symbols)}
    base = rng.gamma(2.0, 1.5, size=N_GENES) + 0.5
    rows, obs = [], []
    for donor in DONORS:
        male = TRUE_SEX[donor] == "male"
        donor_effect = np.ones(N_GENES)
        donor_effect[[col[g] for g in DONOR_NOISE]] = rng.lognormal(0, 0.8, len(DONOR_NOISE))
        for cell_type in ("tubule", "other"):
            mean = base * donor_effect
            mean[[col[g] for g in MARKERS]] = 20.0 if cell_type == "tubule" else 0.05
            mean[col["XIST"]] = 0.0 if male else 4.0
            mean[[col[g] for g in Y_GENES]] = 3.0 if male else 0.0
            if cell_type == "tubule" and male:
                mean[[col[g] for g in DE_GENES]] *= 3.0
            depth = rng.uniform(0.7, 1.4, size=(N_PER_DONOR_TYPE, 1))
            rows.append(rng.poisson(mean * depth))
            obs += [(donor, cell_type)] * N_PER_DONOR_TYPE
    obs = pd.DataFrame(obs, columns=["donor_id", "cell_type"])
    obs.index = [f"c{i}" for i in range(len(obs))]
    obs["sex"] = obs["donor_id"].map(RECORDED)
    obs["sample_type"] = obs["donor_id"].map(SAMPLE_TYPE)
    var = pd.DataFrame({"gene_symbol": symbols}, index=[f"ENSG{j:011d}" for j in range(N_GENES)])
    var["chromosome"] = "chr1"
    var.loc[var["gene_symbol"] == "XIST", "chromosome"] = "chrX"
    var.loc[var["gene_symbol"].isin(Y_GENES), "chromosome"] = "chrY"
    a = ad.AnnData(X=sp.csr_matrix(np.vstack(rows).astype(np.float32)), obs=obs, var=var)
    a.layers["counts"] = a.X.copy()
    return a


@pytest.fixture(scope="module")
def prepared():
    a = make_sex_counts()
    X.check_donor_sex(a)
    P.normalise(a)
    a.obs["leiden"] = pd.Categorical(a.obs["cell_type"].map({"tubule": "0", "other": "1"}))
    X.flag_cell_type(a, MARKERS)
    return a


def ids(a, symbols):
    return set(a.var_names[a.var["gene_symbol"].isin(symbols)])


def test_sex_check():
    a = make_sex_counts()
    res = X.check_donor_sex(a)
    assert res.mismatched == ["D0", "D1"]
    assert {d.donor: d.inferred for d in res.donors} == TRUE_SEX
    assert res.n_y_genes == 3
    by = {d.donor: d for d in res.donors}
    assert by["D0"].recorded == "female" and by["D0"].y_cpm > 1000 and by["D0"].xist_cpm == 0
    assert (a.obs["sex_inferred"].astype(str) == a.obs["donor_id"].map(TRUE_SEX)).all()


def test_sex_check_ambiguous():
    a = make_sex_counts()
    silent = a.var["gene_symbol"].isin(["XIST", *Y_GENES]).to_numpy()
    of_d2 = (a.obs["donor_id"] == "D2").to_numpy()
    counts = a.layers["counts"].toarray()
    counts[np.ix_(of_d2, silent)] = 0  # neither signal present
    a.layers["counts"] = sp.csr_matrix(counts)
    res = X.check_donor_sex(a)
    assert {d.donor: d.inferred for d in res.donors}["D2"] == "ambiguous"
    assert "D2" in res.mismatched


def test_chromosome_classes():
    assert [X.chromosome_class(c) for c in ["chrX", "chrY", "chrM", "chr7", np.nan]] == [
        "X",
        "Y",
        "mitochondrial",
        "autosome",
        "unknown",
    ]


def test_flag_cell_type(prepared):
    assert (prepared.obs["is_proximal_tubule"] == (prepared.obs["cell_type"] == "tubule")).all()


def test_flag_cell_type_no_markers(prepared):
    with pytest.raises(ValueError):
        X.flag_cell_type(prepared.copy(), ["NOT_A_GENE"])


def test_pseudobulk(prepared):
    mask = prepared.obs["is_proximal_tubule"].to_numpy()
    counts, meta = X.pseudobulk(prepared, mask)
    assert list(counts.index) == DONORS and counts.shape[1] == N_GENES
    dense = prepared.layers["counts"].toarray()
    for donor in DONORS:
        rows = mask & (prepared.obs["donor_id"] == donor).to_numpy()
        np.testing.assert_array_equal(counts.loc[donor].to_numpy(), dense[rows].sum(axis=0))
    assert (meta["n_cells"] == N_PER_DONOR_TYPE).all()
    assert meta["sex_inferred"].to_dict() == TRUE_SEX
    assert meta["sample_type"].to_dict() == SAMPLE_TYPE


def test_pseudobulk_min_cells(prepared):
    mask = prepared.obs["is_proximal_tubule"].to_numpy().copy()
    of_d3 = np.flatnonzero(mask & (prepared.obs["donor_id"] == "D3").to_numpy())
    mask[of_d3[10:]] = False  # D3 keeps only 10 cells
    counts, meta = X.pseudobulk(prepared, mask, min_cells=50)
    assert "D3" not in counts.index and len(counts) == 7 and "D3" not in meta.index


def test_expressed_genes_filter():
    counts = pd.DataFrame({"often": [10] * 6, "rare": [10, 10, 0, 0, 0, 0], "low": [9] * 6})
    assert list(X.expressed_genes(counts, min_donors=5)) == ["often"]
    assert list(X.expressed_genes(counts, min_donors=2)) == ["often", "rare"]
    assert list(X.expressed_genes(counts.iloc[:2], min_donors=5)) == [
        "often",
        "rare",
    ]  # capped at the number of donors


def test_min_donors_expressing():
    nine_ten = pd.Series(["male"] * 9 + ["female"] * 10)
    assert X.min_donors_expressing(nine_ten) == 4
    assert X.min_donors_expressing(pd.Series(["male"] * 2 + ["female"] * 3)) == 2


def test_permuted_labels(prepared):
    _, meta = X.pseudobulk(prepared, prepared.obs["is_proximal_tubule"].to_numpy())
    rng = np.random.default_rng(0)
    truth = meta["sex_inferred"]
    mirror = truth.map({"male": "female", "female": "male"})
    for _ in range(50):
        shuffled = X.permuted_labels(meta, "sex_inferred", "sample_type", rng)
        assert not (shuffled == truth).all() and not (shuffled == mirror).all()
        for stratum in ("Total", "CD45"):
            sel = meta["sample_type"] == stratum
            assert sorted(shuffled[sel]) == sorted(truth[sel])


@pytest.fixture(scope="module")
def result(prepared):
    return X.sex_differences(prepared, n_permutations=5, n_cell_level_permutations=2)


def test_deseq_planted_genes(prepared, result):
    summary, table = result
    sig = set(table.index[table["significant"]])
    planted = ids(prepared, DE_GENES)
    assert planted <= sig
    assert (table.loc[list(planted), "log2_fold_change"].between(1.2, 2.0)).all()  # log2(3)=1.58
    assert summary.y_genes_tested == summary.y_genes_significant == 3
    assert summary.xist_log2_fold_change < -5
    assert summary.design == "~sample_type + sex_inferred"
    assert summary.donors_per_group == {"male": 4, "female": 4}
    assert summary.autosomal_same_direction_in_both_strata == 1.0


def test_deseq_false_positives(prepared, result):
    summary, table = result
    false_hits = set(table.index[table["significant"]]) - ids(
        prepared, [*DE_GENES, *Y_GENES, "XIST"]
    )
    assert len(false_hits) <= 2
    assert max(summary.permutation_autosomal_hits) <= 3


def test_cell_level_inflation(prepared, result):
    summary, _ = result
    # only 5 autosomal genes are truly DE
    assert summary.cell_level_hits >= 25
    assert min(summary.cell_level_hits_shuffled) >= 15


def test_recorded_labels(prepared):
    summary, _ = X.sex_differences(prepared, group="sex")
    assert summary.y_genes_significant < 3 or abs(summary.xist_log2_fold_change) < 5


def test_summary_counts(result):
    summary, table = result
    assert summary.n_genes_tested == len(table)
    assert summary.n_significant == int(table["significant"].sum())
    assert sum(summary.significant_by_chromosome.values()) == summary.n_significant
    assert sum(summary.tested_by_chromosome.values()) == summary.n_genes_tested
    assert [g.p_adj for g in summary.top_autosomal] == sorted(
        g.p_adj for g in summary.top_autosomal
    )
    assert all(g.chromosome == "chr1" for g in summary.top_autosomal)


def test_doublets(counts):
    from sklearn.metrics import roc_auc_score

    P.quality_control(counts, min_genes=50, min_counts=100, max_pct_mt=40)
    X_ = counts.layers["counts"].toarray()
    labels = counts.obs["cell_type"].astype(str).to_numpy()
    n = 30
    a_cells = np.flatnonzero(labels == "alpha cell")[:n]
    b_cells = np.flatnonzero(labels == "gamma cell")[:n]
    doublets = X_[a_cells] + X_[b_cells]  # two different cells in one droplet
    both = ad.AnnData(X=sp.csr_matrix(np.vstack([X_, doublets])), var=counts.var.copy())
    planted = np.r_[np.zeros(len(X_)), np.ones(n)]
    both.layers["counts"] = both.X.copy()
    res = P.remove_doublets(both, batch_key=None, remove=False)
    assert roc_auc_score(planted, both.obs["doublet_score"]) > 0.75
    assert res.n_cells_before == len(both) and not res.removed and both.n_obs == len(planted)
