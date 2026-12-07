import pytest

from single_cell_omics_mcp.server.session import StepOrderError

from .conftest import CELL_TYPES, N_PER_TYPE

N_GOOD = N_PER_TYPE * len(CELL_TYPES)


def test_step_order(session):
    with pytest.raises(StepOrderError, match="load_dataset"):
        session.run_qc()
    session.load_dataset()
    with pytest.raises(StepOrderError, match="run_qc"):
        session.cluster_cells()
    session.run_qc(min_genes=50, min_counts=100)
    with pytest.raises(StepOrderError, match="cluster_cells"):
        session.find_markers()
    with pytest.raises(StepOrderError, match="cluster_cells"):
        session.annotate_clusters()


def test_compare_requires_annotation(clustered):
    with pytest.raises(StepOrderError, match="annotate_clusters"):
        clustered.compare_annotations("marker_annotation")
    clustered.annotate_clusters()
    assert clustered.compare_annotations("marker_annotation").accuracy == 1.0


def test_qc_rerun(session):
    session.load_dataset()
    strict = session.run_qc(min_genes=50, min_counts=100)
    loose = session.run_qc(min_genes=0, min_counts=0, max_pct_mt=100)
    assert strict.n_cells_after == N_GOOD
    assert loose.n_cells_before == loose.n_cells_after == N_GOOD + 10
    with pytest.raises(StepOrderError):  # clustering from the earlier run is gone
        session.find_markers()


def test_provenance(clustered):
    clustered.annotate_clusters()
    clustered.compare_annotations("marker_annotation")
    prov = clustered.provenance()
    assert [s.step for s in prov.steps] == [
        "load_dataset",
        "run_qc",
        "normalise",
        "select_hvg",
        "pca_and_neighbour_graph",
        "leiden",
        "annotate_clusters",
        "compare_annotations",
    ]
    assert [s.index for s in prov.steps] == list(range(1, 9))
    by = {s.step: s for s in prov.steps}
    assert by["run_qc"].parameters == {
        "min_genes": 50,
        "min_counts": 100,
        "max_pct_mt": 40,
        "min_cells_per_gene": 3,
    }
    assert by["leiden"].parameters == {"resolution": 0.3, "seed": 0}
    assert by["run_qc"].result["n_cells_after"] == N_GOOD
    assert prov.dataset["sha256"] and prov.dataset["dataset_version_id"]
    assert prov.environment.packages["scanpy"] != "not installed"
    assert prov.seed == 0


def test_provenance_empty(session):
    prov = session.provenance()
    assert prov.dataset is None and prov.steps == []


def test_session_compare_embeddings(clustered):
    res = clustered.compare_embeddings(n_folds=3)
    assert [s.embedding for s in res.scores] == [
        "PCA of highly variable genes",
        "Geneformer zero-shot",
    ]
    steps = [s.step for s in clustered.provenance().steps]
    assert steps[-2:] == ["foundation_model_embeddings", "compare_embeddings"]
