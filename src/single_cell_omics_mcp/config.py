"""Dataset identity and default parameters."""

from __future__ import annotations

import os
from dataclasses import asdict, dataclass
from pathlib import Path


@dataclass(frozen=True)
class DatasetCard:
    name: str
    source: str
    collection_id: str
    dataset_id: str
    dataset_version_id: str
    url: str
    sha256: str
    licence: str
    publication_doi: str
    organism: str
    tissue: str
    assay: str
    n_cells: int
    n_donors: int
    label_column: str
    donor_column: str

    def as_dict(self) -> dict:
        return asdict(self)


# CELLxGENE collection "Healthy living donor kidney". The version id pins the file.
KIDNEY = DatasetCard(
    name="Living donor kidney",
    source="CZ CELLxGENE Discover",
    collection_id="dc3a5256-5c39-4a21-ac0c-4ede3e7b2323",
    dataset_id="0bae7ebf-eb54-46a6-be9a-3461cecefa4c",
    dataset_version_id="a305d1c6-2e04-42af-8643-ff300cfafacf",
    url="https://datasets.cellxgene.cziscience.com/a305d1c6-2e04-42af-8643-ff300cfafacf.h5ad",
    sha256="b4b31a4bf1c7448ec818f8831553d69a10fffdbd4cbdbccdd4fa6374f86c2565",
    licence="CC BY 4.0 (all data on CZ CELLxGENE Discover)",
    publication_doi="10.1038/s41467-022-35297-z",
    organism="Homo sapiens",
    tissue="cortex of kidney (biopsies from healthy living donors)",
    assay="10x 3' v3 (droplet, whole cells)",
    n_cells=27675,
    n_donors=19,
    label_column="cell_type",
    donor_column="donor_id",
)

# Authors' label for unannotated cells; excluded from all comparisons.
UNLABELLED = "unknown"


def project_root() -> Path:
    """Repository root, overridable with SINGLE_CELL_OMICS_HOME."""
    env = os.environ.get("SINGLE_CELL_OMICS_HOME")
    return Path(env) if env else Path(__file__).resolve().parents[2]


def data_dir() -> Path:
    return project_root() / "data"


def results_dir() -> Path:
    return project_root() / "results"


def dataset_path(card: DatasetCard = KIDNEY) -> Path:
    return data_dir() / "raw" / f"{card.dataset_version_id}.h5ad"


@dataclass(frozen=True)
class PipelineDefaults:
    # QC (40% is the authors' mitochondrial threshold)
    min_genes: int = 200
    min_counts: int = 500
    max_pct_mt: float = 40.0
    min_cells_per_gene: int = 3
    # Normalisation
    target_sum: float = 1e4
    # Highly variable genes
    n_top_genes: int = 2000
    # Dimensionality reduction
    n_pcs: int = 50
    n_neighbors: int = 15
    # Clustering
    resolution: float = 1.0
    # Marker genes
    marker_method: str = "wilcoxon"
    n_marker_genes: int = 10
    seed: int = 0


DEFAULTS = PipelineDefaults()
