"""Result types shared by the pipeline and the MCP tools."""

from __future__ import annotations

from pydantic import BaseModel, Field


class DatasetSummary(BaseModel):
    name: str
    source: str
    dataset_id: str
    dataset_version_id: str
    licence: str
    publication_doi: str
    n_cells: int
    n_genes: int
    n_donors: int
    cells_per_label: dict[str, int] = Field(description="Authors' cell-type label -> cells")


class QCResult(BaseModel):
    n_cells_before: int
    n_cells_after: int
    n_genes_before: int
    n_genes_after: int
    removed_low_genes: int = Field(description="Cells with fewer detected genes than min_genes")
    removed_low_counts: int = Field(description="Cells with fewer total counts than min_counts")
    removed_high_mt: int = Field(description="Cells above max_pct_mt mitochondrial counts")
    n_doublets_removed: int = Field(default=0, description="Cells removed as predicted doublets")
    median_genes_per_cell: float
    median_counts_per_cell: float
    median_pct_mt: float


class NormaliseResult(BaseModel):
    target_sum: float
    transform: str


class HVGResult(BaseModel):
    n_top_genes: int
    flavor: str
    batch_key: str | None
    top_genes: list[str] = Field(description="Ten most variable genes, by symbol")


class EmbedResult(BaseModel):
    n_pcs: int
    n_neighbors: int
    variance_explained: float = Field(description="Share of HVG variance kept by the PCs")


class ClusterSize(BaseModel):
    cluster: str
    n_cells: int


class ClusterResult(BaseModel):
    key: str
    resolution: float
    n_clusters: int
    sizes: list[ClusterSize]
    nmi_with_donor: float = Field(
        description="Normalised mutual information between cluster and donor. "
        "0 = clusters ignore donor, 1 = clusters are donors (a batch effect)."
    )


class MarkerGene(BaseModel):
    cluster: str
    gene_symbol: str
    ensembl_id: str
    log2_fold_change: float
    p_adj: float
    pct_in: float = Field(description="Share of cells in the cluster with a count above zero")
    pct_out: float = Field(description="Same share among all other cells")


class MarkerResult(BaseModel):
    groupby: str
    method: str
    markers: list[MarkerGene]


class ClusterAnnotation(BaseModel):
    cluster: str
    n_cells: int
    label: str
    score: float = Field(description="Marker score of the assigned label (z-score across clusters)")
    runner_up: str
    margin: float = Field(description="Winning score minus runner-up score")


class AnnotationResult(BaseModel):
    key: str
    method: str
    clusters: list[ClusterAnnotation]
    cells_per_label: dict[str, int]
    markers_missing: dict[str, list[str]] = Field(
        description="Panel genes not found in the data, per label"
    )


class LabelScore(BaseModel):
    label: str
    support: int
    precision: float
    recall: float
    f1: float


class ComparisonResult(BaseModel):
    prediction_key: str
    reference_key: str
    n_cells: int = Field(description="Cells compared (reference label not 'unknown')")
    accuracy: float | None
    balanced_accuracy: float | None
    macro_f1: float | None
    majority_class_accuracy: float = Field(
        description="Accuracy of always answering the most common reference label"
    )
    adjusted_rand_index: float
    normalised_mutual_information: float
    per_label: list[LabelScore]
    note: str


class ExpressionRow(BaseModel):
    group: str
    n_cells: int
    mean_log_expression: float
    fraction_expressing: float


class ExpressionResult(BaseModel):
    gene_symbol: str
    ensembl_id: str
    groupby: str
    rows: list[ExpressionRow]


class EmbeddingScore(BaseModel):
    embedding: str
    n_dims: int
    accuracy: float
    balanced_accuracy: float
    macro_f1: float
    macro_f1_sd: float = Field(description="Standard deviation over the donor folds")
    donor_knn_accuracy: float = Field(
        description="kNN accuracy of predicting the donor; lower means better mixing"
    )


class EmbeddingComparison(BaseModel):
    task: str
    n_cells: int
    n_folds: int
    k: int
    majority_class_accuracy: float
    scores: list[EmbeddingScore]
    foundation_model: dict
    note: str


class DoubletResult(BaseModel):
    n_cells_before: int
    n_doublets: int
    doublet_rate: float
    removed: bool


class DonorSex(BaseModel):
    donor: str
    n_cells: int
    recorded: str = Field(description="The file's standardised 'sex' column")
    authors: str | None = Field(description="The grouping the dataset's authors used")
    inferred: str = Field(description="male, female or ambiguous, from XIST and Y genes")
    xist_cpm: float = Field(description="XIST counts per million of the donor's counts")
    y_cpm: float = Field(description="Y-chromosome gene counts per million")
    agrees: bool = Field(description="recorded == inferred")


class DonorSexCheck(BaseModel):
    donors: list[DonorSex]
    n_y_genes: int
    mismatched: list[str] = Field(description="Donors whose recorded sex contradicts their data")
    note: str


class ClusterFlag(BaseModel):
    cluster: str
    n_cells: int
    score: float
    flagged: bool


class CellTypeFlag(BaseModel):
    key: str
    markers: list[str]
    clusters: list[ClusterFlag]
    n_cells_flagged: int


class DEGene(BaseModel):
    gene_symbol: str
    ensembl_id: str
    chromosome: str
    base_mean: float = Field(description="Mean normalised count over donors")
    log2_fold_change: float = Field(description="Male over female; positive = higher in males")
    p_adj: float


class SexDifferenceResult(BaseModel):
    question: str
    cell_key: str
    group: str
    design: str
    n_cells: int
    donors_per_group: dict[str, int]
    donors_per_stratum: dict[str, int]
    min_cells_per_donor: int
    n_genes_tested: int
    tested_by_chromosome: dict[str, int]
    n_significant: int
    significant_by_chromosome: dict[str, int]
    n_significant_large: int = Field(description="Significant with more than a 2-fold change")
    y_genes_tested: int
    y_genes_significant: int
    xist_log2_fold_change: float | None
    autosomal_same_direction_in_both_strata: float | None = Field(
        description="Share of significant autosomal genes whose fold change has the same "
        "sign when the two sample types are analysed separately"
    )
    top_autosomal: list[DEGene]
    top_sex_chromosome: list[DEGene]
    permutation_autosomal_hits: list[int]
    cell_level_hits: int | None
    cell_level_hits_shuffled: list[int]
    alpha: float
    note: str
