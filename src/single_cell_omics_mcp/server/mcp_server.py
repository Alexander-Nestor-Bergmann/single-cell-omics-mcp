"""MCP server exposing the analysis steps as tools (stdio)."""

from __future__ import annotations

import contextlib
import sys
from typing import Annotated, Literal

from mcp.server.mcpserver import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from pydantic import Field

from .. import __version__
from .. import schemas as S
from ..config import DEFAULTS
from .provenance import Provenance
from .session import AnalysisSession, StepOrderError

INSTRUCTIONS = (
    "Tools for analysing one single-cell RNA-seq dataset of healthy human kidney cortex. "
    "Call them in this order: load_dataset, run_qc, cluster_cells, then any of "
    "sex_differences, find_markers, annotate_clusters, gene_expression, "
    "compare_annotations, compare_embeddings. check_donor_sex only needs load_dataset. "
    "Every call is logged; get_provenance returns the log."
)


def _explain(fn):
    """Run a session method with stdout redirected, mapping expected errors to ToolError."""
    try:
        # stdout carries the stdio protocol, so library output goes to stderr
        with contextlib.redirect_stdout(sys.stderr):
            return fn()
    except (StepOrderError, KeyError, ValueError) as exc:
        message = exc.args[0] if exc.args else str(exc)
        raise ToolError(str(message)) from exc


def build_server(session: AnalysisSession | None = None) -> MCPServer:
    sess = session or AnalysisSession()
    mcp = MCPServer("single-cell-omics", instructions=INSTRUCTIONS, version=__version__)

    @mcp.tool()
    def load_dataset() -> S.DatasetSummary:
        """Load the raw count matrix and describe it: identifiers, licence, number of
        cells, genes and donors, and how many cells carry each of the authors'
        cell-type labels. Downloads the file on first use. Resets the session."""
        return _explain(lambda: sess.load_dataset())

    @mcp.tool()
    def run_qc(
        min_genes: Annotated[
            int, Field(ge=0, description="Drop cells with fewer detected genes")
        ] = DEFAULTS.min_genes,
        min_counts: Annotated[
            int, Field(ge=0, description="Drop cells with fewer total counts")
        ] = DEFAULTS.min_counts,
        max_pct_mt: Annotated[
            float,
            Field(
                ge=0,
                le=100,
                description="Drop cells with a higher percentage of mitochondrial counts",
            ),
        ] = DEFAULTS.max_pct_mt,
        min_cells_per_gene: Annotated[
            int, Field(ge=0, description="Drop genes detected in fewer cells")
        ] = DEFAULTS.min_cells_per_gene,
    ) -> S.QCResult:
        """Quality control: remove low-quality cells and rarely detected genes, and report
        how many were removed for each reason. Calling it again restarts from the full
        dataset, so thresholds can be compared."""
        return _explain(lambda: sess.run_qc(min_genes, min_counts, max_pct_mt, min_cells_per_gene))

    @mcp.tool()
    def cluster_cells(
        n_top_genes: Annotated[
            int, Field(ge=100, le=10000, description="Number of highly variable genes")
        ] = DEFAULTS.n_top_genes,
        n_pcs: Annotated[
            int, Field(ge=2, le=100, description="Number of principal components")
        ] = DEFAULTS.n_pcs,
        n_neighbors: Annotated[
            int, Field(ge=2, le=100, description="Neighbours per cell in the graph")
        ] = DEFAULTS.n_neighbors,
        resolution: Annotated[
            float, Field(gt=0, le=5, description="Leiden resolution; higher gives more clusters")
        ] = DEFAULTS.resolution,
    ) -> S.ClusterResult:
        """Normalise, select highly variable genes, run PCA, build the neighbour graph and
        cluster it with the Leiden algorithm. Returns cluster sizes. Needs run_qc."""
        return _explain(lambda: sess.cluster_cells(n_top_genes, n_pcs, n_neighbors, resolution))

    @mcp.tool()
    def check_donor_sex() -> S.DonorSexCheck:
        """For every donor, compare the sex recorded in the file with the sex implied by
        their own data (XIST and Y-chromosome gene counts). Lists donors that disagree.
        Needs load_dataset."""
        return _explain(lambda: sess.check_donor_sex())

    @mcp.tool()
    def sex_differences(
        sex_source: Annotated[
            Literal["inferred", "recorded"],
            Field(
                description="Use sex inferred from expression (default) or the file's recorded column"
            ),
        ] = "inferred",
        cells: Annotated[
            Literal["marker_clusters", "author_labels"],
            Field(description="How proximal tubule cells are chosen"),
        ] = "marker_clusters",
        adjust_for_sample_type: Annotated[
            bool, Field(description="Include sample type (total or CD45-enriched) in the model")
        ] = True,
        n_permutations: Annotated[
            int,
            Field(
                ge=0,
                le=20,
                description="Label shuffles for a calibration check; each takes a few seconds",
            ),
        ] = 0,
    ) -> S.SexDifferenceResult:
        """The main analysis: genes that differ between male and female donors in
        proximal tubule cells, tested on one summed profile per donor (pseudobulk,
        DESeq2). Reports counts by chromosome and the top genes. Needs cluster_cells."""
        return _explain(
            lambda: sess.sex_differences(
                sex_source=sex_source,
                adjust_for_sample_type=adjust_for_sample_type,
                cells=cells,
                n_permutations=n_permutations,
            )
        )

    @mcp.tool()
    def find_markers(
        n_genes: Annotated[int, Field(ge=1, le=50, description="Top genes per cluster")] = 5,
        clusters: Annotated[
            list[str] | None, Field(description="Only these cluster ids; default all")
        ] = None,
    ) -> S.MarkerResult:
        """Marker genes: for each cluster, the genes most over-expressed against all other
        cells (Wilcoxon rank-sum test). Needs cluster_cells."""
        return _explain(lambda: sess.find_markers(n_genes, clusters))

    @mcp.tool()
    def annotate_clusters(
        min_score: Annotated[
            float, Field(description="Below this best score a cluster stays 'unassigned'")
        ] = 0.5,
    ) -> S.AnnotationResult:
        """Name each cluster with a cell type, using a fixed panel of known marker genes.
        Writes the column 'marker_annotation'. Needs cluster_cells."""
        return _explain(lambda: sess.annotate_clusters(min_score))

    @mcp.tool()
    def compare_annotations(
        prediction: Annotated[
            Literal["marker_annotation", "leiden"], Field(description="Column to evaluate")
        ] = "marker_annotation",
        reference: Annotated[
            Literal["cell_type"], Field(description="Authors' labels")
        ] = "cell_type",
    ) -> S.ComparisonResult:
        """Agreement between our labels (or clusters) and the authors' cell-type labels:
        accuracy, balanced accuracy, macro-F1, ARI, NMI and per-label precision/recall."""
        return _explain(lambda: sess.compare_annotations(prediction, reference))

    @mcp.tool()
    def gene_expression(
        gene_symbol: Annotated[str, Field(description="Gene symbol, e.g. NPHS2")],
        groupby: Annotated[
            Literal["cell_type", "leiden", "marker_annotation", "donor_id"],
            Field(description="How to group the cells"),
        ] = "cell_type",
    ) -> S.ExpressionResult:
        """Mean log-normalised expression of one gene per group of cells, highest first,
        with the fraction of cells in which the gene was detected. Needs cluster_cells."""
        return _explain(lambda: sess.gene_expression(gene_symbol, groupby))

    @mcp.tool()
    def compare_embeddings(
        k: Annotated[
            int, Field(ge=1, le=100, description="Neighbours used for label transfer")
        ] = 15,
    ) -> S.EmbeddingComparison:
        """Compare two ways of representing cells, PCA and the Geneformer foundation model
        (zero-shot), by how well cell-type labels transfer to held-out donors with a
        k-nearest-neighbour vote. Slow the first time (minutes). Needs cluster_cells."""
        return _explain(lambda: sess.compare_embeddings(k=k))

    @mcp.tool()
    def get_provenance() -> Provenance:
        """The log of every step run in this session with its parameters and headline
        results, plus dataset identifiers and software versions."""
        return _explain(lambda: sess.provenance())

    return mcp


def main() -> None:
    build_server().run()


if __name__ == "__main__":
    main()
