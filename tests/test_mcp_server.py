"""MCP tools, called through an in-process client."""

from mcp import Client

from single_cell_omics_mcp import schemas as S
from single_cell_omics_mcp.server.mcp_server import build_server
from single_cell_omics_mcp.server.provenance import Provenance

from .conftest import CELL_TYPES, N_PER_TYPE, make_session

QC = {"min_genes": 50, "min_counts": 100}
CLUSTER = {"n_top_genes": 100, "n_pcs": 10, "resolution": 0.3}


def connect() -> Client:
    return Client(build_server(make_session()))


async def prepare(client):
    for name, args in [("load_dataset", {}), ("run_qc", QC), ("cluster_cells", CLUSTER)]:
        result = await client.call_tool(name, args)
        assert not result.is_error, result.content


async def test_list_tools():
    async with connect() as client:
        tools = {t.name: t for t in (await client.list_tools()).tools}
        assert set(tools) == {
            "load_dataset",
            "run_qc",
            "cluster_cells",
            "find_markers",
            "annotate_clusters",
            "compare_annotations",
            "gene_expression",
            "compare_embeddings",
            "get_provenance",
            "check_donor_sex",
            "sex_differences",
        }
        for tool in tools.values():
            assert tool.description
            assert tool.input_schema["type"] == "object"
            assert tool.output_schema and tool.output_schema["properties"]
        qc = tools["run_qc"].input_schema["properties"]
        assert qc["max_pct_mt"] == {
            "default": 40.0,
            "maximum": 100,
            "minimum": 0,
            "description": qc["max_pct_mt"]["description"],
            "title": "Max Pct Mt",
            "type": "number",
        }
        assert tools["gene_expression"].input_schema["required"] == ["gene_symbol"]


async def test_pipeline_tools():
    async with connect() as client:
        loaded = S.DatasetSummary.model_validate(
            (await client.call_tool("load_dataset", {})).structured_content
        )
        assert loaded.n_cells == N_PER_TYPE * 4 + 10 and loaded.n_donors == 3

        qc = S.QCResult.model_validate((await client.call_tool("run_qc", QC)).structured_content)
        assert qc.n_cells_after == N_PER_TYPE * 4

        clusters = S.ClusterResult.model_validate(
            (await client.call_tool("cluster_cells", CLUSTER)).structured_content
        )
        assert clusters.n_clusters == 4

        markers = S.MarkerResult.model_validate(
            (await client.call_tool("find_markers", {"n_genes": 2})).structured_content
        )
        assert len(markers.markers) == 8

        annotation = S.AnnotationResult.model_validate(
            (await client.call_tool("annotate_clusters", {})).structured_content
        )
        assert annotation.cells_per_label == {ct: N_PER_TYPE for ct in CELL_TYPES}

        comparison = S.ComparisonResult.model_validate(
            (await client.call_tool("compare_annotations", {})).structured_content
        )
        assert comparison.accuracy == 1.0

        expr = S.ExpressionResult.model_validate(
            (
                await client.call_tool("gene_expression", {"gene_symbol": "MARK3_1"})
            ).structured_content
        )
        assert expr.rows[0].group == CELL_TYPES[3]

        emb = S.EmbeddingComparison.model_validate(
            (await client.call_tool("compare_embeddings", {})).structured_content
        )
        assert len(emb.scores) == 2

        prov = Provenance.model_validate(
            (await client.call_tool("get_provenance", {})).structured_content
        )
        assert prov.steps[0].step == "load_dataset" and len(prov.steps) >= 10


async def test_step_order_error():
    async with connect() as client:
        result = await client.call_tool("cluster_cells", {})
        assert result.is_error
        assert "Run load_dataset and run_qc first" in result.content[0].text


async def test_argument_validation():
    async with connect() as client:
        await client.call_tool("load_dataset", {})
        too_big = await client.call_tool("run_qc", {"max_pct_mt": 500})
        assert too_big.is_error and "less than or equal to 100" in too_big.content[0].text
        wrong_type = await client.call_tool("run_qc", {"min_genes": "many"})
        assert wrong_type.is_error
        await prepare(client)
        bad_choice = await client.call_tool(
            "gene_expression", {"gene_symbol": "MARK0_0", "groupby": "shoe_size"}
        )
        assert bad_choice.is_error


async def test_unknown_gene():
    async with connect() as client:
        await prepare(client)
        result = await client.call_tool("gene_expression", {"gene_symbol": "NOPE"})
        assert result.is_error and "NOPE" in result.content[0].text


async def test_find_markers_one_cluster():
    async with connect() as client:
        await prepare(client)
        result = await client.call_tool("find_markers", {"n_genes": 3, "clusters": ["1"]})
        markers = S.MarkerResult.model_validate(result.structured_content).markers
        assert {m.cluster for m in markers} == {"1"} and len(markers) == 3


async def test_sex_tools():
    from single_cell_omics_mcp.server.session import AnalysisSession

    from .test_sexdiff import MARKERS, make_sex_counts

    session = AnalysisSession(
        loader=make_sex_counts, doublets=False, panel={"tubule": MARKERS}, target_cell_type="tubule"
    )
    async with Client(build_server(session)) as client:
        await client.call_tool("load_dataset", {})
        check = S.DonorSexCheck.model_validate(
            (await client.call_tool("check_donor_sex", {})).structured_content
        )
        assert check.mismatched == ["D0", "D1"]
        early = await client.call_tool("sex_differences", {})
        assert early.is_error and "run_qc" in early.content[0].text
        await client.call_tool("run_qc", {"min_genes": 0, "min_counts": 0, "max_pct_mt": 100})
        await client.call_tool(
            "cluster_cells", {"n_top_genes": 100, "n_pcs": 10, "resolution": 0.2}
        )
        result = await client.call_tool("sex_differences", {})
        assert not result.is_error, result.content
        de = S.SexDifferenceResult.model_validate(result.structured_content)
        assert de.y_genes_significant == 3 and de.design == "~sample_type + sex_inferred"
        assert {g.gene_symbol for g in de.top_autosomal} >= {f"DE{i}" for i in range(5)}
        too_many = await client.call_tool("sex_differences", {"n_permutations": 500})
        assert too_many.is_error
