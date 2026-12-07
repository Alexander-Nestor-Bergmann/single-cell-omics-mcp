"""Agent loop tests with a scripted model."""

from types import SimpleNamespace

from mcp import Client

from single_cell_omics_mcp.agent.claude_api import FINAL_ANSWER_TOOL, run_agent
from single_cell_omics_mcp.agent.report import render_report
from single_cell_omics_mcp.server.mcp_server import build_server

from .conftest import CELL_TYPES, N_PER_TYPE, make_session

QC = {"min_genes": 50, "min_counts": 100}
CLUSTER = {"n_top_genes": 100, "n_pcs": 10, "resolution": 0.3}


def tool_use(name, args, id_):
    return SimpleNamespace(type="tool_use", name=name, input=args, id=id_)


def turn(*blocks, stop_reason="tool_use"):
    return SimpleNamespace(
        content=list(blocks),
        stop_reason=stop_reason,
        usage=SimpleNamespace(input_tokens=10, output_tokens=5),
    )


def text(s):
    return SimpleNamespace(type="text", text=s)


def final(answer, value, answerable=True, id_="f"):
    return tool_use(
        "final_answer", {"answer": answer, "value": value, "answerable": answerable}, id_
    )


class ScriptedLLM:
    model = "scripted"

    def __init__(self, turns):
        self.turns = list(turns)
        self.seen = []  # (messages, tools) of every call

    async def create(self, system, messages, tools):
        self.seen.append((list(messages), tools))
        return self.turns.pop(0)


async def ask(llm, **kw):
    async with Client(build_server(make_session())) as client:
        return await run_agent("How many cells pass QC?", client, llm, **kw)


async def test_tool_loop():
    llm = ScriptedLLM(
        [
            turn(tool_use("load_dataset", {}, "a")),
            turn(tool_use("run_qc", QC, "b")),
            turn(final("360 cells pass.", 360)),
        ]
    )
    run = await ask(llm)
    assert (run.answer, run.value, run.answerable, run.stopped) == (
        "360 cells pass.",
        360,
        True,
        "final_answer",
    )
    assert [c.tool for c in run.calls] == ["load_dataset", "run_qc"]
    assert run.calls[1].arguments == QC
    assert run.calls[1].result["n_cells_after"] == N_PER_TYPE * len(CELL_TYPES)
    assert [s["step"] for s in run.provenance["steps"]] == ["load_dataset", "run_qc"]
    assert run.turns == 3 and run.input_tokens == 30 and run.output_tokens == 15


async def test_tools_offered():
    llm = ScriptedLLM([turn(final("n/a", None, answerable=False))])
    await ask(llm)
    names = [t["name"] for t in llm.seen[0][1]]
    assert "get_provenance" not in names
    assert names[-1] == "final_answer" and "run_qc" in names
    assert all(set(t) >= {"name", "description", "input_schema"} for t in llm.seen[0][1])
    assert FINAL_ANSWER_TOOL["input_schema"]["additionalProperties"] is False


async def test_tool_results_message():
    llm = ScriptedLLM(
        [
            turn(tool_use("load_dataset", {}, "a"), tool_use("cluster_cells", {}, "b")),
            turn(final("done", 1)),
        ]
    )
    await ask(llm)
    messages = llm.seen[1][0]
    assert [m["role"] for m in messages] == ["user", "assistant", "user"]
    results = messages[2]["content"]
    assert [r["tool_use_id"] for r in results] == ["a", "b"]
    assert results[0]["is_error"] is False
    assert results[1]["is_error"] is True and "run_qc first" in results[1]["content"]


async def test_tool_error():
    llm = ScriptedLLM(
        [
            turn(tool_use("cluster_cells", {}, "a")),
            turn(tool_use("load_dataset", {}, "b")),
            turn(final("ok", 370)),
        ]
    )
    run = await ask(llm)
    assert [c.is_error for c in run.calls] == [True, False]
    assert run.value == 370


async def test_no_final_answer():
    llm = ScriptedLLM(
        [
            turn(text("I think it is 12."), stop_reason="end_turn"),
            turn(text("Still 12."), stop_reason="end_turn"),
        ]
    )
    run = await ask(llm)
    assert run.answer is None and run.stopped == "no_final_answer"
    assert "final_answer" in llm.seen[1][0][-1]["content"]


async def test_reminder_then_answer():
    llm = ScriptedLLM([turn(text("Twelve."), stop_reason="end_turn"), turn(final("12", 12))])
    run = await ask(llm)
    assert run.value == 12 and run.stopped == "final_answer"


async def test_max_turns_and_refusal():
    looping = ScriptedLLM([turn(tool_use("load_dataset", {}, str(i))) for i in range(5)])
    run = await ask(looping, max_turns=3)
    assert run.stopped == "max_turns" and run.answer is None and len(run.calls) == 3

    refused = ScriptedLLM([turn(stop_reason="refusal")])
    run = await ask(refused)
    assert run.stopped == "refusal" and run.answer is None


async def test_report_provenance():
    llm = ScriptedLLM(
        [
            turn(tool_use("load_dataset", {}, "a")),
            turn(tool_use("run_qc", QC, "b")),
            turn(tool_use("cluster_cells", CLUSTER, "c")),
            turn(final("Four clusters.", 4)),
        ]
    )
    run = await ask(llm)
    report = render_report(run)
    for needle in [
        "How many cells pass QC?",
        "Four clusters.",
        "a305d1c6-2e04-42af-8643-ff300cfafacf",  # dataset version id
        "b4b31a4bf1c7448ec818f8831553d69a10fffdbd4cbdbccdd4fa6374f86c2565",
        "CC BY 4.0",
        "| 2 | run_qc |",
        '"min_genes": 50',
        "| 6 | leiden |",
        '"resolution": 0.3',
        "scanpy",
        "Random seed: 0",
        "`scripted`",
    ]:
        assert needle in report, needle
    # select_hvg ran inside cluster_cells and is taken from the server log
    assert "select_hvg" in report and "select_hvg" not in [c.tool for c in run.calls]


async def test_report_without_answer():
    run = await ask(ScriptedLLM([turn(stop_reason="refusal")]))
    report = render_report(run)
    assert "no answer was submitted: refusal" in report and "No dataset was loaded" in report
