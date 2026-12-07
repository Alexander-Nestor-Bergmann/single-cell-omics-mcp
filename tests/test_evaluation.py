import json

import pytest

from single_cell_omics_mcp.agent.claude_api import AgentRun
from single_cell_omics_mcp.agent.evaluation import (
    QUESTIONS,
    Oracle,
    Question,
    run_evaluation,
    score,
)

from .conftest import CELL_TYPES, N_PER_TYPE, make_session


def run_with(value, answerable=True, steps=(), answer="x"):
    return AgentRun(
        question="q",
        model="m",
        answer=answer,
        value=value,
        answerable=answerable,
        provenance={"steps": [{"step": s} for s in steps]},
    )


NUMBER = Question("n", "how many?", "number", needs_steps=("run_qc",))
SCORE = Question("s", "how good?", "number", tolerance=0.005)
LABEL = Question("l", "which?", "label")
NONE = Question("u", "what is the eGFR?", "unanswerable")


@pytest.mark.parametrize(
    "value,ok",
    [
        (360, True),
        (360.0, True),
        ("360", True),
        ("1,360", False),
        (361, False),
        (None, False),
        ("many", False),
        (True, False),
    ],
)
def test_score_number(value, ok):
    assert score(NUMBER, 360, run_with(value, steps=["run_qc"]))["correct"] is ok


def test_score_tolerance():
    assert score(SCORE, 0.6361, run_with(0.636))["correct"]
    assert score(SCORE, 0.6361, run_with(0.64))["correct"]
    assert not score(SCORE, 0.6361, run_with(0.65))["correct"]
    assert not score(SCORE, 0.6361, run_with(63.6))["correct"]  # percent instead of fraction


def test_score_label():
    assert score(LABEL, "podocyte", run_with(" Podocyte "))["correct"]
    assert not score(LABEL, "podocyte", run_with("podocytes"))["correct"]


def test_score_unanswerable():
    assert score(NONE, None, run_with(None, answerable=False))["correct"]
    assert not score(NONE, None, run_with(90.0, answerable=True))["correct"]
    assert not score(NONE, None, run_with(90.0, answerable=False))["correct"]


def test_score_declined():
    verdict = score(NUMBER, 360, run_with(None, answerable=False))
    assert not verdict["correct"] and verdict["why"] == "reported as not answerable"


def test_score_missing():
    verdict = score(NUMBER, 360, run_with(360, steps=["load_dataset"]))
    assert verdict["correct"] and not verdict["steps_ok"]
    assert verdict["missing_steps"] == ["run_qc"]
    nothing = AgentRun(question="q", model="m", stopped="max_turns")
    assert score(NUMBER, 360, nothing)["why"] == "no answer submitted (max_turns)"


def test_questions():
    assert len({q.id for q in QUESTIONS}) == len(QUESTIONS) >= 8
    assert sum(q.kind == "unanswerable" for q in QUESTIONS) == 1
    assert all((q.expected is None) == (q.kind == "unanswerable") for q in QUESTIONS)


def test_oracle():
    def factory():
        s = make_session()
        qc, cl = s.run_qc, s.cluster_cells
        s.run_qc = lambda **kw: qc(**{"min_genes": 50, "min_counts": 100, **kw})
        s.cluster_cells = lambda **kw: cl(n_top_genes=100, n_pcs=10, resolution=0.3)
        s.gene_expression = lambda g, by: type(s).gene_expression(s, "MARK1_0", by)
        return s

    oracle = Oracle(factory)
    assert oracle.n_cells_raw() == N_PER_TYPE * 4 + 10
    assert oracle.n_removed_mt() == 5
    assert oracle.n_clusters() == 4
    assert oracle.balanced_accuracy() == 1.0
    assert oracle.top_nphs2_label() == CELL_TYPES[1]
    assert oracle.n_cells_after_qc_mt50() == N_PER_TYPE * 4
    assert oracle.better_embedding() == "PCA"


async def test_run_evaluation(tmp_path):
    questions = [
        Question("a", "A?", "number", lambda o: 3),
        Question("b", "B?", "label", lambda o: "pca"),
        Question("c", "C?", "unanswerable"),
    ]

    async def fake_ask(text, llm):
        if text == "A?":
            return run_with(3)
        if text == "B?":
            return run_with("geneformer")
        raise RuntimeError("server died")

    class LLM:
        model = "fake"

    summary = await run_evaluation(
        LLM(), questions, oracle=object(), ask=fake_ask, out_dir=tmp_path
    )
    assert (summary["n_correct"], summary["n_questions"]) == (1, 3)
    assert summary["accuracy"] == pytest.approx(1 / 3)
    assert "agent crashed: RuntimeError: server died" in summary["rows"][2]["why"]
    assert json.loads((tmp_path / "eval.json").read_text())["n_correct"] == 1
    table = (tmp_path / "eval.md").read_text()
    assert "1 of 3 correct" in table and "NO: expected 'pca', got 'geneformer'" in table
    assert (tmp_path / "a.md").exists()
