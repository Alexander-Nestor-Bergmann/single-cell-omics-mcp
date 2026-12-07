"""Parsing of Claude Code transcripts."""

import json

from single_cell_omics_mcp.agent.claude_code import parse_transcript
from single_cell_omics_mcp.agent.evaluation import Question, score


def assistant(*blocks):
    return json.dumps({"type": "assistant", "message": {"content": list(blocks)}})


def use(name, args, id_):
    return {"type": "tool_use", "name": f"mcp__omics__{name}", "input": args, "id": id_}


def result(id_, payload, is_error=False):
    text = payload if isinstance(payload, str) else json.dumps(payload)
    return json.dumps(
        {
            "type": "user",
            "message": {
                "content": [
                    {
                        "type": "tool_result",
                        "tool_use_id": id_,
                        "is_error": is_error,
                        "content": [{"type": "text", "text": text}],
                    }
                ]
            },
        }
    )


INIT = json.dumps({"type": "system", "subtype": "init", "model": "claude-test"})
PROVENANCE = {
    "dataset": {"dataset_id": "abc"},
    "seed": 0,
    "steps": [{"index": 1, "step": "load_dataset"}, {"index": 2, "step": "run_qc"}],
}


def done(text, subtype="success"):
    return json.dumps(
        {
            "type": "result",
            "subtype": subtype,
            "num_turns": 4,
            "result": text,
            "usage": {"input_tokens": 100, "output_tokens": 20},
        }
    )


def test_parse_transcript():
    lines = [
        INIT,
        "not json at all",
        assistant(use("load_dataset", {}, "a")),
        result("a", {"n_cells": 370}),
        assistant(use("run_qc", {"max_pct_mt": 50}, "b")),
        result("b", {"n_cells_after": 360}),
        assistant({"type": "tool_use", "name": "ToolSearch", "input": {}, "id": "x"}),
        assistant(use("get_provenance", {}, "c")),
        result("c", PROVENANCE),
        assistant(
            {
                "type": "text",
                "text": '360 cells remain.\\nFINAL_ANSWER: {"value": 360, "answerable": true}',
            }
        ),
        done('360 cells remain.\nFINAL_ANSWER: {"value": 360, "answerable": true}'),
    ]
    run = parse_transcript(lines, "How many cells remain?")
    assert run.model == "claude-test (via Claude Code)"
    assert [(c.tool, c.arguments) for c in run.calls] == [
        ("load_dataset", {}),
        ("run_qc", {"max_pct_mt": 50}),
    ]
    assert run.calls[1].result == {"n_cells_after": 360}
    assert run.provenance == PROVENANCE
    assert (run.value, run.answerable, run.answer) == (360, True, "360 cells remain.")
    assert (run.turns, run.input_tokens, run.output_tokens) == (4, 100, 20)
    q = Question("n", "How many cells remain?", "number", needs_steps=("run_qc",))
    assert score(q, 360, run) | {"correct": True, "steps_ok": True} == score(q, 360, run)


def test_parse_without_provenance():
    lines = [
        assistant(use("cluster_cells", {}, "a")),
        result("a", "Run run_qc first.", True),
        assistant(use("load_dataset", {}, "b")),
        result("b", {"n_cells": 1}),
        assistant(use("cluster_cells", {}, "c")),
        result("c", {"n_clusters": 4}),
        done('FINAL_ANSWER: {"value": 4, "answerable": true}'),
    ]
    run = parse_transcript(lines, "q")
    assert [c.is_error for c in run.calls] == [True, False, False]
    assert [s["step"] for s in run.provenance["steps"]] == [
        "load_dataset",
        "normalise",
        "select_hvg",
        "pca_and_neighbour_graph",
        "leiden",
    ]
    assert "reconstructed" in run.provenance["note"]
    assert run.value == 4 and run.answer == "4"


def test_parse_final_answer_edge_cases():
    declined = parse_transcript(
        [done('Not in the data.\nFINAL_ANSWER: {"value": null, "answerable": false}')], "q"
    )
    assert declined.value is None and declined.answerable is False and declined.answer

    silent = parse_transcript([done("I think it is 12.")], "q")
    assert silent.answer is None and silent.stopped == "no_final_answer"

    broken = parse_transcript([done("FINAL_ANSWER: {value: twelve}")], "q")
    assert broken.answer is None and broken.stopped == "unparseable_final_answer"

    failed = parse_transcript([done("", subtype="error_max_turns")], "q")
    assert failed.answer is None and failed.stopped == "error_max_turns"
