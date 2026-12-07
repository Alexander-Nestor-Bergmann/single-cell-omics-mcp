"""Agent using headless Claude Code as the MCP client."""

from __future__ import annotations

import asyncio
import json
import re
import shutil
import tempfile
from pathlib import Path

from ..config import project_root
from .claude_api import AgentRun, ToolCall

PREFIX = "mcp__omics__"

INSTRUCTIONS = """\
Answer the question below about one single-cell RNA-seq dataset of healthy human kidney \
cortex, using only the omics tools.

- Every number or label in your answer must come from a tool result. Do not answer from \
memory and do not estimate.
- Use each tool's default parameters unless the question asks for something else.
- If the tools cannot answer the question (for example it asks about information that is \
not in the dataset), say so instead of guessing.
- When you have the answer, call get_provenance once, as your last tool call.
- End your reply with exactly one line of this form, and nothing after it:
FINAL_ANSWER: {"value": <the single number or label asked for, or null>, "answerable": <true or false>}
Give proportions, accuracies and other scores as a number between 0 and 1, and labels \
exactly as the tools spell them.

Question: """

# steps logged per tool, used if get_provenance was not called
IMPLIED_STEPS = {
    "cluster_cells": ["normalise", "select_hvg", "pca_and_neighbour_graph", "leiden"],
    "sex_differences": ["check_donor_sex", "flag_target_cells", "sex_differences"],
    "compare_embeddings": ["foundation_model_embeddings", "compare_embeddings"],
}


class ClaudeCodeUnavailable(RuntimeError):
    pass


def parse_transcript(lines: list[str], question: str) -> AgentRun:
    """Parse Claude Code stream-json output into an AgentRun."""
    run = AgentRun(question=question, model="claude-code")
    pending: dict[str, ToolCall] = {}
    last_text = ""
    for line in lines:
        try:
            msg = json.loads(line)
        except json.JSONDecodeError:
            continue
        kind = msg.get("type")
        if kind == "system" and msg.get("subtype") == "init":
            run.model = f"{msg.get('model', 'unknown')} (via Claude Code)"
        elif kind == "assistant":
            for block in msg["message"].get("content", []):
                if block.get("type") == "text":
                    last_text = block["text"]
                elif block.get("type") == "tool_use" and block["name"].startswith(PREFIX):
                    call = ToolCall(
                        block["name"][len(PREFIX) :], block.get("input", {}), False, 0.0, None
                    )
                    pending[block["id"]] = call
                    run.calls.append(call)
        elif kind == "user":
            content = msg["message"].get("content", [])
            for block in content if isinstance(content, list) else []:
                call = pending.get(block.get("tool_use_id")) if isinstance(block, dict) else None
                if call is None:
                    continue
                call.is_error = bool(block.get("is_error"))
                raw = block.get("content")
                text = (
                    raw
                    if isinstance(raw, str)
                    else "".join(
                        part.get("text", "") for part in raw or [] if isinstance(part, dict)
                    )
                )
                try:
                    call.result = json.loads(text)
                except json.JSONDecodeError:
                    call.result = text
        elif kind == "result":
            run.turns = msg.get("num_turns", 0)
            usage = msg.get("usage") or {}
            run.input_tokens = usage.get("input_tokens", 0) or 0
            run.output_tokens = usage.get("output_tokens", 0) or 0
            if msg.get("subtype") != "success":
                run.stopped = str(msg.get("subtype"))
            last_text = msg.get("result") or last_text

    # server log if available, otherwise rebuilt from the calls
    logs = [
        c
        for c in run.calls
        if c.tool == "get_provenance" and not c.is_error and isinstance(c.result, dict)
    ]
    run.calls = [c for c in run.calls if c.tool != "get_provenance"]
    if logs:
        run.provenance = logs[-1].result
    else:
        steps = []
        for c in run.calls:
            if not c.is_error:
                steps += IMPLIED_STEPS.get(c.tool, [c.tool])
        run.provenance = {
            "steps": [
                {"index": i + 1, "step": s, "parameters": {}, "result": {}, "seconds": 0}
                for i, s in enumerate(steps)
            ],
            "note": "reconstructed from tool calls; get_provenance was not called",
        }

    match = re.search(r"FINAL_ANSWER:\s*(\{.*\})\s*$", last_text.strip(), flags=re.DOTALL)
    if match:
        try:
            final = json.loads(match.group(1))
            run.value = final.get("value")
            run.answerable = bool(final.get("answerable", True))
            run.answer = last_text[: match.start()].strip() or str(run.value)
        except json.JSONDecodeError:
            run.stopped = "unparseable_final_answer"
    elif run.stopped == "final_answer":
        run.stopped = "no_final_answer"
    return run


async def answer_question(question: str, llm=None, timeout: float = 1800) -> AgentRun:
    """Answer one question with headless Claude Code. ``llm`` is unused."""
    exe = shutil.which("claude")
    if exe is None:
        raise ClaudeCodeUnavailable(
            "The `claude` command was not found. Install Claude Code, or use the API route."
        )
    with tempfile.TemporaryDirectory() as tmp:
        config = Path(tmp) / "mcp.json"
        config.write_text(
            json.dumps(
                {
                    "mcpServers": {
                        "omics": {
                            "command": "uv",
                            "args": [
                                "run",
                                "--directory",
                                str(project_root()),
                                "single-cell-omics-mcp",
                            ],
                        }
                    }
                }
            )
        )
        proc = await asyncio.create_subprocess_exec(
            exe,
            "-p",
            INSTRUCTIONS + question,
            "--mcp-config",
            str(config),
            "--strict-mcp-config",
            "--allowedTools",
            "mcp__omics",
            "--output-format",
            "stream-json",
            "--verbose",
            cwd=tmp,
            stdin=asyncio.subprocess.DEVNULL,
            stdout=asyncio.subprocess.PIPE,
            stderr=asyncio.subprocess.PIPE,
        )
        try:
            out, err = await asyncio.wait_for(proc.communicate(), timeout)
        except TimeoutError:
            proc.kill()
            raise
    if proc.returncode != 0 and not out:
        raise RuntimeError(f"claude exited with {proc.returncode}: {err.decode()[-400:]}")
    return parse_transcript(out.decode().splitlines(), question)


class ClaudeCodeLLM:
    """Model label for the evaluation summary."""

    model = "Claude Code (headless, model as configured in Claude Code)"
