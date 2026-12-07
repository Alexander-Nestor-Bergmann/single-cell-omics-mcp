"""Markdown report of an agent run, with provenance from the server log."""

from __future__ import annotations

import json
from datetime import UTC, datetime

from .claude_api import AgentRun


def _compact(obj, limit: int = 220) -> str:
    text = json.dumps(obj, default=str, ensure_ascii=False)
    return text if len(text) <= limit else text[: limit - 1] + "…"


def render_report(run: AgentRun) -> str:
    prov = run.provenance or {}
    dataset = prov.get("dataset") or {}
    env = prov.get("environment") or {}
    lines = [
        "# Analysis report",
        "",
        f"**Question.** {run.question}",
        "",
        f"**Answer.** {run.answer or '(no answer was submitted: ' + run.stopped + ')'}",
        "",
        f"**Value.** `{run.value}`" + ("" if run.answerable else "  (reported as not answerable)"),
        "",
        "## How this was produced",
        "",
        "### Data",
        "",
    ]
    if dataset:
        lines += [
            f"- Dataset: {dataset.get('name')} ({dataset.get('source')})",
            f"- Dataset id: `{dataset.get('dataset_id')}`",
            f"- Dataset version id: `{dataset.get('dataset_version_id')}`",
            f"- File SHA-256: `{dataset.get('sha256')}`",
            f"- Publication: https://doi.org/{dataset.get('publication_doi')}",
            f"- Licence: {dataset.get('licence')}",
        ]
    else:
        lines.append("- No dataset was loaded.")
    lines += ["", "### Steps run by the server, in order", ""]
    steps = prov.get("steps") or []
    if steps:
        lines += ["| # | Step | Parameters | Result | Seconds |", "|---|---|---|---|---|"]
        for s in steps:
            lines.append(
                f"| {s['index']} | {s['step']} | `{_compact(s['parameters'])}` | "
                f"`{_compact(s['result'])}` | {s['seconds']} |"
            )
    else:
        lines.append("No analysis step was run.")
    lines += ["", "### Tool calls requested by the model", ""]
    if run.calls:
        for i, c in enumerate(run.calls, 1):
            status = "error" if c.is_error else "ok"
            lines.append(f"{i}. `{c.tool}({_compact(c.arguments, 120)})` - {status}, {c.seconds}s")
    else:
        lines.append("None.")
    lines += [
        "",
        "### Software",
        "",
        (
            f"- Language model: `{run.model}` ({run.turns} turns, {run.input_tokens} input and "
            f"{run.output_tokens} output tokens)"
        ),
        f"- Random seed: {prov.get('seed')}",
        f"- Python {env.get('python')} on {env.get('platform')}",
        "- Packages: " + ", ".join(f"{k} {v}" for k, v in (env.get("packages") or {}).items()),
        "",
        f"Report written {datetime.now(UTC).isoformat(timespec='seconds')}.",
        "",
    ]
    return "\n".join(lines)
