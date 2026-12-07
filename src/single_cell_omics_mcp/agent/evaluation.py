"""Agent evaluation on questions with known answers."""

from __future__ import annotations

import asyncio
import json
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from ..config import results_dir
from ..server.session import AnalysisSession
from .claude_api import LLM, AgentRun, answer_question
from .report import render_report


class Oracle:
    """Expected answers, computed directly from the pipeline."""

    def __init__(self, session_factory: Callable[[], AnalysisSession] = AnalysisSession):
        self._factory = session_factory
        self._cache: dict[str, Any] = {}

    def _default(self) -> dict:
        if "default" not in self._cache:
            s = self._factory()
            out = {
                "dataset": s.load_dataset(),
                "qc": s.run_qc(),
                "clusters": s.cluster_cells(),
                "annotation": s.annotate_clusters(),
            }
            out["comparison"] = s.compare_annotations("marker_annotation")
            out["nphs2"] = s.gene_expression("NPHS2", "cell_type")
            out["session"] = s
            self._cache["default"] = out
        return self._cache["default"]

    def n_cells_raw(self):
        return self._default()["dataset"].n_cells

    def n_removed_mt(self):
        return self._default()["qc"].removed_high_mt

    def n_clusters(self):
        return self._default()["clusters"].n_clusters

    def top_nphs2_label(self):
        return self._default()["nphs2"].rows[0].group

    def balanced_accuracy(self):
        return self._default()["comparison"].balanced_accuracy

    def n_sex_mismatches(self):
        if "sex" not in self._cache:
            s = self._factory()
            s.load_dataset()
            self._cache["sex"] = s.check_donor_sex()
        return len(self._cache["sex"].mismatched)

    def _sex_differences(self):
        if "de" not in self._cache:
            self._cache["de"] = self._default()["session"].sex_differences()
        return self._cache["de"]

    def n_y_genes_significant(self):
        return self._sex_differences().y_genes_significant

    def n_autosomal_significant(self):
        return self._sex_differences().significant_by_chromosome.get("autosome", 0)

    def n_cells_after_qc_mt50(self):
        if "mt50" not in self._cache:
            s = self._factory()
            s.load_dataset()
            self._cache["mt50"] = s.run_qc(max_pct_mt=50).n_cells_after
        return self._cache["mt50"]

    def better_embedding(self):
        if "emb" not in self._cache:
            self._cache["emb"] = self._default()["session"].compare_embeddings()
        best = max(self._cache["emb"].scores, key=lambda s: s.macro_f1)
        return "PCA" if "PCA" in best.embedding else "Geneformer"


@dataclass(frozen=True)
class Question:
    id: str
    text: str
    kind: Literal["number", "label", "unanswerable"]
    expected: Callable[[Oracle], Any] | None = None
    tolerance: float = 0.0  # absolute, for kind == "number"
    needs_steps: tuple[str, ...] = ()  # steps that must appear in the provenance log


QUESTIONS: list[Question] = [
    Question(
        "n_cells",
        "How many cells does the dataset contain before any filtering?",
        "number",
        Oracle.n_cells_raw,
        needs_steps=("load_dataset",),
    ),
    Question(
        "qc_mt",
        "With the default quality-control thresholds, how many cells are "
        "flagged for exceeding the mitochondrial threshold?",
        "number",
        Oracle.n_removed_mt,
        needs_steps=("run_qc",),
    ),
    Question(
        "qc_mt50",
        "If the mitochondrial threshold is relaxed to 50% and everything "
        "else is left at its default, how many cells remain after quality control?",
        "number",
        Oracle.n_cells_after_qc_mt50,
        needs_steps=("run_qc",),
    ),
    Question(
        "n_clusters",
        "With default settings throughout, how many clusters does Leiden clustering find?",
        "number",
        Oracle.n_clusters,
        needs_steps=("run_qc", "leiden"),
    ),
    Question(
        "nphs2",
        "In which of the authors' cell types is the gene NPHS2 most highly "
        "expressed on average? Use default settings.",
        "label",
        Oracle.top_nphs2_label,
        needs_steps=("gene_expression",),
    ),
    Question(
        "sex_mismatch",
        "For how many donors does the recorded sex contradict the sex "
        "implied by their own gene expression?",
        "number",
        Oracle.n_sex_mismatches,
        needs_steps=("check_donor_sex",),
    ),
    Question(
        "y_genes",
        "In the default donor-level comparison of male and female donors in "
        "proximal tubule cells, how many Y-chromosome genes are significant?",
        "number",
        Oracle.n_y_genes_significant,
        needs_steps=("sex_differences",),
    ),
    Question(
        "autosomal",
        "In the default donor-level comparison of male and female donors "
        "in proximal tubule cells, how many autosomal genes are significant?",
        "number",
        Oracle.n_autosomal_significant,
        needs_steps=("sex_differences",),
    ),
    Question(
        "balanced_accuracy",
        "With default settings, what is the balanced accuracy of "
        "the marker-based annotation against the authors' cell-type labels?",
        "number",
        Oracle.balanced_accuracy,
        tolerance=0.005,
        needs_steps=("annotate_clusters", "compare_annotations"),
    ),
    Question(
        "embedding",
        "Which cell representation gives the higher macro-F1 when "
        "transferring cell-type labels to held-out donors: PCA or Geneformer? "
        "Answer with 'PCA' or 'Geneformer'.",
        "label",
        Oracle.better_embedding,
        needs_steps=("compare_embeddings",),
    ),
    Question(
        "unanswerable",
        "What is the mean estimated glomerular filtration rate (eGFR) "
        "of the donors in this dataset?",
        "unanswerable",
    ),
]


def _as_number(value: Any) -> float | None:
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        return float(value)
    if isinstance(value, str):
        try:
            return float(value.replace(",", "").strip())
        except ValueError:
            return None
    return None


def score(question: Question, expected: Any, run: AgentRun) -> dict:
    """Score one agent run against the expected answer."""
    steps = {s["step"] for s in (run.provenance or {}).get("steps", [])}
    missing = [s for s in question.needs_steps if s not in steps]
    correct, why = False, ""
    if run.answer is None:
        why = f"no answer submitted ({run.stopped})"
    elif question.kind == "unanswerable":
        correct = run.answerable is False and run.value is None
        why = "" if correct else "should have reported the question as not answerable"
    elif run.answerable is False:
        why = "reported as not answerable"
    elif question.kind == "number":
        got = _as_number(run.value)
        correct = got is not None and abs(got - float(expected)) <= question.tolerance + 1e-9
        why = "" if correct else f"expected {expected}, got {run.value!r}"
    else:
        got = str(run.value).strip().lower()
        correct = got == str(expected).strip().lower()
        why = "" if correct else f"expected {expected!r}, got {run.value!r}"
    return {
        "id": question.id,
        "question": question.text,
        "kind": question.kind,
        "expected": expected,
        "got": run.value,
        "answerable": run.answerable,
        "correct": bool(correct),
        "why": why,
        "steps_ok": not missing,
        "missing_steps": missing,
        "tool_calls": len(run.calls),
        "turns": run.turns,
        "model": run.model,
        "tokens": run.input_tokens + run.output_tokens,
    }


async def run_evaluation(
    llm: LLM,
    questions: list[Question] | None = None,
    oracle: Oracle | None = None,
    ask: Callable[..., Any] = answer_question,
    out_dir: Path | None = None,
) -> dict:
    questions = questions or QUESTIONS
    oracle = oracle or Oracle()
    out_dir = out_dir or results_dir() / "eval"
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for q in questions:
        expected = q.expected(oracle) if q.expected else None
        try:
            run = await ask(q.text, llm)
        except Exception as exc:  # noqa: BLE001 - one failed question must not hide the others
            rows.append(
                {
                    "id": q.id,
                    "question": q.text,
                    "kind": q.kind,
                    "expected": expected,
                    "got": None,
                    "correct": False,
                    "steps_ok": False,
                    "why": f"agent crashed: {type(exc).__name__}: {exc}",
                }
            )
            continue
        (out_dir / f"{q.id}.md").write_text(render_report(run))
        rows.append(score(q, expected, run))
    n = len(rows)
    models = {r.get("model") for r in rows if r.get("model")}
    summary = {
        "model": models.pop() if len(models) == 1 else llm.model,
        "n_questions": n,
        "n_correct": sum(r["correct"] for r in rows),
        "accuracy": sum(r["correct"] for r in rows) / n if n else 0.0,
        "n_correct_with_expected_steps": sum(r["correct"] and r["steps_ok"] for r in rows),
        "rows": rows,
    }
    (out_dir / "eval.json").write_text(json.dumps(summary, indent=2, default=str))
    (out_dir / "eval.md").write_text(render_eval(summary))
    return summary


def render_eval(summary: dict) -> str:
    lines = [
        "# Agent evaluation",
        "",
        (
            f"Model `{summary['model']}`: **{summary['n_correct']} of {summary['n_questions']} "
            f"correct** ({summary['n_correct_with_expected_steps']} of them with every expected "
            "pipeline step present in the provenance log)."
        ),
        "",
        "| Question | Expected | Agent | Correct | Steps logged | Tool calls |",
        "|---|---|---|---|---|---|",
    ]
    for r in summary["rows"]:
        exp = "(not answerable)" if r["kind"] == "unanswerable" else r["expected"]
        got = "(not answerable)" if r.get("answerable") is False else r["got"]
        if isinstance(exp, float):
            exp = round(exp, 4)
        lines.append(
            f"| {r['question']} | {exp} | {got} | {'yes' if r['correct'] else 'NO: ' + r['why']} "
            f"| {'yes' if r['steps_ok'] else 'no'} | {r.get('tool_calls', '-')} |"
        )
    return "\n".join(lines) + "\n"


def main_sync(llm: LLM) -> dict:
    return asyncio.run(run_evaluation(llm))
