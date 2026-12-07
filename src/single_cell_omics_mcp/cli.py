"""Command line entry point.

uv run single-cell-omics all        # everything, end to end
uv run single-cell-omics download   # fetch and verify the dataset
uv run single-cell-omics run        # pipeline + foundation-model comparison -> results/
uv run single-cell-omics ask "..."  # one question through the agent -> results/reports/
uv run single-cell-omics eval       # score the agent on the fixed question set
"""

from __future__ import annotations

import argparse
import asyncio
import json
import sys
import time
import warnings

from .config import DEFAULTS, KIDNEY, results_dir

DEFAULT_QUESTION = (
    "Is the recorded sex of every donor consistent with their gene expression, and how many "
    "genes differ between male and female donors in proximal tubule cells in the default "
    "donor-level comparison? Report the total number of significant genes as the value."
)


def cmd_download(_args) -> int:
    from .data import download_dataset

    path = download_dataset(KIDNEY)
    print(f"Dataset ready and checksum verified: {path}")
    return 0


def _precision_recall(adata, flag_key: str, label: str) -> dict:
    truth = (adata.obs["cell_type"].astype(str) == label).to_numpy()
    flag = adata.obs[flag_key].to_numpy().astype(bool)
    tp = int((truth & flag).sum())
    return {
        "n_flagged": int(flag.sum()),
        "n_reference": int(truth.sum()),
        "precision": tp / max(int(flag.sum()), 1),
        "recall": tp / max(int(truth.sum()), 1),
    }


def _variant(
    name: str,
    base_table,
    qc: dict | None = None,
    clustering: dict | None = None,
    de: dict | None = None,
    doublets: bool = True,
) -> dict:
    """Rerun with one setting changed and compare with the default result."""
    from .analysis.figures import spearman
    from .server.session import AnalysisSession

    s = AnalysisSession(doublets=doublets)
    s.load_dataset()
    qc_res = s.run_qc(**(qc or {}))
    cl = s.cluster_cells(**(clustering or {}))
    res = s.sex_differences(**(de or {}))
    table = s.de_table
    base_sig = set(base_table.index[base_table["significant"]])
    sig = set(table.index[table["significant"]])
    by = res.significant_by_chromosome
    return {
        "variant": name,
        "n_cells_after_qc": qc_res.n_cells_after,
        "n_clusters": cl.n_clusters,
        "n_cells_tested": res.n_cells,
        "n_genes_tested": res.n_genes_tested,
        "n_significant": res.n_significant,
        "Y": by.get("Y", 0),
        "X": by.get("X", 0),
        "autosome": by.get("autosome", 0),
        "shared_with_default": len(sig & base_sig),
        "jaccard_with_default": len(sig & base_sig) / max(len(sig | base_sig), 1),
        "log2fc_spearman_with_default": spearman(
            table["log2_fold_change"], base_table["log2_fold_change"]
        ),
    }


SENSITIVITY = [
    ("no mitochondrial filter", {"qc": {"max_pct_mt": 100.0}}),
    ("no doublet removal", {"doublets": False}),
    ("1,000 variable genes", {"clustering": {"n_top_genes": 1000}}),
    ("4,000 variable genes", {"clustering": {"n_top_genes": 4000}}),
    ("20 principal components", {"clustering": {"n_pcs": 20}}),
    ("Leiden resolution 0.5", {"clustering": {"resolution": 0.5}}),
    ("Leiden resolution 2.0", {"clustering": {"resolution": 2.0}}),
    ("cells chosen by authors' labels", {"de": {"cells": "author_labels"}}),
    ("no adjustment for sample type", {"de": {"adjust_for_sample_type": False}}),
    ("sex as recorded in the file", {"de": {"sex_source": "recorded"}}),
]


def cmd_run(args) -> int:
    """Run the full analysis and write results/."""
    from .analysis import figures
    from .server.session import AnalysisSession

    out = results_dir()
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    s = AnalysisSession()
    results: dict = {"dataset": s.load_dataset().model_dump()}
    print(
        f"Loaded {results['dataset']['n_cells']} cells from {results['dataset']['n_donors']} donors"
    )

    check = s.check_donor_sex()
    results["sex_check"] = check.model_dump()
    print(f"Sex check: recorded sex contradicts the data for {check.mismatched or 'no donor'}")
    figures.plot_sex_check(check, out / "sex_check.png")

    results["qc"] = s.run_qc().model_dump()
    print(f"QC kept {results['qc']['n_cells_after']} cells")
    results["clustering"] = s.cluster_cells(compute_umap=True).model_dump()
    print(f"Leiden found {results['clustering']['n_clusters']} clusters")

    n_perm = 0 if args.quick else args.permutations
    print(f"Donor-level sex comparison with {n_perm} label shuffles ...")
    de = s.sex_differences(n_permutations=n_perm, n_cell_level_permutations=0 if args.quick else 5)
    base_table = s.de_table
    results["target_cells"] = {
        "flag": s.flag_target_cells().model_dump(),
        "against_authors_labels": _precision_recall(
            s.adata, "is_proximal_tubule", s.target_cell_type
        ),
    }
    results["sex_differences"] = de.model_dump()
    base_table.to_csv(out / "sex_differences.csv")
    print(f"  {de.n_significant} genes at FDR {de.alpha}: {de.significant_by_chromosome}")
    figures.plot_top_genes(s.adata, de, out / "sex_genes.png")
    figures.plot_calibration(de, out / "calibration.png")

    if not args.quick:
        print("Sensitivity analysis ...")
        rows = [_variant("default", base_table)]
        for name, kwargs in SENSITIVITY:
            rows.append(_variant(name, base_table, **kwargs))
            r = rows[-1]
            print(
                f"  {name}: {r['n_significant']} genes (Y {r['Y']}, X {r['X']}, "
                f"autosome {r['autosome']}), {r['shared_with_default']} shared"
            )
        results["sensitivity"] = rows

    # annotation and embedding comparison
    results["markers"] = s.find_markers(n_genes=5).model_dump()
    results["annotation"] = s.annotate_clusters().model_dump()
    results["annotation_vs_authors"] = s.compare_annotations("marker_annotation").model_dump()
    results["clusters_vs_authors"] = s.compare_annotations("leiden").model_dump()
    c = results["annotation_vs_authors"]
    print(
        f"Marker annotation vs authors: accuracy {c['accuracy']:.3f}, balanced accuracy "
        f"{c['balanced_accuracy']:.3f}, macro-F1 {c['macro_f1']:.3f}"
    )
    figures.plot_umap(s.adata, out / "umap.png")

    if not args.skip_foundation:
        print("Embedding cells with Geneformer (cached after the first run) ...")
        results["embedding_comparison"] = s.compare_embeddings().model_dump()
        for e in results["embedding_comparison"]["scores"]:
            print(f"  {e['embedding']}: macro-F1 {e['macro_f1']:.3f}, accuracy {e['accuracy']:.3f}")

    results["provenance"] = s.provenance().model_dump()
    results["defaults"] = DEFAULTS.__dict__
    results["seconds"] = round(time.time() - t0, 1)
    (out / "results.json").write_text(json.dumps(results, indent=2, default=str))
    print(f"Wrote {out / 'results.json'} and figures in {results['seconds']}s")
    return 0


def _llm_or_none():
    """Model client, or None with a message if credentials are missing."""
    from .agent.claude_api import AnthropicLLM, MissingCredentials

    try:
        return AnthropicLLM()
    except MissingCredentials:
        print(
            "SKIPPED: the agent needs Anthropic credentials and none were found. Set "
            "ANTHROPIC_API_KEY in your environment, or sign in with `ant auth login`, "
            "then rerun.",
            file=sys.stderr,
        )
        return None


def cmd_ask(args) -> int:
    from .agent.claude_api import answer_question
    from .agent.report import render_report

    if getattr(args, "via", "api") == "claude-code":
        from .agent import claude_code

        run = asyncio.run(claude_code.answer_question(args.question))
    else:
        llm = _llm_or_none()
        if llm is None:
            return 2
        run = asyncio.run(answer_question(args.question, llm))
    out = results_dir() / "reports"
    out.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    report = render_report(run)
    (out / f"report-{stamp}.md").write_text(report)
    (out / f"report-{stamp}.json").write_text(json.dumps(run.to_dict(), indent=2, default=str))
    print(report)
    print(f"Saved to {out / f'report-{stamp}.md'}")
    return 0 if run.answer is not None else 1


def cmd_eval(_args) -> int:
    from .agent.evaluation import main_sync, render_eval, run_evaluation

    if getattr(_args, "via", "api") == "claude-code":
        from .agent import claude_code

        summary = asyncio.run(
            run_evaluation(claude_code.ClaudeCodeLLM(), ask=claude_code.answer_question)
        )
    else:
        llm = _llm_or_none()
        if llm is None:
            return 2
        summary = main_sync(llm)
    print(render_eval(summary))
    print(f"Saved to {results_dir() / 'eval'}")
    return 0


def cmd_all(args) -> int:
    cmd_download(args)
    args.skip_foundation, args.quick, args.permutations = False, False, 100
    cmd_run(args)
    args.question = DEFAULT_QUESTION
    if cmd_ask(args) == 2:
        print(
            "Pipeline results are complete; the agent report and the evaluation were not "
            "run (see message above).",
            file=sys.stderr,
        )
        return 2
    return cmd_eval(args)


def main(argv: list[str] | None = None) -> int:
    warnings.filterwarnings("ignore", category=FutureWarning)
    warnings.filterwarnings("ignore", category=UserWarning, module="scanpy")
    parser = argparse.ArgumentParser(
        prog="single-cell-omics",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("download", help="fetch and verify the dataset").set_defaults(fn=cmd_download)
    p_run = sub.add_parser("run", help="pipeline and foundation-model comparison")
    p_run.add_argument(
        "--skip-foundation", action="store_true", help="skip the Geneformer embedding step"
    )
    p_run.add_argument(
        "--permutations",
        type=int,
        default=100,
        help="label shuffles for the calibration check (default 100)",
    )
    p_run.add_argument(
        "--quick", action="store_true", help="skip the label shuffles and the sensitivity analysis"
    )
    p_run.set_defaults(fn=cmd_run)
    p_ask = sub.add_parser("ask", help="answer one question with the agent")
    p_ask.add_argument("question", nargs="?", default=DEFAULT_QUESTION)
    p_ask.set_defaults(fn=cmd_ask)
    p_eval = sub.add_parser("eval", help="score the agent on the fixed question set")
    p_eval.set_defaults(fn=cmd_eval)
    for p in (p_ask, p_eval):
        p.add_argument(
            "--via",
            choices=["api", "claude-code"],
            default="api",
            help="api: our own loop on the Claude API (needs a key). "
            "claude-code: headless Claude Code with the MCP server attached",
        )
    sub.add_parser("all", help="download, run, ask, eval").set_defaults(fn=cmd_all)
    args = parser.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
