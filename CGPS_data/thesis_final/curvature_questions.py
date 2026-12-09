"""Curvature and plaque in three settings, one forest plot per outcome (any plaque, obstructive plaque).

    python CGPS_data/thesis_final/curvature_questions.py [--bl-rows DIR] [--ct-rows DIR] [--ct-rows-plaque DIR]
                                                         [--nodes 30] [--out MD]
    python CGPS_data/thesis_final/curvature_questions.py --check   # simulated data, needs no data

Written 2026-12-09 (user: "make 2 plots with only the 3 association questions. curvature. plaque free to
obstruction. plaque to obstruction and cross sectional. one where outcome is plaque development and one where
outcome is obstruction. make forrest plots"). Exploratory, not prespecified; run after the corrected outcome arrived.

Every question is the extended curvature model of s06 (segment-level logistic GLMM, person random intercept, nine
segment intercepts + the six risk factors [+ log follow-up] + curvature per SD within segment), fitted on its own rows;
the curvature OR per SD with its Wald 95% CI and the LR test against the model without curvature (q = 1).

    question            rows                                          outcome: obstruction       outcome: plaque
    cross-sectional     baseline scans (curvature_bl_fu.scan_rows):   segment moderate or worse  segment minimal or
                        every scan plaque-free or with plaque in the  in the same scan (the      worse in the same scan
                        nine segments; no follow-up term              _obstructive_vs_not part A)
    plaque-free -> FU   the plaque-free cohort (helpers.cohort,       segment moderate or worse  segment minimal or
                        s06.analysis_rows; curvature_bl_fu part B)    at FU (the thesis model)   worse at FU
    plaque -> FU        the secondary cohort (BL plaque, no segment   segment moderate or worse  segment minimal or
                        moderate or worse; helpers.cohort "plaque")   at FU (s06 --rows-plaque)  worse at FU, only the
                                                                                                 segments plaque-free at
                                                                                                 BL (new plaque)
In the plaque cohort "plaque development" is new plaque in a segment without plaque at baseline: a segment that
already has plaque has the outcome by definition, so those rows are left out of the plaque version only.

Mild or worse (2026-12-09, user: "do it also for mild or worse"): a third outcome and plot, segment graded mild or
worse; cross-sectional mild or worse vs not (every scan), plaque-free -> FU as above, and in the plaque cohort the
segments none or minimal at BL. The plaque cohort's rule for every outcome: the segments already graded the outcome
grade or worse at BL are left out (none are for obstruction, which the cohort excludes at BL).

Inputs: the BL feature rows of curvature_bl_fu.py (--bl-rows, default curvature_bl_fu/baseline_features.csv), the s04
cohort rows of the plaque-free cohort (--ct-rows, default cohort_tables) and of the plaque cohort (--ct-rows-plaque,
default cohort_tables_plaque). Writes curvature_questions.md and the forest plots curvature_questions_plaque,
curvature_questions_mild and curvature_questions_obstructive (.pdf, .png) beside it: aggregates only, exact counts.

Caveat (also in the report): in the cross-sectional question the curvature is measured on the scan that has the
plaque, so the plaque can move the centerline and so the curvature. No question is causal.
"""

import argparse
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import curvature_bl_fu as cb
import helpers
import s06_association_prediction as s06
from helpers import MODERATE, SEGS

OUTCOMES = {"plaque": ("Plaque development (minimal or worse)", 1),
            "mild": ("Mild or worse", helpers.MILD),
            "obstructive": ("Obstruction (moderate or worse)", MODERATE)}

QUESTIONS = {"cross": "Cross-sectional: baseline scan",
             "free": "Plaque-free at baseline → follow-up",
             "plaque": "Plaque at baseline → follow-up"}

ROW_TEXT = {("cross", "plaque"): "segment with plaque vs none, same scan",
            ("cross", "obstructive"): "segment moderate or worse vs not, same scan",
            ("free", "plaque"): "segment with plaque at follow-up",
            ("free", "obstructive"): "segment moderate or worse at follow-up",
            ("cross", "mild"): "segment mild or worse vs not, same scan",
            ("free", "mild"): "segment mild or worse at follow-up",
            ("plaque", "mild"): "segment mild or worse at follow-up, none or minimal at baseline",
            ("plaque", "plaque"): "new plaque in a segment plaque-free at baseline",
            ("plaque", "obstructive"): "segment moderate or worse at follow-up"}


# ---------------------------------------------------------------- rows

def cross_rows(bl, have, FA, rank):
    """(P, C) of the cross-sectional question: every BL scan plaque-free or with plaque in the nine segments
    (curvature_bl_fu.scan_rows, group rank 1), y = segment graded rank or worse in that scan."""
    cb.KIND.clear()
    cb.KIND.update(min_rank=rank, group_rank=1, word="plaque" if rank == 1 else "obstructive")
    _, P, C, _ = cb.scan_rows(bl, have, FA)
    return P, C


def cohort_rows(bl, fu, have, F, which, rank, below=False):
    """(P, C) of a follow-up question: the curvature model rows of s06 in the cohort which (plaque_free, plaque),
    outcome graded rank or worse at FU; below leaves out the segments already graded rank or worse at BL (an ungraded
    BL segment stays, as in helpers.cohort)."""
    _, P, S = helpers.cohort(bl, fu, have, F, which, min_rank=rank)
    C, _, _ = s06.analysis_rows(P, S)
    if below:
        R = helpers.ranks(bl.reindex(C["id"].unique()), SEGS)
        C = C[[not R.at[i, sg] >= rank for i, sg in zip(C["id"], C["seg"])]]
    return P, cb.sorted_rows(C[["id", "seg", "T", "y"]])


# ---------------------------------------------------------------- model

def fit(C, P, followup, nodes):
    """The curvature OR per SD (Wald) and the LR test (q = 1) of one question, with its counts; or None."""
    y, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    n = {"people": int(C["id"].nunique()), "rows": len(C), "events": int(y.sum()),
         "people with": int(C.groupby("id")["y"].max().sum())}
    if not s06.enough(y):
        return n
    fits = {}
    for m in ("base", "extended"):
        X, names = cb.design(C, P, m, followup=followup)
        fits[m] = s06.fit_glmm(X, y, ids, nodes) | {"names": names}
    f = fits["extended"]
    k = f["names"].index(cb.CURV)
    lr, p = helpers.lr_test(fits["base"], f, 1)
    return n | {"b": float(f["beta"][k]), "se": float(f["se"][k]), "lr": lr, "p": p}


# ---------------------------------------------------------------- plot and report

def plot(res, outcome, path):
    """Forest plot of the three questions for one outcome: curvature OR per SD (Wald 95% CI), log axis; the counts and
    the LR p beside each row. path.pdf and path.png."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    from figure_colours import INK, INK2
    fig, ax = plt.subplots(figsize=(6.3, 2.2), constrained_layout=True)
    keys = list(QUESTIONS)
    los, his = [], []
    for y, q in enumerate(keys):
        r = res[q]
        if "b" not in r:
            ax.text(1, y, "too few events", ha="center", va="center", fontsize=8, color=INK2)
            continue
        lo, hi = np.exp(r["b"] - 1.96 * r["se"]), np.exp(r["b"] + 1.96 * r["se"])
        los.append(lo)
        his.append(hi)
        ax.errorbar(np.exp(r["b"]), y, xerr=[[np.exp(r["b"]) - lo], [hi - np.exp(r["b"])]], fmt="o", ms=4,
                    lw=1.1, capsize=0, color=INK)
    ax.axvline(1, color=INK2, lw=0.8)
    ax.set_xscale("log")
    lo_x = min(los + [0.5]) / 1.15
    hi_x = max(his + [2.0]) * 1.15
    ax.set_xlim(lo_x, hi_x)
    ax.xaxis.set_major_locator(FixedLocator([v for v in (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 10)
                                             if lo_x <= v <= hi_x]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    ax.set_yticks(range(len(keys)))
    ax.set_yticklabels([f"{QUESTIONS[q]}\n{ROW_TEXT[(q, outcome)]}".replace("\u2192", "$\\rightarrow$") for q in keys],
                       fontsize=7.5)  # cmr10 has no arrow glyph
    ax.set_ylim(len(keys) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", labelsize=8)
    for y, q in enumerate(keys):
        r = res[q]
        txt = f"{r['events']} of {r['rows']} segments"
        if "b" in r:
            txt = f"{helpers.or_ci(r['b'], r['se'])}\n{txt}, LR p = {r['p']:.2g}"
        ax.text(1.02, y, txt, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7.5,
                color=INK2, linespacing=1.2, clip_on=False)
    ax.set_xlabel("Curvature odds ratio per SD (95% CI)", fontsize=8.5, color=INK2)
    ax.set_title(OUTCOMES[outcome][0], fontsize=9, color=INK)
    helpers.style(ax)
    files = [Path(f"{path}.pdf"), Path(f"{path}.png")]
    fig.savefig(files[0], bbox_inches="tight")
    fig.savefig(files[1], dpi=200, bbox_inches="tight")
    plt.close(fig)
    return files


def report(res):
    L = ["# Curvature and plaque in three settings\n",
         "Extended curvature model of s06 per question (segment-level logistic GLMM, person random intercept, segment "
         "intercepts + six risk factors [+ log follow-up] + curvature per SD within segment); curvature OR per SD with "
         "Wald 95% CI, LR test q = 1. Exact counts. Exploratory (2026-12-09), not prespecified. Plots: "
         "curvature_questions_plaque, _mild and _obstructive (.pdf, .png).\n"]
    for o, (title, _) in OUTCOMES.items():
        L += [f"## {title}\n"]
        L += helpers.md_table(["question", "outcome", "participants", "segment rows", "with the outcome",
                               "participants with it", "curvature OR per SD (95% CI)", "LR p (q = 1)"],
                              [(QUESTIONS[q], ROW_TEXT[(q, o)], r["people"], r["rows"], r["events"], r["people with"],
                                helpers.or_ci(r["b"], r["se"]) if "b" in r else "too few events",
                                f"{r['p']:.3g}" if "b" in r else "")
                               for q, r in res[o].items()])
    L += ["Caveat: in the cross-sectional question the curvature is measured on the scan that has the plaque; plaque "
          "narrows the lumen and can move the centerline skeletonised from it. In the plaque cohort each outcome "
          "keeps the segments graded below it at baseline (plaque development: new plaque in a segment plaque-free at "
          "baseline; mild or worse: none or minimal at baseline). No question is causal.\n"]
    return "\n".join(L)


# ---------------------------------------------------------------- checks (no data)

def check():
    rng = np.random.default_rng(4)
    res = {}
    for o in OUTCOMES:
        res[o] = {}
        for q, (effect, followup) in {"cross": (0.3, False), "free": (-0.5, True), "plaque": (0.0, True)}.items():
            P, C = cb._simulated(rng, m=400, effect=effect, followup=followup)
            r = res[o][q] = fit(C, P, followup, nodes=15)
            assert abs(r["b"] - effect) < 4 * r["se"], (q, r)
    bl, fu, have, F = helpers.synthetic()
    P, C = cohort_rows(bl, fu, have, F, "plaque_free", 1)
    assert C["y"].notna().all() and C["T"].notna().all()
    bl2 = bl.copy()
    for s in SEGS:
        bl2[f"ct_cag_{s}_stenosis"] = "none"
    bl2.loc[bl2.index[:5], "ct_cag_plad_stenosis"] = "minimal"
    _, C_all = cohort_rows(bl2, fu, have, F, "plaque_free", 1)
    _, C_new = cohort_rows(bl2, fu, have, F, "plaque_free", 1, below=True)
    assert len(C_new) == len(C_all) - int(((C_all["seg"] == "plad") & C_all["id"].isin(bl2.index[:5])).sum())
    text = report(res)
    assert text.count("## ") == 3 and "new plaque" in text
    with tempfile.TemporaryDirectory() as d:
        for o in OUTCOMES:
            assert all(f.stat().st_size > 0 for f in plot(res[o], o, Path(d) / f"curvature_questions_{o}"))
    print(text)
    print("all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated data, no data")
    ap.add_argument("--bl-rows", default=None, help="folder of curvature_bl_fu.py's baseline_features.csv")
    ap.add_argument("--ct-rows", default=None, help="s04 cohort rows of the plaque-free cohort")
    ap.add_argument("--ct-rows-plaque", default=None, help="s04 cohort rows of the plaque cohort")
    ap.add_argument("--nodes", type=int, default=30)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "curvature_questions.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    out_dir = Path(helpers.OUT_DIR)
    FA = pd.read_csv(Path(args.bl_rows or out_dir / "curvature_bl_fu") / "baseline_features.csv", dtype={"id": str})
    have_free, F_free = helpers.load_rows(args.ct_rows or out_dir / "cohort_tables")
    have_pl, F_pl = helpers.load_rows(args.ct_rows_plaque or out_dir / "cohort_tables_plaque")
    bl, fu = helpers.cohort_sheets()
    have_bl = helpers.tracer_ids()
    res = {}
    for o, (_, rank) in OUTCOMES.items():
        res[o] = {"cross": fit(*reversed(cross_rows(bl, have_bl, FA, rank)), False, args.nodes),
                  "free": fit(*reversed(cohort_rows(bl, fu, have_free, F_free, "plaque_free", rank)), True,
                              args.nodes),
                  "plaque": fit(*reversed(cohort_rows(bl, fu, have_pl, F_pl, "plaque", rank, below=True)),
                                True, args.nodes)}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    text = report(res)
    out.write_text(text, encoding="utf-8")
    files = [f for o in OUTCOMES for f in plot(res[o], o, out.with_name(f"curvature_questions_{o}"))]
    print(text)
    print(f"written to {out}; figures: {', '.join(str(f) for f in files)}")


if __name__ == "__main__":
    sys.exit(main())
