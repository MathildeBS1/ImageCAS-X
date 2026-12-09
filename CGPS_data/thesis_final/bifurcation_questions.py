"""The bifurcation features and plaque in three settings, one forest plot per outcome (any, mild, obstructive).

    python CGPS_data/thesis_final/bifurcation_questions.py [--bl-rows DIR] [--ct-rows DIR] [--ct-rows-plaque DIR]
                                                           [--out MD]
    python CGPS_data/thesis_final/bifurcation_questions.py --check   # simulated data, needs no data

Written 2026-12-09 (user: "fit it only with the assymetry and the angle and the interaction. two different models with
the outcome being the same as in curvature"), beside curvature_questions.py. Exploratory, not prespecified; run after
the corrected outcome arrived.

Two person-level logistic GLMs of s06 (bif_design), one row per participant, outcome plaque in the proximal LAD or
proximal LCx (both graded, as bif_y):
    bifurcation   intercept + the six risk factors [+ log follow-up] + angle per SD + |a| per SD (not centred)
                  LR test against the model without them, q = 2
    interaction   + signed a per SD (not centred) + angle x signed a       LR test against the bifurcation model, q = 2
ORs per SD with Wald 95% CI.

The settings and outcomes are those of curvature_questions.py:
    cross-sectional     BL scans plaque-free or with plaque in the nine segments (helpers.groups, rank 1), the BL
                        grade of the pLAD and pLCx; no follow-up term; a plaque-free scan has y = 0
    plaque-free -> FU   the bifurcation rows of s06 (helpers.cohort, s06.analysis_rows), the FU grade
    plaque -> FU        the same in the plaque cohort; participants whose pLAD or pLCx already has the outcome grade at
                        BL are left out (for obstruction none are: the cohort excludes it at BL)
    outcomes            plaque development (minimal or worse), mild or worse, obstruction (moderate or worse)

Inputs as curvature_questions.py: curvature_bl_fu's baseline_features.csv (--bl-rows), the s04 rows of both cohorts
(--ct-rows, --ct-rows-plaque). Writes bifurcation_questions.md and the forest plots bifurcation_questions_plaque,
_mild and _obstructive (.pdf, .png) beside it: the bifurcation model (left) and the interaction model (right), the
three settings one under the other. Aggregates only, exact counts. Caveat: in the cross-sectional setting the features
are measured on the scan that has the plaque. No setting is causal.
"""

import argparse
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import helpers
import s06_association_prediction as s06
from curvature_questions import OUTCOMES, QUESTIONS
from helpers import BIF_SEGS

MODELS = {"extended": ("Bifurcation model", ["angle (per SD)", "|a| (per SD)"]),
          "signed": ("Interaction model", ["angle (per SD)", "|a| (per SD)", "signed a (per SD)", "angle x signed a"])}

TERM_LABEL = {"angle (per SD)": "angle", "|a| (per SD)": "$|a|$", "signed a (per SD)": "signed $a$",
              "angle x signed a": r"angle $\times$ signed $a$"}


# ---------------------------------------------------------------- rows

def cross_rows(bl, have, FA, rank):
    """Participants of the cross-sectional setting: BL scan plaque-free or with plaque in the nine segments, tracer
    files, risk factors, angle and a; y = pLAD or pLCx graded rank or worse in the BL scan (both graded)."""
    _, D = helpers.groups(bl, have, 1, "plaque")
    R = helpers.ranks(bl.loc[D.index], BIF_SEGS)
    y = (R >= rank).any(axis=1).astype(float).where(R.notna().all(axis=1))
    y[D["clean"] == 1] = 0.0
    F = FA.assign(id=FA["id"].astype(str)).drop_duplicates("id").set_index("id")
    B = D.assign(bif_y=y, years=np.nan).join(F[["angle", "asym"]], how="inner")
    return B.dropna(subset=["angle", "asym", "bif_y"])


def cohort_rows(bl, fu, have, F, which, rank, below=False):
    """The bifurcation rows of s06 in the cohort which, outcome graded rank or worse at FU; below leaves out the
    participants whose pLAD or pLCx is graded rank or worse at BL."""
    _, P, S = helpers.cohort(bl, fu, have, F, which, min_rank=rank)
    _, B, _ = s06.analysis_rows(P, S)
    if below:
        B = B[~(helpers.ranks(bl.loc[B.index], BIF_SEGS) >= rank).any(axis=1)]
    return B


# ---------------------------------------------------------------- models

def design(B, model, followup):
    X, names = s06.bif_design(B, model)
    if not followup:
        k = names.index("log follow-up")
        X, names = np.delete(X, k, axis=1), names[:k] + names[k + 1:]
    return X, names


def fit(B, followup):
    """The two models of one setting: counts, ORs per term and the two LR tests (q = 2); or only the counts."""
    y = B["bif_y"].to_numpy(float)
    out = {"n": len(B), "events": int(y.sum())}
    if not s06.enough(y):
        return out
    fits = {}
    for m in ("base", "extended", "signed"):
        X, names = design(B, m, followup)
        fits[m] = helpers.fit_glm(X, y) | {"names": names}
    for m, (_, terms) in MODELS.items():
        f = fits[m]
        out[m] = {t: (float(f["beta"][f["names"].index(t)]), float(f["se"][f["names"].index(t)])) for t in terms}
    out["p extended"] = helpers.lr_test(fits["base"], fits["extended"], 2)[1]
    out["p signed"] = helpers.lr_test(fits["extended"], fits["signed"], 2)[1]
    return out


# ---------------------------------------------------------------- plot and report

def plot(res, outcome, path):
    """Bifurcation model (left) and interaction model (right): per setting a header row (events, LR p) and one row
    per term, OR per SD with Wald 95% CI on a log axis. path.pdf and path.png."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    from figure_colours import INK, INK2
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 4.4), constrained_layout=True)
    for ax, (m, (title, terms)) in zip(axes, MODELS.items()):
        labels, bold, pts = [], [], []
        for q in QUESTIONS:
            r = res[q]
            head = f"{QUESTIONS[q]}\n{r['events']} of {r['n']}"
            head += f", LR p = {r['p ' + m]:.2g}" if m in r else ", too few events"
            labels.append(head.replace("→", r"$\rightarrow$"))
            bold.append(True)
            for t in terms:
                labels.append(TERM_LABEL[t])
                bold.append(False)
                if m in r:
                    pts.append((len(labels) - 1, *r[m][t]))
            pad = len(MODELS["signed"][1]) - len(terms)  # the same block height in both panels, so they line up
            labels += [""] * pad
            bold += [False] * pad
        for y, b, se in pts:
            if np.isfinite(se) and se < 20:
                ax.errorbar(np.exp(b), y, xerr=[[np.exp(b) - np.exp(b - 1.96 * se)], [np.exp(b + 1.96 * se) - np.exp(b)]],
                            fmt="o", ms=3.5, lw=1.0, capsize=0, color=INK)
        ax.axvline(1, color=INK2, lw=0.8)
        ax.set_xscale("log")
        ok = [(b, se) for _, b, se in pts if np.isfinite(se) and se < 20]
        lo_x = min([np.exp(b - 1.96 * se) for b, se in ok] + [0.5]) / 1.15
        hi_x = max([np.exp(b + 1.96 * se) for b, se in ok] + [2.0]) * 1.15
        ax.set_xlim(lo_x, hi_x)
        ax.xaxis.set_major_locator(FixedLocator([v for v in (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 10, 20)
                                                 if lo_x <= v <= hi_x]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=7)
        for tick, b in zip(ax.get_yticklabels(), bold):
            tick.set_color(INK if b else INK2)
        ax.set_ylim(len(labels) - 0.5, -0.7)
        ax.tick_params(axis="y", length=0)
        ax.tick_params(axis="x", labelsize=7.5)
        ax.set_xlabel("Odds ratio per SD (95% CI)", fontsize=8, color=INK2)
        ax.set_title(title, fontsize=8.5, color=INK)
        helpers.style(ax)
    fig.suptitle(f"{OUTCOMES[outcome][0]} in the proximal LAD or LCx", fontsize=9, color=INK)
    files = [Path(f"{path}.pdf"), Path(f"{path}.png")]
    fig.savefig(files[0], bbox_inches="tight")
    fig.savefig(files[1], dpi=200, bbox_inches="tight")
    plt.close(fig)
    return files


def report(res):
    L = ["# The bifurcation features and plaque in three settings\n",
         "Person-level logistic GLMs of s06; outcome in the proximal LAD or proximal LCx (both graded). Bifurcation "
         "model: six risk factors [+ log follow-up] + angle + |a| (LR q = 2 against the risk factors); interaction "
         "model: + signed a + angle x signed a (LR q = 2 against the bifurcation model). ORs per SD with Wald 95% CI. "
         "Exact counts. Exploratory (2026-12-09), not prespecified. Plots: bifurcation_questions_plaque, _mild and "
         "_obstructive (.pdf, .png).\n"]
    for o, (title, _) in OUTCOMES.items():
        L += [f"## {title}\n"]
        rows = []
        for q, r in res[o].items():
            for m, (name, terms) in MODELS.items():
                cells = [helpers.or_ci(*r[m][t]) if m in r and t in terms else "" for t in MODELS["signed"][1]]
                p = f"{r['p ' + m]:.3g}" if m in r else "too few events"
                rows.append((QUESTIONS[q], name, f"{r['events']} of {r['n']}", *cells, p))
        L += helpers.md_table(["setting", "model", "with the outcome", *MODELS["signed"][1], "LR p (q = 2)"], rows)
    L += ["The cross-sectional setting measures the features on the scan that has the plaque. In the plaque cohort, "
          "participants whose pLAD or pLCx already has the outcome grade at baseline are left out. No setting is "
          "causal.\n"]
    return "\n".join(L)


# ---------------------------------------------------------------- checks (no data)

def _simulated(rng, n=1500, angle_effect=0.5, followup=True):
    B = pd.DataFrame({"age": rng.normal(58, 9, n), "sbp": rng.normal(134, 18, n), "tc": rng.normal(5.5, 1, n),
                      "hdl": rng.normal(1.6, 0.5, n), "male": rng.integers(0, 2, n).astype(float),
                      "smoking": rng.integers(0, 2, n).astype(float), "angle": rng.normal(80, 20, n),
                      "asym": rng.normal(0, 0.2, n), "years": rng.uniform(8, 12, n) if followup else np.nan},
                     index=[str(i) for i in range(n)])
    eta = -1.5 + angle_effect * (B["angle"] - 80) / 20
    B["bif_y"] = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
    return B


def check():
    rng = np.random.default_rng(6)
    res = {}
    for o in OUTCOMES:
        res[o] = {q: fit(_simulated(rng, followup=q != "cross"), q != "cross") for q in QUESTIONS}
        for q, r in res[o].items():
            b, se = r["extended"]["angle (per SD)"]
            assert abs(b - 0.5) < 4 * se, (q, b, se)
            assert set(r["signed"]) == set(MODELS["signed"][1])
    bl, fu, have, F = helpers.synthetic()
    B = cohort_rows(bl, fu, have, F, "plaque_free", helpers.MODERATE)
    assert B["bif_y"].notna().all() and B["angle"].notna().all() and (B["years"] > 0).all()
    bl2 = bl.copy()
    for s in helpers.SEGMENTS:
        bl2[f"ct_cag_{s}_stenosis"] = "none"
    bl2.loc[B.index[:3], "ct_cag_pcx_stenosis"] = "mild"
    assert len(cohort_rows(bl2, fu, have, F, "plaque_free", helpers.MILD, below=True)) == \
        len(cohort_rows(bl2, fu, have, F, "plaque_free", helpers.MILD)) - 3
    text = report(res)
    assert text.count("## ") == 3 and "Interaction model" in text
    with tempfile.TemporaryDirectory() as d:
        for o in OUTCOMES:
            assert all(f.stat().st_size > 0 for f in plot(res[o], o, Path(d) / f"bifurcation_questions_{o}"))
    print(text)
    print("all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated data, no data")
    ap.add_argument("--bl-rows", default=None, help="folder of curvature_bl_fu.py's baseline_features.csv")
    ap.add_argument("--ct-rows", default=None, help="s04 cohort rows of the plaque-free cohort")
    ap.add_argument("--ct-rows-plaque", default=None, help="s04 cohort rows of the plaque cohort")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "bifurcation_questions.md"))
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
    res = {o: {"cross": fit(cross_rows(bl, have_bl, FA, rank), False),
               "free": fit(cohort_rows(bl, fu, have_free, F_free, "plaque_free", rank), True),
               "plaque": fit(cohort_rows(bl, fu, have_pl, F_pl, "plaque", rank, below=True), True)}
           for o, (_, rank) in OUTCOMES.items()}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    text = report(res)
    out.write_text(text, encoding="utf-8")
    files = [f for o in OUTCOMES for f in plot(res[o], o, out.with_name(f"bifurcation_questions_{o}"))]
    print(text)
    print(f"written to {out}; figures: {', '.join(str(f) for f in files)}")


if __name__ == "__main__":
    sys.exit(main())
