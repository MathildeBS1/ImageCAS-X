"""Curvature and obstructive plaque, at baseline and 10 years later, in one report.

    python CGPS_data/thesis_final/curvature_bl_fu.py [--rows DIR] [--ct-rows DIR] [--workers 8] [--limit N]
                                                     [--from-rows] [--nodes 30] [--out MD]
    python CGPS_data/thesis_final/curvature_bl_fu.py --check   # simulated data, needs no data

Written 2026-12-08 (user: "make a script of the association model. that first uses curvature and the other risk
factors if this person has obstructive plaque or is clean from the baseline and in the same md try to predict from a
clean cohort scan if they will develop plaque 10 years later"); the same day: "i dont want prediction just
association and the forrest plots", so no cross-validation). Exploratory, not prespecified; run after the corrected
outcome arrived. Not part of the thesis models.

Both parts use the curvature model of Methods 04 (s06_association_prediction.curv_design, fit_glmm): one row per
participant and segment (the nine LAD, LCx and RCA segments), logit link, person random intercept b ~ N(0, s^2),
fitted by Gauss-Hermite quadrature (--nodes).
    base      9 segment intercepts + the six risk factors (four continuous ones centred and per SD) [+ log follow-up]
    extended  + curvature T (centred and divided by its SD within each segment)        LR test q = 1, OR per SD

  Part A, baseline (cross-sectional, BL visual read only)
    participants  plaque-free at BL (ct_cag_sis == 0 and ct_cag_sss == 0) or with at least one of the nine segments
                  graded moderate or worse at BL (helpers.groups); BL tracer files and the six risk factors. Participants
                  with plaque but no segment moderate or worse are left out. The plaque-free are all plaque-free
                  participants with tracer files, not only those with a FU scan.
    outcome       the segment graded moderate or worse at BL; a plaque-free participant's segments are all 0. A segment
                  with plaque below moderate in a participant with obstructive plaque elsewhere is 0; an ungraded
                  segment is left out.
    covariates    the six risk factors, no follow-up term (no FU).
    features      helpers.participant on the BL tracer tree; rows already saved by s04 cohort (--ct-rows) are reused,
                  the rest computed (s07_secondary_plaque.feature_rows) and saved in --rows.

  Part B, follow-up (the plaque-free cohort)
    the rows, outcome and design of the main curvature model of s06 models (helpers.cohort, s06.analysis_rows):
    plaque-free at BL, gradable FU scan, outcome moderate or worse in the segment at FU, covariates the six risk
    factors and log follow-up. Its LR test is the prespecified curvature test of the thesis, repeated here so both
    parts sit in one report.

Forest plot (curvature_bl_fu_forest.pdf and .png beside the report; aggregates only): every OR per SD of the extended
model with its Wald 95% CI, curvature first and then the six risk factors (log follow-up only in the report), one
marker per part; log OR axis.

Caveats (also in the report): in part A the groups are compared after the disease is present; plaque narrows the
lumen and can move the centerline skeletonised from it, so a curvature difference can be the plaque's effect on the
measurement. Part A selects on the outcome (participants with only non-obstructive plaque are left out), which
inflates s. Neither part is causal.

Writes curvature_bl_fu.md and the forest plot in results/: aggregates only, counts 1-4 shown as <5. Feature rows (individual data)
stay in --rows on the server.
"""


import argparse
import hashlib
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit

import helpers
import s06_association_prediction as s06
from helpers import MIN_CELL, MODERATE, SEGS, count


SEG_ORDER = {s: i for i, s in enumerate(SEGS)}


# ---------------------------------------------------------------- rows (pure pandas, tested by --check)

def sorted_rows(C):
    """Segment rows sorted by participant, then segment (fit_glmm needs each participant's rows together)."""
    return C.assign(o=C["seg"].map(SEG_ORDER)).sort_values(["id", "o"], kind="stable").drop(columns="o") \
            .reset_index(drop=True)


def baseline_rows(bl, have, F):
    """(flow, person table P, segment rows C) of part A. bl indexed by id (helpers.by_id), have the ids with tracer
    files, F the feature rows (helpers.participant). P holds the six risk factors and years = NaN (no follow-up)."""
    flow, D = helpers.groups(bl, have, MODERATE, "obstructive")
    R = helpers.ranks(bl.loc[D.index], SEGS)
    P = D[list(helpers.RISK)].assign(years=np.nan)
    F = F.assign(id=F["id"].astype(str)).drop_duplicates("id").set_index("id")
    rows = []
    for s in SEGS:
        y = (R[s] >= MODERATE).astype(float).where(R[s].notna())
        y[D["clean"] == 1] = 0.0
        T = F[f"T_{s}"].reindex(D.index) if f"T_{s}" in F else pd.Series(np.nan, index=D.index)
        rows.append(pd.DataFrame({"id": D.index.astype(str), "seg": s, "T": T.to_numpy(float),
                                  "y": y.to_numpy(float)}))
    C = pd.concat(rows, ignore_index=True)
    flow["segment rows (participants x nine segments)"] = len(C)
    flow["segment rows left out: ungraded at BL"] = int(C["y"].isna().sum())
    flow["segment rows left out: no curvature"] = int((C["y"].notna() & C["T"].isna()).sum())
    C = C[C["y"].notna() & C["T"].notna()]
    return flow, P, sorted_rows(C)


def followup_rows(bl, fu, have, F):
    """(flow, person table P, segment rows C) of part B: the main curvature model rows of s06."""
    flow, P, S = helpers.cohort(bl, fu, have, F, "plaque_free", min_rank=MODERATE)
    C, _, left = s06.analysis_rows(P, S)
    flow["follow-up of zero or less (left out)"] = left["curvature"]
    return flow, P, sorted_rows(C[["id", "seg", "T", "y"]])


# ---------------------------------------------------------------- models

def design(C, P, model, ref=None, followup=True):
    """(X, names) of the curvature model (s06.curv_design); without the log follow-up column when followup is False."""
    X, names = s06.curv_design(C, P, model, ref)
    if not followup:
        k = names.index("log follow-up")
        X, names = np.delete(X, k, axis=1), names[:k] + names[k + 1:]
    return X, names


def analyse(C, P, followup, nodes=30):
    """Base and extended fit and LR test (q = 1) of one part."""
    y, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    out = {"n": (int(C["id"].nunique()), len(C), int(y.sum()), int(C.groupby("id")["y"].max().sum())),
           "by seg": {s: (int((C["seg"] == s).sum()), int(C.loc[C["seg"] == s, "y"].sum())) for s in SEGS}}
    if not s06.enough(y):
        return out
    fits = {}
    for m in ("base", "extended"):
        X, names = design(C, P, m, followup=followup)
        fits[m] = s06.fit_glmm(X, y, ids, nodes) | {"names": names, "X": X}
    out["fits"] = fits
    out["test"] = (*helpers.lr_test(fits["base"], fits["extended"], 1), 1)
    return out


# ---------------------------------------------------------------- report

CURV = "curvature (per SD)"


def curvature_or(out):
    f = out["fits"]["extended"]
    k = f["names"].index(CURV)
    return helpers.or_ci(f["beta"][k], f["se"][k])


PARTS = {"A": "A. Baseline: obstructive vs plaque-free", "B": "B. Plaque-free at baseline: obstructive at follow-up"}


def plot_forest(outs, folder):
    """Forest plot of the ORs of the extended model (segment intercepts and log follow-up left out), curvature first, one marker
    per part (outs: {part key: analyse output}), Wald 95% CI, log OR axis. Returns the pdf and png paths."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    fits = {k: o["fits"]["extended"] for k, o in outs.items() if "fits" in o}
    if not fits:
        return []
    terms = [CURV] + [nm for nm in dict.fromkeys(n for f in fits.values() for n in f["names"])
                      if nm not in (CURV, "log follow-up") and not nm.startswith("intercept")]
    fig, ax = plt.subplots(figsize=(6.3, 0.3 * len(terms) + 1.2), constrained_layout=True)
    off = {k: (i - (len(fits) - 1) / 2) * 0.25 for i, k in enumerate(fits)}
    for i, (k, f) in enumerate(fits.items()):
        pts = [(y, f["beta"][f["names"].index(nm)], f["se"][f["names"].index(nm)])
               for y, nm in enumerate(terms) if nm in f["names"]]
        y, b, se = map(np.array, zip(*pts))
        ok = np.isfinite(se)
        y, b, se = y[ok], b[ok], se[ok]
        ax.errorbar(np.exp(b), y + off[k], xerr=[np.exp(b) - np.exp(b - 1.96 * se), np.exp(b + 1.96 * se) - np.exp(b)],
                    fmt="o", ms=4, lw=1.1, capsize=0, color=helpers.SERIES[i], label=PARTS[k])
    ax.axvline(1, color=helpers.INK2, lw=0.8)
    ax.set_xscale("log")
    lo_x, hi_x = ax.get_xlim()
    ax.xaxis.set_major_locator(FixedLocator([v for v in (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7, 10, 20)
                                             if lo_x <= v <= hi_x]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    ax.tick_params(axis="x", labelsize=8)
    ax.tick_params(axis="y", length=0)
    ax.set_yticks(range(len(terms)))
    ax.set_yticklabels(terms, fontsize=8)
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.set_ylim(len(terms) - 0.5, -0.6)
    ax.set_xlabel("Odds ratio (95% CI); continuous terms per SD", fontsize=8.5, color=helpers.INK2)
    ax.set_title("Curvature GLMM, outcome a segment moderate or worse", fontsize=8.5, color=helpers.INK)
    try:
        fig.legend(*ax.get_legend_handles_labels(), fontsize=7.5, frameon=False, loc="outside lower center")
    except ValueError:  # matplotlib < 3.7
        ax.legend(fontsize=7, frameon=False, loc="best")
    helpers.style(ax)
    files = [Path(folder) / f"curvature_bl_fu_forest.{ext}" for ext in ("pdf", "png")]
    for f in files:
        fig.savefig(f, dpi=200)
    plt.close(fig)
    return files


def part_text(title, flow, out, outcome):
    n, rows, ev, ev_p = out["n"]
    L = [f"## {title}\n", f"Outcome: {outcome}.\n", "### Participants\n"]
    L += helpers.md_table(["step", "n"], [(k, count(v)) for k, v in flow.items()])
    L += [f"Model rows: {count(n)} participants, {count(rows)} segment rows, {count(ev)} segment rows with the outcome, "
          f"{count(ev_p)} participants with the outcome in at least one segment.\n"]
    L += helpers.md_table(["segment", "rows", "with the outcome"],
                          [(helpers.SEG_LABEL[s], count(r), count(e)) for s, (r, e) in out["by seg"].items()])
    if "fits" not in out:
        return L + [f"Not fitted: fewer than {MIN_CELL} rows with or without the outcome.\n"]
    L += ["### Association\n", s06.test_line("LR test, curvature (base vs extended)", out["test"]), ""]
    L += s06.coef_table(out["fits"]) + [""]
    L += ["Odds ratios conditional on the person random intercept.\n"]
    return L


def report(A, B, script=None):
    code = hashlib.sha256(Path(script).read_bytes()).hexdigest()[:12] if script else "-"
    L = ["# Curvature and obstructive plaque: at baseline and 10 years later\n",
         f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Logit link. Script sha256 {code}. Exploratory "
         "(2026-12-08), not prespecified.\n",
         "Segment-level logistic GLMM with a person random intercept over the nine LAD, LCx and RCA segments; base = "
         "segment intercepts + the six risk factors (+ log follow-up in part B); extended adds curvature per SD "
         "within segment.\n", "## Summary\n"]
    summ = []
    for name, (_, out) in ((PARTS["A"], A), (PARTS["B"], B)):
        if "fits" not in out:
            summ.append((name, count(out["n"][0]), count(out["n"][2]), "not fitted", ""))
            continue
        summ.append((name, count(out["n"][0]), count(out["n"][2]), curvature_or(out), f"{out['test'][1]:.3g}"))
    L += helpers.md_table(["part", "participants", "segment events", "curvature OR per SD (95% CI)", "LR p (q = 1)"],
                          summ)
    L += ["Forest plot of every OR of the extended models: curvature_bl_fu_forest.pdf (and .png).\n"]
    L += ["Caveats: part A compares the groups after the disease is present; plaque narrows the lumen and can move "
          "the centerline skeletonised from it, so a difference there can be the plaque's effect on the measurement. "
          "Part A also leaves out participants with only non-obstructive plaque, which inflates the random-intercept "
          "SD. Part B's LR test is the prespecified curvature test of the thesis. Neither part is causal.\n"]
    L += part_text("A. Baseline: obstructive plaque vs plaque-free (cross-sectional)", A[0], A[1],
                   "segment graded moderate or worse at baseline")
    L += part_text("B. Follow-up: plaque-free at baseline, obstructive plaque at follow-up", B[0], B[1],
                   "segment graded moderate or worse at follow-up (incident obstructive coronary plaque)")
    return "\n".join(L)


# ---------------------------------------------------------------- checks (no data)

def _simulated(rng, m=1200, effect=0.5, sigma=1.0, followup=True):
    """(P, C) with a planted curvature log-OR `effect` per SD and a person random intercept."""
    ids = [f"{i:05d}" for i in range(m)]
    P = pd.DataFrame({"age": rng.normal(58, 9, m), "sbp": rng.normal(134, 18, m), "tc": rng.normal(5.5, 1, m),
                      "hdl": rng.normal(1.6, 0.5, m), "male": rng.integers(0, 2, m).astype(float),
                      "smoking": rng.integers(0, 2, m).astype(float),
                      "years": rng.uniform(8, 12, m) if followup else np.nan}, index=ids)
    b = rng.normal(0, sigma, m)
    C = pd.DataFrame([(i, s) for i in ids for s in SEGS], columns=["id", "seg"])
    C["T"] = rng.normal(0.06, 0.02, len(C))
    z = (C["T"] - 0.06) / 0.02
    eta = -2.5 + effect * z + 0.3 * (C["seg"] == "plad") + np.repeat(b, len(SEGS)) \
        + 0.04 * (C["id"].map(P["age"]) - 58)
    C["y"] = (rng.random(len(C)) < expit(eta)).astype(float)
    return P, sorted_rows(C)


def check_rows():
    bl, fu, have, F = helpers.synthetic(n=120)
    bl = bl.copy()
    for s in helpers.SEGMENTS:
        bl[f"ct_cag_{s}_stenosis"] = "none"
    sick = bl.index[bl["ct_cag_sis"].astype(float) > 0]
    bl.loc[sick[:10], "ct_cag_plad_stenosis"] = "moderate"     # obstructive in the pLAD
    bl.loc[sick[:3], "ct_cag_mlad_stenosis"] = "mild"          # plaque below moderate elsewhere: y = 0
    bl.loc[sick[3], "ct_cag_dcx_stenosis"] = "uneval_motion"   # ungraded: row left out
    bl.loc[sick[10:], "ct_cag_mlad_stenosis"] = "mild"         # only non-obstructive plaque: left out
    flow, P, C = baseline_rows(bl, have, F)
    assert set(C["id"]) <= set(P.index) and P["years"].isna().all()
    assert not set(sick[10:]) & set(C["id"]), "participants with only non-obstructive plaque must be left out"
    assert C.loc[C["id"].isin(sick[:10]) & (C["seg"] == "plad"), "y"].eq(1).all()
    assert C.loc[C["id"].isin(sick[:3]) & (C["seg"] == "mlad"), "y"].eq(0).all()
    assert not ((C["id"] == sick[3]) & (C["seg"] == "dcx")).any(), "an ungraded segment must be left out"
    clean = bl.index[(bl["ct_cag_sis"].astype(float) == 0)]
    assert C.loc[C["id"].isin(clean), "y"].eq(0).all()
    assert C["T"].notna().all() and flow["segment rows left out: ungraded at BL"] == 1
    ids = C["id"].to_numpy()
    assert (s06.starts_of(ids).size == len(set(ids))), "rows must be grouped by participant"
    _, P2, C2 = followup_rows(*helpers.synthetic(n=120))
    assert C2["y"].notna().all() and C2["T"].notna().all() and P2.loc[C2["id"].unique(), "years"].gt(0).all()
    print(f"rows: part A {C['id'].nunique()} participants, {len(C)} rows; part B {C2['id'].nunique()} participants")


def check_models():
    rng = np.random.default_rng(3)
    outs = {}
    for followup in (False, True):
        P, C = _simulated(rng, followup=followup)
        out = analyse(C, P, followup, nodes=20)
        f = out["fits"]["extended"]
        k = f["names"].index(CURV)
        assert ("log follow-up" in f["names"]) == followup
        assert abs(f["beta"][k] - 0.5) < 4 * f["se"][k], (f["beta"][k], f["se"][k])
        assert out["test"][1] < 0.001, out["test"]
        outs["A" if not followup else "B"] = out
        print(f"followup {followup}: curvature OR {curvature_or(out)} (true {np.exp(0.5):.2f}), "
              f"LR p {out['test'][1]:.2g}, s {f['sigma']:.2f} (true 1.00)")
    flow = {"participants": 1200}
    text = report((flow, outs["A"]), (flow, outs["B"]))
    assert "## Summary" in text and "Delta C" not in text
    with tempfile.TemporaryDirectory() as d:
        files = plot_forest(outs, d)
        assert all(f.exists() and f.stat().st_size > 0 for f in files)
    print("report and forest plot built")


def check():
    check_rows()
    check_models()
    print("all checks passed")


# ---------------------------------------------------------------- run

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated checks, no data")
    ap.add_argument("--rows", default=None, help="folder for the part A feature rows (individual data, server only)")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort_tables --rows)")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants of part A")
    ap.add_argument("--from-rows", action="store_true", help="reuse the part A feature rows of an earlier run")
    ap.add_argument("--nodes", type=int, default=30)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "curvature_bl_fu.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    from helpers import OUT_DIR
    from s07_secondary_plaque import feature_rows

    rows = Path(args.rows or Path(OUT_DIR) / "curvature_bl_fu")
    ct_rows = Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables")
    bl, fu = helpers.cohort_sheets()

    have_bl = helpers.tracer_ids()
    _, D = helpers.groups(bl, have_bl, MODERATE, "obstructive")
    if args.from_rows:
        FA = pd.read_csv(rows / "baseline_features.csv", dtype={"id": str})
    else:
        FA = feature_rows(D, ct_rows, args.workers, args.limit)
        rows.mkdir(parents=True, exist_ok=True)
        FA.to_csv(rows / "baseline_features.csv", index=False)
    flowA, PA, CA = baseline_rows(bl, have_bl, FA)
    A = (flowA, analyse(CA, PA, False, args.nodes))

    have, FB = helpers.load_rows(ct_rows)
    flowB, PB, CB = followup_rows(bl, fu, have, FB)
    B = (flowB, analyse(CB, PB, True, args.nodes))

    text = report(A, B, __file__)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    files = plot_forest({"A": A[1], "B": B[1]}, Path(args.out).parent)
    print(f"written to {args.out}; figures: {', '.join(str(f) for f in files)}; part A feature rows in {rows}")


if __name__ == "__main__":
    sys.exit(main())
