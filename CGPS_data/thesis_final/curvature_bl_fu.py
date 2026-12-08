"""Curvature and obstructive plaque: in the baseline scan and 10 years later, one report per version.

    python CGPS_data/thesis_final/curvature_bl_fu.py [--rows DIR] [--ct-rows DIR] [--workers 8] [--limit N]
                                                     [--from-rows] [--nodes 30] [--out MD]
    python CGPS_data/thesis_final/curvature_bl_fu.py --check   # simulated data, needs no data

Written 2026-12-08 (user: "make a script of the association model. that first uses curvature and the other risk
factors if this person has obstructive plaque or is clean from the baseline and in the same md try to predict from a
clean cohort scan if they will develop plaque 10 years later"); the same day: "i dont want prediction just
association and the forrest plots", so no cross-validation; then "include the scans at follow up in the predict
obstructive plaque vs plaque free", as a FU part and a pooled part beside the BL part (user's choice "Both"),
all at segment level; then "also do a version, seperate plot where it is any progression": every part is run a second
time with any plaque (minimal or worse) in place of moderate or worse (KINDS "any"), its own report and forest plot
(suffix _any). In part B, where everyone is plaque-free at BL, any plaque at FU is any progression. Then "update
curvature ... divide up in obstructive vs non obstructive plaque": a third version (KINDS "split", suffix
_obstructive_vs_nonobstructive), still at segment level, on the segments with plaque only: y = 1 moderate or worse,
0 minimal or mild; segments without plaque (and so every plaque-free scan) are left out. In A the plaqued
segments of the BL scan; in B the segments of the plaque-free cohort that had plaque at FU (helpers.ranks on the FU
sheet). Then "also take plaque free, so it is obstructive vs not (all scans enter of the baseline)": the third
version became obstructive vs not (suffix _obstructive_vs_not): every BL scan with plaque in the nine segments or
plaque-free enters with all its segments, y = 1 moderate or worse, 0 none, minimal or mild; its part B is the main
curvature model, as in the obstructive version. Then "remove baseline and follow ups scans and follow ups scans plaque vs free from all": parts A2 (FU scans)
and AB (BL and FU pooled) removed from every version, with the FU curvature they needed (in git history, 03c6a1f).
Then "add the Mundlak split to part A": part A also fits the Mundlak split of s06 (between and within person).
Then "add mundlak split to both a and b": part B fits it too.
Then "make also a curvature model only looking at the lad": parts A and B are fitted a second time on the three
LAD segments alone (pLAD, mLAD, dLAD), with everything else unchanged (parts "A LAD" and "B LAD").
Then "add the quintile plot for part A and B": the share of segment rows with the outcome in each fifth of
curvature (per SD within segment), to see whether the straightest or the most curved segments stand out.
Exploratory, not prespecified; run after the corrected outcome arrived. Not part of the thesis
models.

Every part uses the curvature model of Methods 04 (s06_association_prediction.curv_design, fit_glmm): one row per
segment (the nine LAD, LCx and RCA segments), logit link, person random intercept b ~ N(0, s^2), fitted by
Gauss-Hermite quadrature (--nodes).
    base      9 segment intercepts + the six risk factors (four continuous ones centred and per SD)
              [+ log follow-up (part B)]
    extended  + curvature T (centred and divided by its SD within each segment)        LR test q = 1, OR per SD
    Mundlak   base + the person's mean of the standardised curvatures over their segments in the model and each
              segment's deviation from it (s06 "mundlak"); two ORs per SD, between and within person, no test.
              Only participants with the outcome in some segment have segments with and without it, so the
              within-person OR rests on them.

  Part A, baseline scans (cross-sectional)
    scans         plaque-free at BL (ct_cag_sis == 0 and ct_cag_sss == 0) or at least one of the nine segments graded
                  moderate or worse at BL (helpers.groups on the BL sheet); BL tracer files and the six BL risk
                  factors. Scans with plaque but no segment moderate or worse are left out.
    outcome       the segment graded moderate or worse in that scan; a plaque-free scan's segments are all 0. A segment
                  with plaque below moderate in a scan with obstructive plaque elsewhere is 0; an ungraded segment is
                  left out.
    features      helpers.participant on the BL tracer tree; rows already saved by s04 cohort (--ct-rows) are reused,
                  the rest computed (s07_secondary_plaque.feature_rows) and saved in --rows.
  Part B, follow-up (the plaque-free cohort): the rows, outcome and design of the main curvature model of s06 models
                  (helpers.cohort, s06.analysis_rows): plaque-free at BL, gradable FU scan, outcome moderate or worse
                  in the segment at FU, covariates the six BL risk factors and log follow-up. Its LR test is the
                  prespecified curvature test of the thesis, repeated here so all parts sit in one report.

Quintiles (curvature_bl_fu_quintiles.pdf and .png, and a table per part): the segment rows of each part split into
fifths of curvature standardised within segment (as in the model), the share with the outcome in each fifth with a
Wilson 95% CI; unadjusted, and the CI treats the rows as independent (segments of one participant are not).

LAD only (parts A LAD and B LAD): the same rows, model, Mundlak split and quintiles restricted to the pLAD, mLAD and
dLAD rows (3 segment intercepts, so base 9 and extended 10 coefficients in A, 10 and 11 in B). Most events are in the
LAD; the LCx and RCA segments have few or none.

Forest plot (curvature_bl_fu_forest.pdf and .png beside the report; aggregates only): the ORs of the extended
model with Wald 95% CI, curvature first and then the six risk factors (log follow-up only in the report), one
marker per part; log OR axis.

Caveats (also in the report): in part A the groups are compared after the disease is present; plaque narrows the
lumen and can move the centerline skeletonised from it, so a curvature difference can be the plaque's effect on the
measurement. Part A selects on the outcome (scans with only non-obstructive plaque are left out), which inflates s.
No part is causal.

Writes curvature_bl_fu.md, curvature_bl_fu_any.md, curvature_bl_fu_obstructive_vs_not.md and their forest
plots in results/: aggregates only, counts 1-4 shown as <5. Feature rows (individual data) stay in --rows on the
server.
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


KINDS = {  # min_rank: the grade that makes y = 1; group_rank: the scans that enter (helpers.groups: plaque-free or a
           # segment graded group_rank or worse)
    "obstructive": dict(min_rank=MODERATE, group_rank=MODERATE, word="obstructive",
                        control="plaque-free", plaque="obstructive plaque", grade="moderate or worse", suffix=""),
    "any": dict(min_rank=1, group_rank=1, word="any plaque", control="plaque-free",
                plaque="any plaque", grade="minimal or worse", suffix="_any"),
    "split": dict(min_rank=MODERATE, group_rank=1, word="obstructive",
                  control="not obstructive (plaque-free, minimal or mild)", plaque="obstructive plaque vs not",
                  grade="moderate or worse, vs none, minimal or mild", suffix="_obstructive_vs_not")}


KIND = dict(KINDS["obstructive"])  # the version being run (use)


def use(kind):
    KIND.clear()
    KIND.update(KINDS[kind])


def parts_title(key):
    w, c = KIND["word"], KIND["control"]
    part, *lad = key.split()
    return {"A": f"A. Baseline scans: {w} vs {c}", "B": f"B. Plaque-free at baseline: {w} at follow-up"}[part] \
        + (", LAD only" if lad else "")


PARTS = ("A", "B", "A LAD", "B LAD")


LAD = ("plad", "mlad", "dlad")


COLOURS = {"A": helpers.SERIES[0], "B": helpers.SERIES[1],  # LAD only: the same colour, darker
           "A LAD": helpers.darken(helpers.SERIES[0], 0.45), "B LAD": helpers.darken(helpers.SERIES[1], 0.45)}


# ---------------------------------------------------------------- rows (pure pandas, tested by --check)

def sorted_rows(C):
    """Segment rows sorted by participant, then segment (fit_glmm needs each participant's rows together)."""
    return C.assign(o=C["seg"].map(SEG_ORDER)).sort_values(["id", "o"], kind="stable").drop(columns="o") \
            .reset_index(drop=True)


def scan_rows(sheet, have, F):
    """(flow, person table P, segment rows C) of the BL scans: plaque-free or with a segment graded
    KIND["group_rank"] or worse in that scan; y = segment graded KIND["min_rank"] or worse.
    sheet indexed by id (helpers.by_id), have the ids with BL tracer files, F the feature rows (T_<seg>).
    P holds the six BL risk factors and years = NaN (no follow-up term)."""
    flow, D = helpers.groups(sheet, have, KIND["group_rank"],
                             "plaque" if KIND["group_rank"] < KIND["min_rank"] else KIND["word"])
    R = helpers.ranks(sheet.loc[D.index], SEGS)
    P = D[list(helpers.RISK)].assign(years=np.nan)
    F = F.assign(id=F["id"].astype(str)).drop_duplicates("id").set_index("id")
    rows = []
    for s in SEGS:
        y = (R[s] >= KIND["min_rank"]).astype(float).where(R[s].notna())
        y[D["clean"] == 1] = 0.0
        T = F[f"T_{s}"].reindex(D.index) if f"T_{s}" in F else pd.Series(np.nan, index=D.index)
        rows.append(pd.DataFrame({"id": D.index.astype(str), "seg": s, "T": T.to_numpy(float),
                                  "y": y.to_numpy(float), "rank": R[s].to_numpy(float)}))
    C = pd.concat(rows, ignore_index=True)
    flow["segment rows (scans x nine segments)"] = len(C)
    flow["segment rows left out: ungraded in the BL read"] = int(C["y"].isna().sum())
    flow["segment rows left out: no curvature"] = int((C["y"].notna() & C["T"].isna()).sum())
    C = C[C["y"].notna() & C["T"].notna()]
    return flow, P, sorted_rows(C.drop(columns="rank"))


def lad_rows(C):
    """The rows of C in the three LAD segments."""
    return C[C["seg"].isin(LAD)].reset_index(drop=True)


def lad_flow(C):
    """Participant flow of a LAD-only part: what is left of the part's rows."""
    L = lad_rows(C)
    return {"segment rows of the part": len(C), "segment rows in the LAD (pLAD, mLAD, dLAD)": len(L),
            "participants with a LAD row": L["id"].nunique()}


def followup_rows(bl, fu, have, F):
    """(flow, person table P, segment rows C) of part B: the main curvature model rows of s06."""
    flow, P, S = helpers.cohort(bl, fu, have, F, "plaque_free", min_rank=KIND["min_rank"])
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


def analyse(C, P, followup, nodes=30, mundlak=False):
    """Base and extended fit and LR test (q = 1) of one part; with mundlak also the Mundlak split."""
    y, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    out = {"n": (int(C["id"].nunique()), len(C), int(y.sum()), int(C.groupby("id")["y"].max().sum())),
           "by seg": {s: (int((C["seg"] == s).sum()), int(C.loc[C["seg"] == s, "y"].sum())) for s in SEGS
                      if s in set(C["seg"])}}
    out["quintiles"] = quintiles(C)
    if not s06.enough(y):
        return out
    fits = {}
    for m in ("base", "extended"):
        X, names = design(C, P, m, followup=followup)
        fits[m] = s06.fit_glmm(X, y, ids, nodes) | {"names": names, "X": X}
    out["fits"] = fits
    out["test"] = (*helpers.lr_test(fits["base"], fits["extended"], 1), 1)
    if mundlak:
        X, names = design(C, P, "mundlak", followup=followup)
        out["mundlak"] = s06.fit_glmm(X, y, ids, nodes) | {"names": names, "X": X}
    return out


def wilson(k, n, z=1.96):
    """Wilson 95% interval of the proportion k / n (arrays)."""
    k, n = np.asarray(k, float), np.asarray(n, float)
    p = k / n
    centre = (p + z ** 2 / (2 * n)) / (1 + z ** 2 / n)
    half = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / (1 + z ** 2 / n)
    return centre - half, centre + half


def quintiles(C):
    """Per fifth of curvature (standardised within segment, as in the model): z range, rows, rows with the outcome,
    the share and its Wilson 95% CI. Fifth 1 is the straightest."""
    g = C.groupby("seg")["T"]
    z = (C["T"] - g.transform("mean")) / g.transform("std")
    Q = pd.DataFrame({"q": pd.qcut(z, 5, labels=False) + 1, "z": z, "y": C["y"]}).groupby("q") \
        .agg(lo_z=("z", "min"), hi_z=("z", "max"), n=("y", "size"), k=("y", "sum"))
    Q["rate"] = Q["k"] / Q["n"]
    Q["lo"], Q["hi"] = wilson(Q["k"], Q["n"])
    return Q


def plot_quintiles(outs, folder):
    """Share of segment rows with the outcome per fifth of curvature, one panel per part (outs: {part key: analyse
    output}), Wilson 95% CI, dashed line at the part's overall share. Returns the pdf and png paths."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    outs = {k: o for k, o in outs.items() if "quintiles" in o}
    if not outs:
        return []
    ncol = min(2, len(outs))
    nrow = -(-len(outs) // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.3 * ncol, 3.0 * nrow), constrained_layout=True, squeeze=False)
    for ax in axes.flat[len(outs):]:
        ax.set_visible(False)
    for ax, (k, o) in zip(axes.flat, outs.items()):
        Q = o["quintiles"]
        ax.errorbar(Q.index, 100 * Q["rate"], yerr=[100 * (Q["rate"] - Q["lo"]), 100 * (Q["hi"] - Q["rate"])],
                    fmt="o", ms=4, lw=1.1, capsize=0, color=COLOURS[k])
        ax.axhline(100 * Q["k"].sum() / Q["n"].sum(), color=helpers.INK2, lw=0.8, ls="--")
        ax.set_xticks(list(Q.index))
        ax.set_xticklabels(["1\nstraightest", "2", "3", "4", "5\nmost curved"][:len(Q)], fontsize=8)
        ax.set_ylim(bottom=0)
        ax.tick_params(axis="y", labelsize=8)
        ax.set_xlabel("Fifth of curvature (within segment)", fontsize=8.5, color=helpers.INK2)
        ax.set_ylabel(f"Segments {KIND['grade'].split(',')[0]} (%)", fontsize=8.5, color=helpers.INK2)
        ax.set_title(parts_title(k), fontsize=8, color=helpers.INK, loc="left", wrap=True)
        helpers.style(ax)
    files = [Path(folder) / f"curvature_bl_fu_quintiles{KIND['suffix']}.{ext}" for ext in ("pdf", "png")]
    for f in files:
        fig.savefig(f, dpi=200)
    plt.close(fig)
    return files


# ---------------------------------------------------------------- report

CURV = "curvature (per SD)"


def curvature_or(out):
    f = out["fits"]["extended"]
    k = f["names"].index(CURV)
    return helpers.or_ci(f["beta"][k], f["se"][k])


def plot_forest(outs, folder):
    """Forest plot of the ORs of the extended model (segment intercepts and log follow-up left out), curvature first, one marker per part (outs: {part key: analyse output}), Wald 95% CI, log OR axis. Returns
    the pdf and png paths."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    fits = {k: o["fits"]["extended"] for k, o in outs.items() if "fits" in o}
    if not fits:
        return []
    terms = [CURV] + [nm for nm in dict.fromkeys(n for f in fits.values() for n in f["names"])
                      if nm not in (CURV, "log follow-up") and not nm.startswith("intercept")]
    fig, ax = plt.subplots(figsize=(6.3, 0.36 * len(terms) + 1.5), constrained_layout=True)
    off = {k: (i - (len(fits) - 1) / 2) * 0.25 for i, k in enumerate(fits)}
    for k, f in fits.items():
        pts = [(y, f["beta"][f["names"].index(nm)], f["se"][f["names"].index(nm)])
               for y, nm in enumerate(terms) if nm in f["names"]]
        y, b, se = map(np.array, zip(*pts))
        ok = np.isfinite(se)
        y, b, se = y[ok], b[ok], se[ok]
        ax.errorbar(np.exp(b), y + off[k], xerr=[np.exp(b) - np.exp(b - 1.96 * se), np.exp(b + 1.96 * se) - np.exp(b)],
                    fmt="o", ms=3.5, lw=1.1, capsize=0, color=COLOURS[k], label=parts_title(k))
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
    ax.set_title(f"Curvature GLMM, outcome a segment {KIND['grade']}", fontsize=8.5, color=helpers.INK)
    try:
        fig.legend(*ax.get_legend_handles_labels(), fontsize=7.5, frameon=False, loc="outside lower center")
    except ValueError:  # matplotlib < 3.7
        ax.legend(fontsize=7, frameon=False, loc="best")
    helpers.style(ax)
    files = [Path(folder) / f"curvature_bl_fu_forest{KIND['suffix']}.{ext}" for ext in ("pdf", "png")]
    for f in files:
        fig.savefig(f, dpi=200)
    plt.close(fig)
    return files


def outcome_text(key):
    g = KIND["grade"]
    b = ("incident obstructive coronary plaque" if KIND["min_rank"] == MODERATE
         else "any plaque at follow-up, so any progression from plaque-free")
    return {"A": f"segment graded {g} in the baseline scan",
            "B": f"segment graded {g} at follow-up ({b})"}[key.split()[0]] + (" (LAD segments only)" if "LAD" in key else "")


def part_text(key, flow, out):
    n, rows, ev, ev_p = out["n"]
    L = [f"## {parts_title(key)}\n", f"Outcome: {outcome_text(key)}.\n", "### Participants\n"]
    L += helpers.md_table(["step", "n"], [(k, count(v)) for k, v in flow.items()])
    L += [f"Model rows: {count(n)} participants, {count(rows)} segment rows, {count(ev)} segment rows with the outcome, "
          f"{count(ev_p)} participants with the outcome in at least one segment.\n"]
    L += helpers.md_table(["segment", "rows", "with the outcome"],
                          [(helpers.SEG_LABEL[s], count(r), count(e)) for s, (r, e) in out["by seg"].items()])
    Q = out["quintiles"]
    L += ["### Outcome by fifth of curvature\n",
          "Curvature standardised within segment, as in the model; fifth 1 is the straightest. Unadjusted; the CI "
          "treats the segment rows as independent.\n"]
    L += helpers.md_table(["fifth", "curvature (SD) from", "to", "rows", "with the outcome", "% (95% CI)"],
                          [(q, f"{r.lo_z:.2f}", f"{r.hi_z:.2f}", count(r.n), count(r.k),
                            f"{100 * r.rate:.2f} ({100 * r.lo:.2f} to {100 * r.hi:.2f})") for q, r in Q.iterrows()])
    if "fits" not in out:
        return L + [f"Not fitted: fewer than {MIN_CELL} rows with or without the outcome.\n"]
    L += ["### Association\n", s06.test_line("LR test, curvature (base vs extended)", out["test"]), ""]
    L += s06.coef_table(out["fits"]) + [""]
    L += ["Odds ratios conditional on the person random intercept.\n"]
    if "mundlak" in out:
        L += ["### Mundlak split of curvature\n"] + s06.coef_table({"Mundlak": out["mundlak"]}) + [""]
        L += ["Between person: the person's mean of the standardised curvatures over their segments; within person: "
              "each segment's deviation from that mean. Estimates only, no test. Only the participants with the "
              "outcome in some segment have segments with and without it, so the within-person OR rests on them.\n"]
    return L


def report(parts, script=None):
    """parts: {key of PARTS: (flow, analyse output)}."""
    code = hashlib.sha256(Path(script).read_bytes()).hexdigest()[:12] if script else "-"
    L = [f"# Curvature and {KIND['plaque']} ({KIND['grade']}): at baseline and 10 years later\n",
         f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Logit link. Script sha256 {code}. Exploratory "
         "(2026-12-08), not prespecified.\n",
         "Segment-level logistic GLMM with a person random intercept over the nine LAD, LCx and RCA segments; base = "
         "segment intercepts + the six risk factors (+ log follow-up in part B); extended adds curvature per SD within segment. "
         "The LAD-only parts fit the same models on the pLAD, mLAD and dLAD rows alone.\n", "## Summary\n"]
    summ = []
    for key, (_, out) in parts.items():
        cells = (parts_title(key), count(out["n"][0]), count(out["n"][2]))
        summ.append(cells + ((curvature_or(out), f"{out['test'][1]:.3g}") if "fits" in out else ("not fitted", "")))
    L += helpers.md_table(["part", "participants", "segment events", "curvature OR per SD (95% CI)", "LR p (q = 1)"],
                          summ)
    L += [f"Forest plot of the ORs of the extended models: curvature_bl_fu_forest{KIND['suffix']}.pdf (and .png). "
          f"Outcome by fifth of curvature: curvature_bl_fu_quintiles{KIND['suffix']}.pdf (and .png).\n"]
    L += ["Caveats: part A compares the groups after the disease is present; plaque narrows the lumen and "
          "can move the centerline skeletonised from it, so a difference there can be the plaque's effect on the "
          + "measurement. "
          + (f"Part A leaves out scans with plaque below {KIND['grade']}, which inflates the random-intercept SD. "
             if KIND["group_rank"] == KIND["min_rank"] else
             "Part A takes every scan that is plaque-free or has plaque in the nine segments (scans with plaque only "
             "outside them are left out); segments with minimal or mild plaque count as 0. ")
          + ("Part B's LR test is the prespecified curvature test of the thesis. " if KIND["min_rank"] == MODERATE
                else "Not prespecified: the thesis outcome is moderate or worse (any plaque was dropped 2026-12-04). ")
          + "No part is causal.\n"]
    for key, (flow, out) in parts.items():
        L += part_text(key, flow, out)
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


def _with_grades(sheet):
    """The synthetic BL sheet with stenosis grades: obstructive, non-obstructive elsewhere, ungraded, mild only."""
    sheet = sheet.copy()
    for s in helpers.SEGMENTS:
        sheet[f"ct_cag_{s}_stenosis"] = "none"
    sick = sheet.index[sheet["ct_cag_sis"].astype(float) > 0]
    sheet.loc[sick[:10], "ct_cag_plad_stenosis"] = "moderate"     # obstructive in the pLAD
    sheet.loc[sick[:3], "ct_cag_mlad_stenosis"] = "mild"          # plaque below moderate elsewhere: y = 0
    sheet.loc[sick[3], "ct_cag_dcx_stenosis"] = "uneval_motion"   # ungraded: row left out
    sheet.loc[sick[10:], "ct_cag_mlad_stenosis"] = "mild"         # only non-obstructive plaque: left out
    return sheet, sick


def check_rows():
    bl, _, have, F = helpers.synthetic(n=120)
    bl, sick = _with_grades(bl)
    flow, P, C = scan_rows(bl, have, F)
    assert set(C["id"]) <= set(P.index) and P["years"].isna().all()
    assert not set(sick[10:]) & set(C["id"]), "scans with only non-obstructive plaque must be left out"
    assert C.loc[C["id"].isin(sick[:10]) & (C["seg"] == "plad"), "y"].eq(1).all()
    assert C.loc[C["id"].isin(sick[:3]) & (C["seg"] == "mlad"), "y"].eq(0).all()
    assert not ((C["id"] == sick[3]) & (C["seg"] == "dcx")).any(), "an ungraded segment must be left out"
    clean = bl.index[(bl["ct_cag_sis"].astype(float) == 0)]
    assert C.loc[C["id"].isin(clean), "y"].eq(0).all()
    assert C["T"].notna().all() and flow["segment rows left out: ungraded in the BL read"] == 1
    assert s06.starts_of(C["id"].to_numpy()).size == C["id"].nunique(), "rows must be grouped by participant"

    _, P3, C3 = followup_rows(*helpers.synthetic(n=120))
    assert C3["y"].notna().all() and C3["T"].notna().all() and P3.loc[C3["id"].unique(), "years"].gt(0).all()
    print(f"rows: A {C['id'].nunique()} participants, {len(C)} rows; B {C3['id'].nunique()} participants")


def check_models():
    rng = np.random.default_rng(3)
    outs, lads = {}, {}
    for key, followup in (("A", False), ("B", True)):
        P, C = _simulated(rng, followup=followup)
        outs[key] = out = analyse(C, P, followup, nodes=20, mundlak=True)
        lads[f"{key} LAD"] = analyse(lad_rows(C), P, followup, nodes=20, mundlak=True)
        f = out["fits"]["extended"]
        k = f["names"].index(CURV)
        assert ("log follow-up" in f["names"]) == followup
        assert abs(f["beta"][k] - 0.5) < 4 * f["se"][k], (f["beta"][k], f["se"][k])
        assert out["test"][1] < 0.001, out["test"]
        print(f"{key}: curvature OR {curvature_or(out)} (true {np.exp(0.5):.2f}), LR p {out['test'][1]:.2g}, "
              f"s {f['sigma']:.2f} (true 1.00)")
    for key, o in outs.items():
        m = o["mundlak"]
        assert ("log follow-up" in m["names"]) == (key == "B")
        Xe = o["fits"]["extended"]["X"]
        assert np.allclose(m["X"][:, -2] + m["X"][:, -1], Xe[:, -1]), "mean + deviation = curvature"
        kw = m["names"].index("curvature, deviation from person mean (per SD)")
        assert abs(m["beta"][kw] - 0.5) < 4 * m["se"][kw], (m["beta"][kw], m["se"][kw])  # planted within person
    for key, o in lads.items():
        f = o["fits"]["extended"]
        assert set(o["by seg"]) == set(LAD) and sum(1 for n in f["names"] if n.startswith("intercept")) == 3
        assert len(f["names"]) == (11 if key == "B LAD" else 10), f["names"]
        assert o["n"][1] == 3 * o["n"][0] and o["quintiles"]["n"].sum() == o["n"][1]
        print(f"{key}: curvature OR {curvature_or(o)}, {o['n'][1]} rows")
    assert lad_flow(_simulated(rng)[1])["segment rows in the LAD (pLAD, mLAD, dLAD)"] == 3 * 1200
    outs |= lads
    flow = {"participants": 1200}
    text = report({k: (flow, o) for k, o in outs.items()})
    assert "## Summary" in text and all(parts_title(k) in text for k in PARTS)
    assert text.count("### Mundlak split") == 4 and "LAD segments only" in text and "deviation from person mean" in text
    with tempfile.TemporaryDirectory() as d:
        files = plot_forest(outs, d) + plot_quintiles(outs, d)
        assert len(files) == 4 and all(f.exists() and f.stat().st_size > 0 for f in files)
    for k, o in outs.items():
        Q = o["quintiles"]
        assert list(Q.index) == [1, 2, 3, 4, 5] and Q["n"].sum() == o["n"][1] and Q["k"].sum() == o["n"][2]
        assert (Q["lo"] <= Q["rate"]).all() and (Q["rate"] <= Q["hi"]).all()
        assert Q["rate"].iloc[-1] > Q["rate"].iloc[0], "planted OR > 1: the most curved fifth has more events"
    assert "### Outcome by fifth of curvature" in text
    print("report, forest and quintile plots built")
    use("any")
    try:
        text = report({k: (flow, o) for k, o in outs.items()})
        assert "minimal or worse" in text and "any plaque vs plaque-free" in text and "obstructive vs" not in text
        with tempfile.TemporaryDirectory() as d:
            assert all(f.name.startswith("curvature_bl_fu_forest_any") for f in plot_forest(outs, d))
    finally:
        use("obstructive")
    print("any-plaque version: labels and file names")


def check_any_rows():
    """With KINDS "any", a scan with only mild plaque enters as a case and its mild segment is 1."""
    bl, _, have, F = helpers.synthetic(n=120)
    bl, sick = _with_grades(bl)
    use("any")
    try:
        _, _, C = scan_rows(bl, have, F)
        _, _, C3 = followup_rows(*helpers.synthetic(n=120))
    finally:
        use("obstructive")
    assert set(sick[10:]) <= set(C["id"]), "scans with only mild plaque are cases in the any-plaque version"
    assert C.loc[C["id"].isin(sick[:3]) & (C["seg"] == "mlad"), "y"].eq(1).all()
    _, _, C3o = followup_rows(*helpers.synthetic(n=120))
    assert C3["y"].sum() > C3o["y"].sum(), "minimal and mild FU segments count only in the any-plaque version"
    print(f"any-plaque rows: A {C['id'].nunique()} scans, B events {int(C3['y'].sum())} (obstructive "
          f"{int(C3o['y'].sum())})")


def check_split_rows():
    """With KINDS "split", every scan enters with all its segments: moderate or worse 1, none, minimal or mild 0."""
    bl, _, have, F = helpers.synthetic(n=120)
    bl, sick = _with_grades(bl)
    _, _, Co = scan_rows(bl, have, F)
    _, _, C3o = followup_rows(*helpers.synthetic(n=120))
    use("split")
    try:
        flow, _, C = scan_rows(bl, have, F)
        _, _, C3 = followup_rows(*helpers.synthetic(n=120))
        text = report({})
    finally:
        use("obstructive")
    clean = bl.index[bl["ct_cag_sis"].astype(float) == 0]
    assert set(clean) & set(C["id"]) == set(clean) & set(Co["id"]) != set(), "plaque-free scans enter"
    assert set(sick[10:]) <= set(C["id"]), "scans with only mild plaque enter"
    assert C.loc[C["id"].isin(sick[10:]), "y"].eq(0).all(), "mild plaque is not obstructive"
    assert C.loc[C["id"].isin(sick[:10]) & (C["seg"] == "plad"), "y"].eq(1).all()
    assert C.loc[C["id"].isin(sick[:3]) & (C["seg"] == "mlad"), "y"].eq(0).all()
    assert (C.groupby("id").size() > 2).all() and C["y"].sum() == Co["y"].sum(), "every segment enters"
    assert C3.equals(C3o), "part B is the main curvature model, as in the obstructive version"
    assert "obstructive plaque vs not" in text and "minimal or mild" in text
    print(f"obstructive vs not rows: A {C['id'].nunique()} scans (obstructive version {Co['id'].nunique()}), "
          f"{len(C)} segments ({int(C['y'].sum())} obstructive)")


def check():
    check_rows()
    check_any_rows()
    check_split_rows()
    check_models()
    print("all checks passed")


# ---------------------------------------------------------------- run

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated checks, no data")
    ap.add_argument("--rows", default=None, help="folder for the BL feature rows (individual data, server only)")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort_tables --rows)")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants of part A")
    ap.add_argument("--from-rows", action="store_true", help="reuse the BL feature rows of an earlier run")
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
    _, D = helpers.groups(bl, have_bl, 1, "any plaque")  # any plaque covers the scans of every version
    if args.from_rows:
        FA = pd.read_csv(rows / "baseline_features.csv", dtype={"id": str})
    else:
        rows.mkdir(parents=True, exist_ok=True)
        FA = feature_rows(D, ct_rows, args.workers, args.limit)
        FA.to_csv(rows / "baseline_features.csv", index=False)

    have, FB = helpers.load_rows(ct_rows)
    for kind in KINDS:
        use(kind)
        flowA, PA, CA = scan_rows(bl, have_bl, FA)
        flowB, PB, CB = followup_rows(bl, fu, have, FB)
        parts = {"A": (flowA, analyse(CA, PA, False, args.nodes, mundlak=True)),
                 "B": (flowB, analyse(CB, PB, True, args.nodes, mundlak=True)),
                 "A LAD": (lad_flow(CA), analyse(lad_rows(CA), PA, False, args.nodes, mundlak=True)),
                 "B LAD": (lad_flow(CB), analyse(lad_rows(CB), PB, True, args.nodes, mundlak=True))}
        text = report(parts, __file__)
        out = Path(args.out)
        out = out.with_name(out.stem + KIND["suffix"] + out.suffix)
        out.write_text(text, encoding="utf-8")
        print(text)
        files = plot_forest({k: o for k, (_, o) in parts.items()}, out.parent) \
            + plot_quintiles({k: o for k, (_, o) in parts.items()}, out.parent)
        print(f"written to {out}; figures: {', '.join(str(f) for f in files)}; feature rows in {rows}")


if __name__ == "__main__":
    sys.exit(main())
