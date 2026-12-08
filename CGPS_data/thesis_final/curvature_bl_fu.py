"""Curvature and obstructive plaque: in the same scan (baseline, follow-up, both pooled) and 10 years later, one report.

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
(suffix _any). In part B, where everyone is plaque-free at BL, any plaque at FU is any progression. Exploratory, not prespecified; run after the corrected outcome arrived. Not part of the thesis
models.

Every part uses the curvature model of Methods 04 (s06_association_prediction.curv_design, fit_glmm): one row per
segment (the nine LAD, LCx and RCA segments), logit link, person random intercept b ~ N(0, s^2), fitted by
Gauss-Hermite quadrature (--nodes).
    base      9 segment intercepts + the six risk factors (four continuous ones centred and per SD)
              [+ log follow-up (part B)] [+ follow-up scan 0/1 (part AB)]
    extended  + curvature T (centred and divided by its SD within each segment)        LR test q = 1, OR per SD

  Part A, baseline scans (cross-sectional)
    scans         plaque-free at BL (ct_cag_sis == 0 and ct_cag_sss == 0) or at least one of the nine segments graded
                  moderate or worse at BL (helpers.groups on the BL sheet); BL tracer files and the six BL risk
                  factors. Scans with plaque but no segment moderate or worse are left out.
    outcome       the segment graded moderate or worse in that scan; a plaque-free scan's segments are all 0. A segment
                  with plaque below moderate in a scan with obstructive plaque elsewhere is 0; an ungraded segment is
                  left out.
    features      helpers.participant on the BL tracer tree; rows already saved by s04 cohort (--ct-rows) are reused,
                  the rest computed (s07_secondary_plaque.feature_rows) and saved in --rows.
  Part A2, follow-up scans (cross-sectional): as part A on the FU visit. Groups, grades and the six risk factors from
                  the FU sheet; FU scans flagged by helpers.FU_QUALITY are left out (as helpers.cohort). Curvature from
                  the FU tracer tree and its own ostia (tracer_tree / tracer_ostia visit="FU",
                  s02_features.segment_curvature, the cohort's functions), saved in --rows.
  Part AB, pooled: the rows of A and A2 together. A participant can enter with both scans (each scan its own
                  group, grades, curvature and risk factors); the random intercept is per participant, over both scans.
                  The base adds a follow-up scan indicator. Curvature and the continuous risk factors standardised over
                  the pooled rows.
  Part B, follow-up (the plaque-free cohort): the rows, outcome and design of the main curvature model of s06 models
                  (helpers.cohort, s06.analysis_rows): plaque-free at BL, gradable FU scan, outcome moderate or worse
                  in the segment at FU, covariates the six BL risk factors and log follow-up. Its LR test is the
                  prespecified curvature test of the thesis, repeated here so all parts sit in one report.

Forest plot (curvature_bl_fu_forest.pdf and .png beside the report; aggregates only): the ORs of the extended
model with Wald 95% CI, curvature first and then the six risk factors (log follow-up and the scan indicator only in
the report), one marker per part; log OR axis.

Caveats (also in the report): in parts A, A2 and AB the groups are compared after the disease is present; plaque
narrows the lumen and can move the centerline skeletonised from it, so a curvature difference can be the plaque's
effect on the measurement. These parts select on the outcome (scans with only non-obstructive plaque are left out),
which inflates s. In AB most plaque-free FU scans belong to participants also plaque-free at BL. No part is causal.

Writes curvature_bl_fu.md, curvature_bl_fu_any.md and their forest plots in results/: aggregates only, counts 1-4 shown as <5. Feature rows
(individual data) stay in --rows on the server.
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


VISITS = {"BL": 0.0, "FU": 1.0}


SCAN = "follow-up scan"


KINDS = {"obstructive": dict(min_rank=MODERATE, word="obstructive", plaque="obstructive plaque",
                              grade="moderate or worse", suffix=""),
         "any": dict(min_rank=1, word="any plaque", plaque="any plaque", grade="minimal or worse", suffix="_any")}


KIND = dict(KINDS["obstructive"])  # the version being run (use)


def use(kind):
    KIND.clear()
    KIND.update(KINDS[kind])


def parts_title(key):
    w = KIND["word"]
    return {"A": f"A. Baseline scans: {w} vs plaque-free", "A2": f"A2. Follow-up scans: {w} vs plaque-free",
            "AB": "AB. Baseline and follow-up scans pooled",
            "B": f"B. Plaque-free at baseline: {w} at follow-up"}[key]


PARTS = ("A", "A2", "AB", "B")


COLOURS = {"A": helpers.SERIES[0], "A2": helpers.SERIES[1], "AB": helpers.SERIES[2], "B": helpers.PALETTE[2]}


# ---------------------------------------------------------------- rows (pure pandas, tested by --check)

def sorted_rows(C):
    """Segment rows sorted by participant (person), visit and segment (fit_glmm needs each participant's rows
    together)."""
    key = "person" if "person" in C else "id"
    cols = [key] + (["visit"] if "visit" in C else []) + ["o"]
    return C.assign(o=C["seg"].map(SEG_ORDER)).sort_values(cols, kind="stable").drop(columns="o") \
            .reset_index(drop=True)


def fu_usable(fu):
    """The FU sheet without the scans flagged by helpers.FU_QUALITY (image quality too low or incomplete)."""
    bad = pd.Series(False, index=fu.index)
    for c in helpers.FU_QUALITY:
        if c in fu:
            bad |= helpers.yes(fu[c]).fillna(0) > 0
    return fu[~bad], int(bad.sum())


def scan_rows(sheet, have, F, visit="BL"):
    """(flow, person table P, segment rows C) of one visit's scans: plaque-free or with a segment graded
    KIND["min_rank"] or worse in that scan (obstructive, or any plaque).
    sheet indexed by id (helpers.by_id), have the ids with tracer files of the visit, F the feature rows (T_<seg>).
    P holds the visit's six risk factors and years = NaN (no follow-up term)."""
    flow, D = helpers.groups(sheet, have, KIND["min_rank"], KIND["word"])
    if visit != "BL":
        flow = {k.replace("BL participants", f"{visit} participants").replace("at baseline", "at follow-up"): v
                for k, v in flow.items()}
    R = helpers.ranks(sheet.loc[D.index], SEGS)
    P = D[list(helpers.RISK)].assign(years=np.nan)
    F = F.assign(id=F["id"].astype(str)).drop_duplicates("id").set_index("id")
    rows = []
    for s in SEGS:
        y = (R[s] >= KIND["min_rank"]).astype(float).where(R[s].notna())
        y[D["clean"] == 1] = 0.0
        T = F[f"T_{s}"].reindex(D.index) if f"T_{s}" in F else pd.Series(np.nan, index=D.index)
        rows.append(pd.DataFrame({"id": D.index.astype(str), "seg": s, "T": T.to_numpy(float),
                                  "y": y.to_numpy(float)}))
    C = pd.concat(rows, ignore_index=True)
    flow["segment rows (scans x nine segments)"] = len(C)
    flow[f"segment rows left out: ungraded in the {visit} read"] = int(C["y"].isna().sum())
    flow["segment rows left out: no curvature"] = int((C["y"].notna() & C["T"].isna()).sum())
    C = C[C["y"].notna() & C["T"].notna()]
    return flow, P, sorted_rows(C)


def pooled_rows(parts):
    """(flow, scan table P, segment rows C) of the BL and FU rows together. parts: {visit: (P, C)}. Each scan is keyed
    id:visit (its own risk factors); person is the participant (the random intercept); visit 0 BL, 1 FU."""
    Ps, Cs = [], []
    for v, (P, C) in parts.items():
        Ps.append(P.rename(index=lambda i, v=v: f"{i}:{v}"))
        Cs.append(C.assign(person=C["id"], visit=VISITS[v], id=C["id"] + f":{v}"))
    C = sorted_rows(pd.concat(Cs, ignore_index=True))
    scans = C.groupby("person")["visit"].nunique()
    flow = {f"{v} scans": int(C.loc[C["visit"] == VISITS[v], "id"].nunique()) for v in parts}
    flow["participants"] = len(scans)
    flow["participants with both scans"] = int((scans == 2).sum())
    return flow, pd.concat(Ps), C


def followup_rows(bl, fu, have, F):
    """(flow, person table P, segment rows C) of part B: the main curvature model rows of s06."""
    flow, P, S = helpers.cohort(bl, fu, have, F, "plaque_free", min_rank=KIND["min_rank"])
    C, _, left = s06.analysis_rows(P, S)
    flow["follow-up of zero or less (left out)"] = left["curvature"]
    return flow, P, sorted_rows(C[["id", "seg", "T", "y"]])


# ---------------------------------------------------------------- follow-up curvature (server)

def fu_curvature(pid):
    """Feature row of one participant's FU scan: T_<seg> (1/mm) of the nine segments, NaN where missing."""
    from s02_features import segment_curvature
    out = {"id": pid}
    try:
        T = segment_curvature(helpers.tracer_tree(pid, visit="FU"), roots=helpers.tracer_ostia(pid, visit="FU"))
    except Exception:  # noqa: BLE001 - no curvature; counted as missing in the flow
        return out
    for (a, part), t in T.items():
        out[f"T_{helpers.NAMES[a][part]}"] = t
    return out


def fu_features(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            return pd.DataFrame(pool.map(fu_curvature, ids, chunksize=4))
    return pd.DataFrame([fu_curvature(pid) for pid in ids])


# ---------------------------------------------------------------- models

def design(C, P, model, ref=None, followup=True):
    """(X, names) of the curvature model (s06.curv_design); without the log follow-up column when followup is False,
    with the follow-up scan indicator when the rows carry a visit."""
    X, names = s06.curv_design(C, P, model, ref)
    if not followup:
        k = names.index("log follow-up")
        X, names = np.delete(X, k, axis=1), names[:k] + names[k + 1:]
    if "visit" in C:
        X, names = np.column_stack([X, C["visit"].to_numpy(float)]), names + [SCAN]
    return X, names


def analyse(C, P, followup, nodes=30):
    """Base and extended fit and LR test (q = 1) of one part."""
    person = C["person"] if "person" in C else C["id"]
    y = C["y"].to_numpy(float)
    out = {"n": (int(person.nunique()), int(C["id"].nunique()), len(C), int(y.sum()),
                 int(C.groupby("id")["y"].max().sum())),
           "by seg": {s: (int((C["seg"] == s).sum()), int(C.loc[C["seg"] == s, "y"].sum())) for s in SEGS}}
    if not s06.enough(y):
        return out
    fits = {}
    for m in ("base", "extended"):
        X, names = design(C, P, m, followup=followup)
        fits[m] = s06.fit_glmm(X, y, person.to_numpy(), nodes) | {"names": names, "X": X}
    out["fits"] = fits
    out["test"] = (*helpers.lr_test(fits["base"], fits["extended"], 1), 1)
    return out


# ---------------------------------------------------------------- report

CURV = "curvature (per SD)"


def curvature_or(out):
    f = out["fits"]["extended"]
    k = f["names"].index(CURV)
    return helpers.or_ci(f["beta"][k], f["se"][k])


def plot_forest(outs, folder):
    """Forest plot of the ORs of the extended model (segment intercepts, log follow-up and the scan indicator left
    out), curvature first, one marker per part (outs: {part key: analyse output}), Wald 95% CI, log OR axis. Returns
    the pdf and png paths."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    fits = {k: o["fits"]["extended"] for k, o in outs.items() if "fits" in o}
    if not fits:
        return []
    terms = [CURV] + [nm for nm in dict.fromkeys(n for f in fits.values() for n in f["names"])
                      if nm not in (CURV, "log follow-up", SCAN) and not nm.startswith("intercept")]
    fig, ax = plt.subplots(figsize=(6.3, 0.36 * len(terms) + 1.5), constrained_layout=True)
    off = {k: (i - (len(fits) - 1) / 2) * 0.18 for i, k in enumerate(fits)}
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
        fig.legend(*ax.get_legend_handles_labels(), fontsize=7.5, frameon=False, loc="outside lower center", ncol=2)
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
    return {"A": f"segment graded {g} in the baseline scan", "A2": f"segment graded {g} in the follow-up scan",
            "AB": f"segment graded {g} in the same scan (baseline or follow-up)",
            "B": f"segment graded {g} at follow-up ({b})"}[key]


def part_text(key, flow, out):
    n, scans, rows, ev, ev_s = out["n"]
    L = [f"## {parts_title(key)}\n", f"Outcome: {outcome_text(key)}.\n", "### Participants\n"]
    L += helpers.md_table(["step", "n"], [(k, count(v)) for k, v in flow.items()])
    L += [f"Model rows: {count(n)} participants, {count(scans)} scans, {count(rows)} segment rows, {count(ev)} segment "
          f"rows with the outcome, {count(ev_s)} scans with the outcome in at least one segment.\n"]
    L += helpers.md_table(["segment", "rows", "with the outcome"],
                          [(helpers.SEG_LABEL[s], count(r), count(e)) for s, (r, e) in out["by seg"].items()])
    if "fits" not in out:
        return L + [f"Not fitted: fewer than {MIN_CELL} rows with or without the outcome.\n"]
    L += ["### Association\n", s06.test_line("LR test, curvature (base vs extended)", out["test"]), ""]
    L += s06.coef_table(out["fits"]) + [""]
    L += ["Odds ratios conditional on the person random intercept.\n"]
    return L


def report(parts, script=None):
    """parts: {key of PARTS: (flow, analyse output)}."""
    code = hashlib.sha256(Path(script).read_bytes()).hexdigest()[:12] if script else "-"
    L = [f"# Curvature and {KIND['plaque']} ({KIND['grade']}): in the same scan and 10 years later\n",
         f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Logit link. Script sha256 {code}. Exploratory "
         "(2026-12-08), not prespecified.\n",
         "Segment-level logistic GLMM with a person random intercept over the nine LAD, LCx and RCA segments; base = "
         "segment intercepts + the six risk factors (+ log follow-up in part B, + a follow-up scan indicator in part "
         "AB); extended adds curvature per SD within segment.\n", "## Summary\n"]
    summ = []
    for key, (_, out) in parts.items():
        cells = (parts_title(key), count(out["n"][0]), count(out["n"][1]), count(out["n"][3]))
        summ.append(cells + ((curvature_or(out), f"{out['test'][1]:.3g}") if "fits" in out else ("not fitted", "")))
    L += helpers.md_table(["part", "participants", "scans", "segment events", "curvature OR per SD (95% CI)",
                           "LR p (q = 1)"], summ)
    L += [f"Forest plot of the ORs of the extended models: curvature_bl_fu_forest{KIND['suffix']}.pdf (and .png).\n"]
    L += ["Caveats: parts A, A2 and AB compare the groups after the disease is present; plaque narrows the lumen and "
          "can move the centerline skeletonised from it, so a difference there can be the plaque's effect on the "
          f"measurement. They also leave out scans with plaque below {KIND['grade']}, which inflates the "
          "random-intercept SD. "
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

    fu = bl.copy()  # FU: the first three plaque-free participants develop obstructive plaque; one scan unusable
    new = clean[:3]
    fu.loc[new, ["ct_cag_sis", "ct_cag_sss"]] = 1
    fu.loc[new, "ct_cag_mcx_stenosis"] = "severe"
    fu["ct_cag_uneval"] = 0
    fu.loc[clean[5], "ct_cag_uneval"] = 1
    fu_ok, n_bad = fu_usable(fu)
    assert n_bad == 1 and clean[5] not in fu_ok.index
    F2 = F.assign(**{f"T_{s}": F[f"T_{s}"] + 0.01 for s in SEGS})  # FU curvature differs from BL
    flow2, P2, C2 = scan_rows(fu_ok, have, F2, "FU")
    assert C2.loc[C2["id"].isin(new) & (C2["seg"] == "mcx"), "y"].eq(1).all()
    assert any(k.startswith("FU participants") for k in flow2)

    flowp, Pp, Cp = pooled_rows({"BL": (P, C), "FU": (P2, C2)})
    assert set(Cp["id"]) <= set(Pp.index) and Cp["person"].isin(set(C["id"]) | set(C2["id"])).all()
    assert s06.starts_of(Cp["person"].to_numpy()).size == Cp["person"].nunique(), "rows grouped by participant"
    assert flowp["participants with both scans"] > 0
    a = new[0]
    both = Cp[(Cp["person"] == a) & (Cp["seg"] == "mcx")].set_index("visit")
    assert both.loc[0.0, "y"] == 0 and both.loc[1.0, "y"] == 1, "each scan keeps its own grade"
    assert np.isclose(both.loc[1.0, "T"] - both.loc[0.0, "T"], 0.01), "each scan keeps its own curvature"
    X, names = design(Cp, Pp, "extended", followup=False)
    assert names[-1] == SCAN and "log follow-up" not in names and X.shape[0] == len(Cp)

    _, P3, C3 = followup_rows(*helpers.synthetic(n=120))
    assert C3["y"].notna().all() and C3["T"].notna().all() and P3.loc[C3["id"].unique(), "years"].gt(0).all()
    print(f"rows: A {C['id'].nunique()} scans, A2 {C2['id'].nunique()}, AB {flowp['participants']} participants "
          f"({flowp['participants with both scans']} with both scans), B {C3['id'].nunique()}")


def check_models():
    rng = np.random.default_rng(3)
    outs, sims = {}, {}
    for key, followup in (("A", False), ("A2", False), ("B", True)):
        P, C = _simulated(rng, followup=followup)
        sims[key] = (P, C)
        outs[key] = out = analyse(C, P, followup, nodes=20)
        f = out["fits"]["extended"]
        k = f["names"].index(CURV)
        assert ("log follow-up" in f["names"]) == followup
        assert abs(f["beta"][k] - 0.5) < 4 * f["se"][k], (f["beta"][k], f["se"][k])
        assert out["test"][1] < 0.001, out["test"]
        print(f"{key}: curvature OR {curvature_or(out)} (true {np.exp(0.5):.2f}), LR p {out['test'][1]:.2g}, "
              f"s {f['sigma']:.2f} (true 1.00)")
    _, Pp, Cp = pooled_rows({"BL": sims["A"], "FU": sims["A2"]})
    outs["AB"] = out = analyse(Cp, Pp, False, nodes=20)
    f = out["fits"]["extended"]
    k = f["names"].index(CURV)
    assert SCAN in f["names"] and abs(f["beta"][k] - 0.5) < 4 * f["se"][k]
    assert out["n"][0] == 1200 and out["n"][1] == 2400, out["n"]
    print(f"AB: curvature OR {curvature_or(out)} (true {np.exp(0.5):.2f}), {out['n'][0]} participants, "
          f"{out['n'][1]} scans")
    flow = {"participants": 1200}
    outs = {k: outs[k] for k in PARTS}
    text = report({k: (flow, o) for k, o in outs.items()})
    assert "## Summary" in text and all(parts_title(k) in text for k in PARTS)
    with tempfile.TemporaryDirectory() as d:
        files = plot_forest(outs, d)
        assert all(f.exists() and f.stat().st_size > 0 for f in files)
    print("report and forest plot built")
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


def check():
    check_rows()
    check_any_rows()
    check_models()
    print("all checks passed")


# ---------------------------------------------------------------- run

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated checks, no data")
    ap.add_argument("--rows", default=None, help="folder for the BL and FU feature rows (individual data, server only)")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort_tables --rows)")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants of parts A and A2")
    ap.add_argument("--from-rows", action="store_true", help="reuse the BL and FU feature rows of an earlier run")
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
    fu_ok, n_bad = fu_usable(fu)

    have_bl, have_fu = helpers.tracer_ids(), helpers.tracer_ids(visit="FU")
    _, D = helpers.groups(bl, have_bl, 1, "any plaque")  # any plaque covers the obstructive scans too
    _, D2 = helpers.groups(fu_ok, have_fu, 1, "any plaque")
    if args.from_rows:
        FA = pd.read_csv(rows / "baseline_features.csv", dtype={"id": str})
        FF = pd.read_csv(rows / "followup_features.csv", dtype={"id": str})
    else:
        rows.mkdir(parents=True, exist_ok=True)
        FA = feature_rows(D, ct_rows, args.workers, args.limit)
        FA.to_csv(rows / "baseline_features.csv", index=False)
        FF = fu_features(sorted(map(str, D2.index), key=int)[:args.limit], args.workers)
        FF.to_csv(rows / "followup_features.csv", index=False)

    have, FB = helpers.load_rows(ct_rows)
    for kind in KINDS:
        use(kind)
        flowA, PA, CA = scan_rows(bl, have_bl, FA, "BL")
        flowA2, PA2, CA2 = scan_rows(fu_ok, have_fu, FF, "FU")
        flowA2 = {"FU scans with image quality too low (left out)": n_bad, **flowA2}
        flowAB, PAB, CAB = pooled_rows({"BL": (PA, CA), "FU": (PA2, CA2)})
        flowB, PB, CB = followup_rows(bl, fu, have, FB)
        parts = {"A": (flowA, analyse(CA, PA, False, args.nodes)),
                 "A2": (flowA2, analyse(CA2, PA2, False, args.nodes)),
                 "AB": (flowAB, analyse(CAB, PAB, False, args.nodes)),
                 "B": (flowB, analyse(CB, PB, True, args.nodes))}
        text = report(parts, __file__)
        out = Path(args.out)
        out = out.with_name(out.stem + KIND["suffix"] + out.suffix)
        out.write_text(text, encoding="utf-8")
        print(text)
        files = plot_forest({k: o for k, (_, o) in parts.items()}, out.parent)
        print(f"written to {out}; figures: {', '.join(str(f) for f in files)}; feature rows in {rows}")


if __name__ == "__main__":
    sys.exit(main())
