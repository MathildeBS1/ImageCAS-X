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
Then "make also a curvature model only looking at the lad" (parts "A LAD" and "B LAD"), removed the same day
("delete the lad"; in git history, 92ff7ee).
Then "add the quintile plot for part A and B": the share of segment rows with the outcome in each fifth of
curvature (per SD within segment), to see whether the straightest or the most curved segments stand out.
Then (2026-12-08, user: "no obstructive is the only outcome, sometimes mild and minimal is also counted as plaque
free") the any-plaque version (minimal or worse as the outcome) was removed (in git history, 6f41a35): every version
has moderate or worse as y = 1, and minimal or mild plaque counts as 0 where it enters.
Then (2026-12-08, user: "yes add both and push it", after asking how an age-stratified check would show whether the
direction of curvature flips through selection: participants who are still plaque-free at an older age despite a
curved artery are the resistant ones) the age x curvature model in parts A and B and the baseline curvature-by-age
check (both below).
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

Age x curvature (both parts): the extended model + age (per SD) x curvature (per SD), one coefficient, LR test
against the extended model (q = 1); the curvature OR per SD at the 10th, 50th and 90th percentiles of age of the part's
participants, exp(b_curv + b_int z_age), Wald 95% CI from the covariance of the two coefficients (inverse of the
Hessian of the marginal log-likelihood, as s06.wald_se). If selection makes the direction differ, the curvature OR in
part B should move away from the direction of part A as age rises; an OR that is the same at every age speaks against
selection. Age also stands for vessel ageing, so a change with age is not proof of selection. Few events: read the
interaction as an estimate with its interval.

Curvature OR across age (curvature_bl_fu_age_or.pdf and .png; 2026-12-08, user: "yes add it and push"): the
curvature OR per SD of the age x curvature model from the 5th to the 95th percentile of age, with its Wald 95% band,
parts A and B in one figure on a log axis. Lines that part as age rises fit selection; parallel lines speak against it.

Age thirds and the straight-line check (2026-12-09, user: "yes add them and push", after asking whether points
would show if a straight line is the best fit and whether there would be too few observations). Participants split into
thirds of age; per third the participants, the segment rows with the outcome and the participants with it. One model on
all rows with three curvature slopes, curvature x [third] (the extended model with its single curvature term replaced;
risk factors, age and segment intercepts shared, so each third adds one coefficient and no third is fitted on its own):
the curvature OR per SD of each third with its Wald 95% CI, drawn as a point at the third's median age on the OR-by-age
figure, with its number of segment rows with the outcome, and not drawn below MIN_CELL such rows (or without it).
Quadratic check: the age x curvature model + age^2 x curvature (per SD), LR test against the straight line, q = 1; a
small p says the curvature effect bends with age.

Mundlak split across age (2026-12-09, user: "add the Mundlak split to the age plot"): the Mundlak model + age x
person mean + age x deviation (two coefficients), LR test against the Mundlak model (q = 2), and per component the OR
per SD across age with its Wald band and the thirds of age (one model with a slope per third for each component, six
slopes). Drawn as two more panels of the OR-by-age figure, between and within person. Selection at the plaque-free
baseline acts on the person, so it should move the between-person OR with age; a within-person OR that also falls
with age is not explained by it.

Leave one out (2026-12-09, user: "add the leave-one-out and ungradable-by-curvature checks"): the Mundlak model refitted
once without each participant with the outcome (the others barely move it), standardisation and risk-factor scales
kept from all rows; the smallest, median and largest between- and within-person OR, and in how many refits the 95% CI
of the within-person OR excludes 1. Only participants with the outcome carry the within-person OR, so few of them can
drive it.

Same segment, between participants (2026-12-09, user, after asking for a comparison of a segment only with the same
segment of other participants, never with another segment): the extended model as a logistic GLM without the person
random intercept (helpers.fit_glm), segment intercepts kept, so the curvature slope compares rows of the same segment
only, across participants. Standard errors robust to the clustering by participant (sandwich with G / (G - 1)), Wald
95% CI and p; no LR test, since the rows of one participant are not independent. The OR is population-averaged and so
closer to 1 than the conditional OR of the GLMM. Both parts, in the summary table and per part.

Ungradable by curvature (same request): could the outcome be missing more often where curvature is high? Per segment
row with curvature among the part's participants (risk factors complete): ungraded in the read the outcome comes from
(the BL read in part A, the FU read in part B). Per fifth of curvature (within segment) the share ungraded with its
Wilson 95% CI, and a logistic GLMM, ungraded ~ segment intercepts + curvature per SD, person random intercept (OR per SD,
no risk factors). Part B also per participant: FU scan too poor or missing (the cohort's fu_quality step) by fifth of
the person mean curvature, among the plaque-free participants with tracer curvature, and a logistic GLM on it.

Curvature by age at baseline (part A only; curvature_bl_fu_age.pdf and .png, and a table): per participant the mean
of their standardised curvatures (within segment, as in the model) over their segments, the group the outcome
(any segment) and age in fifths. Per fifth and group n and the mean with its t 95% CI (not shown below MIN_CELL).
Least squares, mean curvature ~ group + age (per SD) + group x age: the change of the gap (group with the outcome
minus without) per 10 years of age, with its 95% CI. Selection predicts that the gap widens with age in the
direction curvature promotes plaque. Baseline only; no follow-up outcome is read.

Quintiles (curvature_bl_fu_quintiles.pdf and .png, and a table per part): the segment rows of each part split into
fifths of curvature standardised within segment (as in the model), the share with the outcome in each fifth with a
Wilson 95% CI; unadjusted, and the CI treats the rows as independent (segments of one participant are not).

Forest plot (curvature_bl_fu_forest.pdf and .png beside the report; aggregates only): the ORs of the extended
model with Wald 95% CI, curvature first and then the six risk factors (log follow-up only in the report), one
marker per part; log OR axis.

Caveats (also in the report): in part A the groups are compared after the disease is present; plaque narrows the
lumen and can move the centerline skeletonised from it, so a curvature difference can be the plaque's effect on the
measurement. Part A selects on the outcome (scans with only non-obstructive plaque are left out), which inflates s.
No part is causal.

Writes curvature_bl_fu.md, curvature_bl_fu_obstructive_vs_not.md and their forest, quintile and age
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
from scipy.stats import norm

import helpers
import s06_association_prediction as s06
from helpers import MIN_CELL, MODERATE, SEGS, count


SEG_ORDER = {s: i for i, s in enumerate(SEGS)}


KINDS = {  # min_rank: the grade that makes y = 1; group_rank: the scans that enter (helpers.groups: plaque-free or a
           # segment graded group_rank or worse)
    "obstructive": dict(min_rank=MODERATE, group_rank=MODERATE, word="obstructive",
                        control="plaque-free", plaque="obstructive plaque", grade="moderate or worse", suffix=""),
    "split": dict(min_rank=MODERATE, group_rank=1, word="obstructive",
                  control="not obstructive (plaque-free, minimal or mild)", plaque="obstructive plaque vs not",
                  grade="moderate or worse, vs none, minimal or mild", suffix="_obstructive_vs_not")}


KIND = dict(KINDS["obstructive"])  # the version being run (use)


def use(kind):
    KIND.clear()
    KIND.update(KINDS[kind])


def outcome_name():
    """The outcome as the plots name it: obstructive plaque (moderate or worse)."""
    return "obstructive plaque"


def parts_title(key):
    w, c = outcome_name(), KIND["control"]
    return {"A": f"A. Baseline scans: {w} vs {c}", "B": f"B. Plaque-free at baseline: {w} at follow-up"}[key]


PARTS = ("A", "B")


COLOURS = {"A": helpers.SERIES[0], "B": helpers.SERIES[1]}


# ---------------------------------------------------------------- rows (pure pandas, tested by --check)

def sorted_rows(C):
    """Segment rows sorted by participant, then segment (fit_glmm needs each participant's rows together)."""
    return C.assign(o=C["seg"].map(SEG_ORDER)).sort_values(["id", "o"], kind="stable").drop(columns="o") \
            .reset_index(drop=True)


def scan_rows(sheet, have, F):
    """(flow, person table P, segment rows C, ungradable rows) of the BL scans: plaque-free or with a segment graded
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
    ok = C["id"].map(P[list(helpers.RISK)].notna().all(axis=1)).astype(bool)
    U = sorted_rows(C[C["T"].notna() & ok].assign(ungraded=lambda d: d["y"].isna().astype(float))[
        ["id", "seg", "T", "ungraded"]])
    flow["segment rows (scans x nine segments)"] = len(C)
    flow["segment rows left out: ungraded in the BL read"] = int(C["y"].isna().sum())
    flow["segment rows left out: no curvature"] = int((C["y"].notna() & C["T"].isna()).sum())
    C = C[C["y"].notna() & C["T"].notna()]
    return flow, P, sorted_rows(C.drop(columns="rank")), {"segments": U}


def followup_rows(bl, fu, have, F):
    """(flow, person table P, segment rows C, ungradable rows) of part B: the main curvature model rows of s06. The
    ungradable rows: the analysed segment rows with curvature and complete risk factors, ungraded at FU or not, and
    per participant with tracer curvature whether the FU scan was too poor or missing."""
    flow, P, S = helpers.cohort(bl, fu, have, F, "plaque_free", min_rank=KIND["min_rank"])
    C, _, left = s06.analysis_rows(P, S)
    flow["follow-up of zero or less (left out)"] = left["curvature"]
    U = S[S["T"].notna() & S["risk_ok"].astype(bool) & S["id"].map(P["years"] > 0).astype(bool)]
    U = sorted_rows(U.assign(ungraded=U["y"].isna().astype(float))[["id", "seg", "T", "ungraded"]])
    Q = P[P.index.isin(list(have)) & P["status"].isin(["analysed", "fu_quality"])]
    L = pd.DataFrame([(i, sg, Q.at[i, f"T_{sg}"]) for i in Q.index for sg in SEGS if f"T_{sg}" in Q],
                     columns=["id", "seg", "T"]).dropna()
    persons = pd.DataFrame({"T": [], "ungraded": []})
    if len(L):
        g = L.groupby("seg")["T"]
        L["z"] = (L["T"] - g.transform("mean")) / g.transform("std")
        m = L.groupby("id")["z"].mean()
        persons = pd.DataFrame({"T": m, "ungraded": (Q.loc[m.index, "status"] == "fu_quality").astype(float)})
    return flow, P, sorted_rows(C[["id", "seg", "T", "y"]]), {"segments": U, "persons": persons}


# ---------------------------------------------------------------- models

def design(C, P, model, ref=None, followup=True):
    """(X, names) of the curvature model (s06.curv_design); without the log follow-up column when followup is False."""
    X, names = s06.curv_design(C, P, model, ref)
    if not followup:
        k = names.index("log follow-up")
        X, names = np.delete(X, k, axis=1), names[:k] + names[k + 1:]
    return X, names


AGE = "age (per SD)"


INTER = "age x curvature"


AGE_PCT = (10, 50, 90)


BETWEEN, WITHIN = "curvature, person mean (per SD)", "curvature, deviation from person mean (per SD)"


PANELS = {"curvature": "Curvature", "between": "Between person (person mean)",
          "within": "Within person (deviation from mean)"}


def wald_cov(fit, h=1e-5):
    """Covariance of the fixed effects of an s06 GLMM fit: inverse of the central-difference Hessian of the analytic
    gradient of the marginal negative log-likelihood (as s06.wald_se, which keeps only the diagonal)."""
    th, k = fit["theta"], len(fit["theta"])
    H = np.zeros((k, k))
    for i in range(k):
        e = np.zeros(k)
        e[i] = h
        H[:, i] = (s06._nll(th + e, *fit["args"])[1] - s06._nll(th - e, *fit["args"])[1]) / (2 * h)
    return np.linalg.pinv((H + H.T) / 2)[:-1, :-1]


def age_curve(f, V, ic, ii, ages):
    """The curvature OR by age of one component: its coefficient ic and its age interaction ii in the fit f (V the
    covariance of the fixed effects), the mean, SD, 5th-95th percentile range and AGE_PCT percentiles of ages."""
    return dict(b=(f["beta"][ic], f["beta"][ii]), V=(V[ic, ic], V[ii, ii], V[ic, ii]),
                mean=float(ages.mean()), sd=float(ages.std()),
                lo=float(np.percentile(ages, 5)), hi=float(np.percentile(ages, 95)),
                pct=[(q, float(np.percentile(ages, q))) for q in AGE_PCT])


def age_model(C, P, ext, followup, nodes):
    """The extended model + age x curvature: the fit, its LR test against the extended model (q = 1) and the curvature
    OR per SD at the AGE_PCT percentiles of age of the part's participants (age, OR, 95% CI)."""
    X, names = ext["X"], ext["names"]
    ia, ic = names.index(AGE), names.index(CURV)
    X2 = np.column_stack([X, X[:, ia] * X[:, ic]])
    y, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    f = s06.fit_glmm(X2, y, ids, nodes, theta0=np.r_[ext["beta"], 0.0, ext["theta"][-1]]) | {"names": names + [INTER],
                                                                                          "X": X2}
    V = wald_cov(f)
    ages = P.loc[C["id"].unique(), "age"].astype(float)
    at = []
    for q in AGE_PCT:
        a = float(np.percentile(ages, q))
        z = (a - ages.mean()) / ages.std()
        b = f["beta"][ic] + f["beta"][-1] * z
        se = np.sqrt(max(V[ic, ic] + z * z * V[-1, -1] + 2 * z * V[ic, -1], 0.0))
        at.append((q, a, b, se))
    curve = age_curve(f, V, ic, len(f["beta"]) - 1, ages)
    X3 = np.column_stack([X2, X[:, ia] ** 2 * X[:, ic]])
    f3 = s06.fit_glmm(X3, y, ids, nodes, theta0=np.r_[f["beta"], 0.0, f["theta"][-1]], se=False)
    return {"fit": f, "test": (*helpers.lr_test(ext, f, 1), 1), "at": at, "curve": curve,
            "quadratic": (*helpers.lr_test(f, f3, 1), 1), "thirds": age_thirds(C, P, ext, nodes)[CURV]}


def mundlak_age(C, P, mund, nodes):
    """The Mundlak model + age x person mean + age x deviation: the fit, its LR test against the Mundlak model (q = 2),
    and per component ("between", "within") the OR-by-age curve and the thirds of age."""
    X, names = mund["X"], mund["names"]
    ia, ks = names.index(AGE), [names.index(n) for n in (BETWEEN, WITHIN)]
    X2 = np.column_stack([X] + [X[:, ia] * X[:, k] for k in ks])
    y, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    f = s06.fit_glmm(X2, y, ids, nodes, theta0=np.r_[mund["beta"], 0.0, 0.0, mund["theta"][-1]]) \
        | {"names": names + [f"age x {BETWEEN}", f"age x {WITHIN}"], "X": X2}
    V = wald_cov(f)
    ages = P.loc[C["id"].unique(), "age"].astype(float)
    n = len(f["beta"])
    T = age_thirds(C, P, mund, nodes, cols=(BETWEEN, WITHIN))
    return {"fit": f, "test": (*helpers.lr_test(mund, f, 2), 2),
            "curves": {"between": age_curve(f, V, ks[0], n - 2, ages), "within": age_curve(f, V, ks[1], n - 1, ages)},
            "thirds": {"between": T[BETWEEN], "within": T[WITHIN]}}


def age_thirds(C, P, ext, nodes, cols=None):
    """OR per SD of each curvature term in cols in each third of age, from one model with three slopes per term
    (term x [third]) in place of its single slope. Returns {term: table per third}: age range and median,
    participants, segment rows with the outcome, participants with it, and the log OR with its SE (NaN when a third
    has fewer than MIN_CELL rows with or without the outcome, or the model is not fitted)."""
    ages = P.loc[C["id"].unique(), "age"].astype(float)
    third = pd.qcut(ages, 3, labels=False, duplicates="drop")
    tr = C["id"].map(third).to_numpy()
    y, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    rows = []
    for k in sorted(set(third)):
        m = tr == k
        a = ages[third == k]
        rows.append(dict(third=int(k) + 1, age_lo=a.min(), age_hi=a.max(), age_mid=a.median(), n=int((third == k).sum()),
                         events=int(y[m].sum()), rows=int(m.sum()),
                         people=int(C.loc[m].groupby("id")["y"].max().sum()), b=np.nan, se=np.nan))
    T = pd.DataFrame(rows)
    cols = cols or (CURV,)
    out = {c: T.copy() for c in cols}
    ok = (T["events"] >= MIN_CELL) & (T["rows"] - T["events"] >= MIN_CELL)
    if ok.sum() and len(T) == 3:
        X, names = ext["X"], ext["names"]
        ics = [names.index(c) for c in cols]
        slopes = np.column_stack([X[:, ic] * (tr == k) for ic in ics for k in range(3)])
        X3 = np.column_stack([np.delete(X, ics, axis=1), slopes])
        b0 = np.delete(ext["beta"], ics)
        f = s06.fit_glmm(X3, y, ids, nodes, theta0=np.r_[b0, np.repeat(ext["beta"][ics], 3), ext["theta"][-1]])
        nb = len(f["beta"]) - 3 * len(cols)
        for j, c in enumerate(cols):
            out[c]["b"] = np.where(ok, f["beta"][nb + 3 * j:nb + 3 * j + 3], np.nan)
            out[c]["se"] = np.where(ok, f["se"][nb + 3 * j:nb + 3 * j + 3], np.nan)
    return out


def or_by_age(curve, ages):
    """(OR, lower, upper) of curvature per SD at the given ages, from the age x curvature fit (Wald 95% CI)."""
    z = (np.asarray(ages, float) - curve["mean"]) / curve["sd"]
    (bc, bi), (vc, vi, cv) = curve["b"], curve["V"]
    b = bc + bi * z
    se = np.sqrt(np.clip(vc + z * z * vi + 2 * z * cv, 0, None))
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)


def plot_age_or(outs, folder):
    """OR per SD across age (5th to 95th percentile of each part's ages), one line with its 95% band and the thirds of
    age per part (outs: {part key: analyse output}), log OR axis; one panel for curvature and, where the parts have the
    Mundlak split by age, one each for the between- and within-person OR. Returns the pdf and png paths."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    outs = {k: o for k, o in outs.items() if "age" in o}
    if not outs:
        return []
    panels = ["curvature"] + (["between", "within"] if any("mundlak_age" in o for o in outs.values()) else [])
    fig, axes = plt.subplots(1, len(panels), figsize=(3.4 * len(panels) + 1.4, 3.3), sharey=True,
                             constrained_layout=True, squeeze=False)
    for ax, pan in zip(axes[0], panels):
        for k, o in outs.items():
            if pan == "curvature":
                c, T = o["age"]["curve"], o["age"]["thirds"]
            elif "mundlak_age" in o:
                c, T = o["mundlak_age"]["curves"][pan], o["mundlak_age"]["thirds"][pan]
            else:
                continue
            a = np.linspace(c["lo"], c["hi"], 60)
            orr, lo, hi = or_by_age(c, a)
            ax.fill_between(a, lo, hi, color=COLOURS[k], alpha=0.2, lw=0)
            ax.plot(a, orr, color=COLOURS[k], lw=1.5)
            d = T[T["b"].notna()]
            off = 0.4 if k == "B" else -0.4
            if len(d):
                ax.errorbar(d["age_mid"] + off, np.exp(d["b"]),
                            yerr=[np.exp(d["b"]) - np.exp(d["b"] - 1.96 * d["se"]),
                                  np.exp(d["b"] + 1.96 * d["se"]) - np.exp(d["b"])],
                            fmt="o", ms=4, lw=1.0, capsize=0, color=COLOURS[k], mec="white", mew=0.6, zorder=3)
                for r in d.itertuples():
                    ax.annotate(f"{count(r.events)}", (r.age_mid + off, np.exp(r.b + 1.96 * r.se)),
                                textcoords="offset points", xytext=(0, 3), ha="center", fontsize=6, color=COLOURS[k])
        ax.axhline(1, color=helpers.INK2, lw=0.8)
        ax.set_yscale("log")
        ax.tick_params(labelsize=8)
        ax.set_xlabel("Age at baseline (years)", fontsize=8.5, color=helpers.INK2)
        ax.set_title(PANELS[pan], fontsize=8, color=helpers.INK, loc="left")
        helpers.style(ax)
    ax0 = axes[0][0]
    lo_y, hi_y = ax0.get_ylim()
    ax0.yaxis.set_major_locator(FixedLocator([v for v in (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 10)
                                              if lo_y <= v <= hi_y]))
    ax0.yaxis.set_minor_locator(NullLocator())
    ax0.yaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    ax0.set_ylabel("OR per SD (95% CI)", fontsize=8.5, color=helpers.INK2)
    axes[0][-1].text(0.99, 0.02, "points: thirds of age (segments with the outcome above)",
                     transform=axes[0][-1].transAxes, ha="right", va="bottom", fontsize=6, color=helpers.INK2)
    fig.suptitle(f"Curvature and {outcome_name()} by age", fontsize=8.5, color=helpers.INK, x=0.01, ha="left")
    handles = []
    for k, o in outs.items():
        lab = f"{parts_title(k)} (interaction p {o['age']['test'][1]:.2g}, bend p {o['age']['quadratic'][1]:.2g}"
        if "mundlak_age" in o:
            lab += f"; Mundlak age terms p {o['mundlak_age']['test'][1]:.2g}, q = 2"
        handles.append(plt.Line2D([], [], color=COLOURS[k], lw=1.5, label=lab + ")"))
    try:
        fig.legend(handles=handles, fontsize=6.5, frameon=False, loc="outside lower center")
    except ValueError:  # matplotlib < 3.7
        ax0.legend(handles=handles, fontsize=6.5, frameon=False, loc="best")
    files = [Path(folder) / f"curvature_bl_fu_age_or{KIND['suffix']}.{ext}" for ext in ("pdf", "png")]
    for f in files:
        fig.savefig(f, dpi=200)
    plt.close(fig)
    return files


def analyse(C, P, followup, nodes=30, mundlak=False, loo=False):
    """Base and extended fit and LR test (q = 1) of one part, the age x curvature model; with mundlak also the Mundlak
    split, its age interactions and (with loo) its leave-one-out refits."""
    y, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    out = {"n": (int(C["id"].nunique()), len(C), int(y.sum()), int(C.groupby("id")["y"].max().sum())),
           "by seg": {s: (int((C["seg"] == s).sum()), int(C.loc[C["seg"] == s, "y"].sum())) for s in SEGS}}
    out["quintiles"] = quintiles(C)
    if not s06.enough(y):
        return out
    fits = {}
    for m in ("base", "extended"):
        X, names = design(C, P, m, followup=followup)
        fits[m] = s06.fit_glmm(X, y, ids, nodes) | {"names": names, "X": X}
    out["fits"] = fits
    out["test"] = (*helpers.lr_test(fits["base"], fits["extended"], 1), 1)
    out["age"] = age_model(C, P, fits["extended"], followup, nodes)
    out["same segment"] = same_segment(C, P, followup)
    if mundlak:
        X, names = design(C, P, "mundlak", followup=followup)
        out["mundlak"] = s06.fit_glmm(X, y, ids, nodes) | {"names": names, "X": X}
        out["mundlak_age"] = mundlak_age(C, P, out["mundlak"], nodes)
        if loo:
            out["loo"] = leave_one_out(C, P, followup, nodes)
    return out


def same_segment(C, P, followup):
    """The extended model as a logistic GLM without the person random intercept: with segment intercepts and no
    person term, the curvature slope compares each segment only with the same segment of other participants.
    Standard errors robust to the clustering by participant (sandwich, G / (G - 1)); Wald p. Returns
    {"or": (b, se), "p": p, "se naive": se} or None with too few events."""
    y = C["y"].to_numpy(float)
    if not s06.enough(y):
        return None
    X, names = design(C, P, "extended", followup=followup)
    f = helpers.fit_glm(X, y)
    score = X * (y - expit(X @ f["beta"]))[:, None]
    S = pd.DataFrame(score).groupby(C["id"].to_numpy()).sum().to_numpy()
    g = len(S)
    V = f["cov"] @ (S.T @ S) @ f["cov"] * g / (g - 1)
    k = names.index(CURV)
    b, se = f["beta"][k], float(np.sqrt(V[k, k]))
    return {"or": (b, se), "p": float(2 * norm.sf(abs(b) / se)), "se naive": f["se"][k]}


def leave_one_out(C, P, followup, nodes):
    """The Mundlak model refitted without each participant with the outcome (scales from all rows). Returns the
    number of refits and per component ("between", "within") the log ORs and SEs of the refits."""
    y = C["y"].to_numpy(float)
    cases = C.loc[y == 1, "id"].unique()
    out = {"between": [], "within": []}
    for i in cases:
        D = C[C["id"] != i]
        X, names = design(D, P, "mundlak", ref=C, followup=followup)
        f = s06.fit_glmm(X, D["y"].to_numpy(float), D["id"].to_numpy(), nodes)
        for key, n in (("between", BETWEEN), ("within", WITHIN)):
            k = names.index(n)
            out[key].append((f["beta"][k], f["se"][k]))
    return {"n": len(cases)} | {k: np.array(v).reshape(-1, 2) for k, v in out.items()}


def ungradable(U, nodes, person=False):
    """Ungraded by curvature: per fifth of curvature (within segment; for person=True the person mean, already
    standardised) the rows, the ungraded ones and the share with its Wilson CI; and the OR per SD of curvature for
    being ungraded (segment rows: GLMM with segment intercepts and a person random intercept; persons: GLM)."""
    if person:
        z = U["T"].astype(float)
    else:
        g = U.groupby("seg")["T"]
        z = (U["T"] - g.transform("mean")) / g.transform("std")
    Q = quintiles(pd.DataFrame({"seg": "all", "T": z, "y": U["ungraded"]})) if person else \
        quintiles(U.assign(y=U["ungraded"]))
    out = {"fifths": Q, "n": (len(U), int(U["ungraded"].sum()))}
    y = U["ungraded"].to_numpy(float)
    if len(U) and s06.enough(y):
        zs = (z / z.std()).to_numpy(float)
        if person:
            f = helpers.fit_glm(np.column_stack([np.ones(len(U)), zs]), y)
        else:
            segs = [sg for sg in SEGS if sg in set(U["seg"])]
            X = np.column_stack([(U["seg"] == sg).to_numpy(float) for sg in segs] + [zs])
            f = s06.fit_glmm(X, y, U["id"].to_numpy(), nodes)
        out["or"] = (f["beta"][-1], f["se"][-1])
    return out


def age_gap(C, P):
    """Curvature by age at baseline (part A): per participant the mean standardised curvature over their segments,
    their group (the outcome in any segment) and age. Returns the table per fifth of age and group and the least-squares
    change of the gap per 10 years with its 95% CI."""
    from scipy.stats import t as tdist
    g = C.groupby("seg")["T"]
    z = (C["T"] - g.transform("mean")) / g.transform("std")
    D = pd.DataFrame({"z": z, "y": C["y"], "id": C["id"]}).groupby("id").agg(z=("z", "mean"), g=("y", "max"))
    D["age"] = P.loc[D.index, "age"].astype(float)
    D = D.dropna()
    D["fifth"] = pd.qcut(D["age"], 5, labels=False, duplicates="drop") + 1
    rows = []
    for (f, grp), d in D.groupby(["fifth", "g"]):
        n = len(d)
        if n >= MIN_CELL:
            m, sd = d["z"].mean(), d["z"].std()
            h = tdist.ppf(0.975, n - 1) * sd / np.sqrt(n) if n > 1 else np.nan
        else:
            m = h = np.nan
        rows.append(dict(fifth=int(f), g=int(grp), age_lo=D.loc[D["fifth"] == f, "age"].min(),
                         age_hi=D.loc[D["fifth"] == f, "age"].max(), age_mid=D.loc[D["fifth"] == f, "age"].median(),
                         n=n, mean=m, lo=m - h, hi=m + h))
    T = pd.DataFrame(rows)
    out = {"table": T, "n": (int((D["g"] == 0).sum()), int((D["g"] == 1).sum()))}
    if min(out["n"]) >= MIN_CELL:
        az = (D["age"] - D["age"].mean()) / D["age"].std()
        X = np.column_stack([np.ones(len(D)), D["g"], az, D["g"] * az])
        beta, *_ = np.linalg.lstsq(X, D["z"].to_numpy(), rcond=None)
        res = D["z"].to_numpy() - X @ beta
        s2 = res @ res / (len(D) - X.shape[1])
        V = s2 * np.linalg.pinv(X.T @ X)
        per10 = 10 / D["age"].std()
        b, se = beta[3] * per10, np.sqrt(V[3, 3]) * per10
        q = tdist.ppf(0.975, len(D) - X.shape[1])
        out["trend"] = (b, b - q * se, b + q * se, beta[1], np.sqrt(V[1, 1]))
    return out


def plot_age(gap, folder):
    """Mean standardised curvature per fifth of age, the two groups of part A, t 95% CI. Returns the pdf and png."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    T = gap["table"]
    fig, ax = plt.subplots(figsize=(4.6, 3.2), constrained_layout=True)
    for g, col, lab in ((0, helpers.SERIES[1], KIND["control"]), (1, helpers.SERIES[0], outcome_name())):
        d = T[(T["g"] == g) & T["mean"].notna()]
        off = (g - 0.5) * 0.12
        ax.errorbar(d["fifth"] + off, d["mean"], yerr=[d["mean"] - d["lo"], d["hi"] - d["mean"]], fmt="o-", ms=4,
                    lw=1.1, capsize=0, color=col, label=f"{lab} (n {count(gap['n'][g])})")
    ax.axhline(0, color=helpers.INK2, lw=0.8)
    ticks = T.drop_duplicates("fifth").sort_values("fifth")
    ax.set_xticks(list(ticks["fifth"]))
    ax.set_xticklabels([f"{lo:.0f}-{hi:.0f}" for lo, hi in zip(ticks["age_lo"], ticks["age_hi"])], fontsize=8)
    ax.tick_params(axis="y", labelsize=8)
    ax.set_xlabel("Age at baseline (fifths, years)", fontsize=8.5, color=helpers.INK2)
    ax.set_ylabel("Mean curvature (SD within segment)", fontsize=8.5, color=helpers.INK2)
    ax.set_title("Baseline scans: curvature by age", fontsize=8.5, color=helpers.INK, loc="left")
    ax.legend(fontsize=7, frameon=False)
    helpers.style(ax)
    files = [Path(folder) / f"curvature_bl_fu_age{KIND['suffix']}.{ext}" for ext in ("pdf", "png")]
    for f in files:
        fig.savefig(f, dpi=200)
    plt.close(fig)
    return files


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
    fig, axes = plt.subplots(1, len(outs), figsize=(3.3 * len(outs), 3.0), constrained_layout=True, squeeze=False)
    for ax, (k, o) in zip(axes[0], outs.items()):
        Q = o["quintiles"]
        ax.errorbar(Q.index, 100 * Q["rate"], yerr=[100 * (Q["rate"] - Q["lo"]), 100 * (Q["hi"] - Q["rate"])],
                    fmt="o", ms=4, lw=1.1, capsize=0, color=COLOURS[k])
        ax.axhline(100 * Q["k"].sum() / Q["n"].sum(), color=helpers.INK2, lw=0.8, ls="--")
        ax.set_xticks(list(Q.index))
        ax.set_xticklabels(["1\nstraightest", "2", "3", "4", "5\nmost curved"][:len(Q)], fontsize=8)
        ax.set_ylim(bottom=0)
        ax.tick_params(axis="y", labelsize=8)
        ax.set_xlabel("Fifth of curvature (within segment)", fontsize=8.5, color=helpers.INK2)
        ax.set_ylabel(f"Segments with {outcome_name()} (%)", fontsize=8.5, color=helpers.INK2)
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
    ax.set_title(f"Curvature GLMM, outcome {outcome_name()} in a segment", fontsize=8.5, color=helpers.INK)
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
    b = "incident obstructive coronary plaque"
    return {"A": f"segment graded {g} in the baseline scan", "B": f"segment graded {g} at follow-up ({b})"}[key]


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
    sg = out.get("same segment")
    if sg:
        L += ["### Same segment, between participants\n",
              f"Curvature OR per SD {helpers.or_ci(*sg['or'])}, Wald p = {sg['p']:.3g} (SE {sg['or'][1]:.3f} robust to "
              f"the clustering by participant, {sg['se naive']:.3f} naive).\n",
              "The extended model as a logistic GLM without the person random intercept: with segment intercepts and "
              "no person term, each segment is compared only with the same segment of other participants, never with "
              "another segment of the same participant. The OR is population-averaged, so it lies closer to 1 than "
              "the conditional OR above even when the two describe the same association. It still mixes a curved "
              "tree and a curved segment; only the within-person OR of the Mundlak split separates them.\n"]
    a = out["age"]
    L += ["### Age x curvature\n", s06.test_line("LR test, age x curvature (extended vs + interaction)", a["test"]), "",
          f"Interaction OR (per SD of age, per SD of curvature): "
          f"{helpers.or_ci(a['fit']['beta'][-1], a['fit']['se'][-1])}.\n"]
    L += helpers.md_table(["age percentile", "age (years)", "curvature OR per SD (95% CI)"],
                          [(q, f"{age:.0f}", helpers.or_ci(b, se)) for q, age, b, se in a["at"]])
    L += [s06.test_line("LR test, bend: + age^2 x curvature (straight line vs bend)", a["quadratic"]), ""]
    T = a["thirds"]
    L += ["Thirds of age: curvature OR per SD from one model with a curvature slope per third (risk factors and segment "
          f"intercepts shared); not estimated below {MIN_CELL} segment rows with or without the outcome.\n"]
    L += helpers.md_table(["third", "age (years)", "participants", "segment rows with the outcome",
                           "participants with the outcome", "curvature OR per SD (95% CI)"],
                          [(r.third, f"{r.age_lo:.0f}-{r.age_hi:.0f}", count(r.n), count(r.events), count(r.people),
                            helpers.or_ci(r.b, r.se) if np.isfinite(r.b) else "too few events")
                           for r in T.itertuples()])
    L += ["If selection drives a difference in direction between the parts, the part B OR moves away from the part A "
          "direction as age rises; the same OR at every age speaks against it. Age also stands for vessel ageing. "
          "Read the line only where the thirds have events: a young third with few events means the line there is "
          "carried by the older ages.\n"]
    if "gap" in out:
        G = out["gap"]
        L += ["### Curvature by age at baseline\n",
              "Per participant the mean of their standardised curvatures (within segment) over their segments; "
              f"groups by the outcome in any segment. Means not shown below {MIN_CELL}.\n"]
        T = G["table"]
        L += helpers.md_table(["age fifth", "years", "group", "n", "mean curvature, SD (95% CI)"],
                              [(int(r.fifth), f"{r.age_lo:.0f}-{r.age_hi:.0f}",
                                outcome_name() if r.g else KIND["control"], count(r.n),
                                "-" if not np.isfinite(r.mean) else f"{r.mean:+.2f} ({r.lo:+.2f} to {r.hi:+.2f})")
                               for r in T.itertuples()])
        if "trend" in G:
            b, lo, hi, gap0, _ = G["trend"]
            L += [f"Gap at the mean age ({outcome_name()} minus {KIND['control']}): {gap0:+.3f} SD. Change of the gap "
                  f"per 10 years of age: {b:+.3f} SD (95% CI {lo:+.3f} to {hi:+.3f}); least squares, mean curvature ~ "
                  "group + age + group x age. Selection predicts a gap that widens with age in the direction "
                  "curvature promotes plaque.\n"]
    if "mundlak" in out:
        L += ["### Mundlak split of curvature\n"] + s06.coef_table({"Mundlak": out["mundlak"]}) + [""]
        L += ["Between person: the person's mean of the standardised curvatures over their segments; within person: "
              "each segment's deviation from that mean. Estimates only, no test. Only the participants with the "
              "outcome in some segment have segments with and without it, so the within-person OR rests on them.\n"]
    if "mundlak_age" in out:
        M = out["mundlak_age"]
        L += ["### Mundlak split by age\n",
              s06.test_line("LR test, age x person mean and age x deviation (Mundlak vs + both interactions)",
                            M["test"]), "",
              "Interaction ORs (per SD of age, per SD of the component): between person "
              f"{helpers.or_ci(M['fit']['beta'][-2], M['fit']['se'][-2])}, within person "
              f"{helpers.or_ci(M['fit']['beta'][-1], M['fit']['se'][-1])}.\n"]
        rows = []
        for pan in ("between", "within"):
            c = M["curves"][pan]
            orr, lo, hi = or_by_age(c, [a for _, a in c["pct"]])
            rows += [(PANELS[pan], q, f"{a:.0f}", f"{o:.2f} ({l:.2f} to {h:.2f})")
                     for (q, a), o, l, h in zip(c["pct"], orr, lo, hi)]
        L += helpers.md_table(["component", "age percentile", "age (years)", "OR per SD (95% CI)"], rows)
        Tb, Tw = M["thirds"]["between"], M["thirds"]["within"]
        L += ["Thirds of age: one model with a slope per third for each component (six slopes).\n"]
        L += helpers.md_table(["third", "age (years)", "segment rows with the outcome", "between person OR (95% CI)",
                               "within person OR (95% CI)"],
                              [(b.third, f"{b.age_lo:.0f}-{b.age_hi:.0f}", count(b.events),
                                *(helpers.or_ci(r.b, r.se) if np.isfinite(r.b) else "too few events" for r in (b, w)))
                               for b, w in zip(Tb.itertuples(), Tw.itertuples())])
        L += ["Selection at the plaque-free baseline acts on the person and so on the between-person OR; a "
              "within-person OR that falls with age is not explained by it.\n"]
    if "loo" in out:
        o = out["loo"]
        L += ["### Leave one out\n",
              f"The Mundlak model refitted {o['n']} times, each time without one participant with the outcome "
              "(scales from all rows).\n"]
        rows = []
        for key in ("between", "within"):
            b, se = o[key][:, 0], o[key][:, 1]
            full = out["mundlak"]["names"].index(BETWEEN if key == "between" else WITHIN)
            rows.append((PANELS[key], helpers.or_ci(out["mundlak"]["beta"][full], out["mundlak"]["se"][full]),
                         *(f"{np.exp(v):.2f}" for v in (b.min(), np.median(b), b.max())),
                         f"{int(((b + 1.96 * se) < 0).sum())} below, {int(((b - 1.96 * se) > 0).sum())} above"))
        L += helpers.md_table(["component", "all participants OR (95% CI)", "smallest", "median", "largest",
                               "refits with the 95% CI excluding 1"], rows)
    for key, label in (("segments", "segment rows"), ("persons", "participants (FU scan too poor or missing)")):
        if key not in out.get("ungradable", {}):
            continue
        g = out["ungradable"][key]
        Q = g["fifths"]
        L += [f"### Ungradable by curvature: {label}\n",
              f"{count(g['n'][0])} {'segment rows' if key == 'segments' else 'participants'}, {count(g['n'][1])} "
              "ungraded. Fifth 1 is the straightest"
              + (" (person mean of the within-segment standardised curvatures)" if key == "persons" else
                 " (within segment)") + "; Wilson 95% CI.\n"]
        L += helpers.md_table(["fifth", "rows", "ungraded", "% (95% CI)"],
                              [(q, count(r.n), count(r.k), f"{100 * r.rate:.1f} ({100 * r.lo:.1f} to {100 * r.hi:.1f})")
                               for q, r in Q.iterrows()])
        if "or" in g:
            L += [("Logistic GLMM, ungraded ~ segment intercepts + curvature, person random intercept"
                   if key == "segments" else "Logistic GLM, ungraded ~ person mean curvature")
                  + f": OR per SD {helpers.or_ci(*g['or'])}.\n"]
    return L


def report(parts, script=None):
    """parts: {key of PARTS: (flow, analyse output)}."""
    code = hashlib.sha256(Path(script).read_bytes()).hexdigest()[:12] if script else "-"
    L = [f"# Curvature and {KIND['plaque']} ({KIND['grade']}): at baseline and 10 years later\n",
         f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Logit link. Script sha256 {code}. Exploratory "
         "(2026-12-08), not prespecified.\n",
         "Segment-level logistic GLMM with a person random intercept over the nine LAD, LCx and RCA segments; base = "
         "segment intercepts + the six risk factors (+ log follow-up in part B); extended adds curvature per SD within segment.\n", "## Summary\n"]
    summ = []
    for key, (_, out) in parts.items():
        cells = (parts_title(key), count(out["n"][0]), count(out["n"][2]))
        sg = out.get("same segment")
        summ.append(cells + ((curvature_or(out), f"{out['test'][1]:.3g}") if "fits" in out else ("not fitted", ""))
                    + ((helpers.or_ci(*sg["or"]), f"{sg['p']:.3g}") if sg else ("", "")))
    L += helpers.md_table(["part", "participants", "segment events", "curvature OR per SD (95% CI)", "LR p (q = 1)",
                           "same segment, between participants: OR (95% CI)", "Wald p"], summ)
    L += [f"Forest plot of the ORs of the extended models: curvature_bl_fu_forest{KIND['suffix']}.pdf (and .png). "
          f"Outcome by fifth of curvature: curvature_bl_fu_quintiles{KIND['suffix']}.pdf (and .png). Curvature "
          f"by age at baseline: curvature_bl_fu_age{KIND['suffix']}.pdf (and .png). Curvature OR across age, both "
          f"parts: curvature_bl_fu_age_or{KIND['suffix']}.pdf (and .png).\n"]
    rows = [(parts_title(k), *[f"{a:.0f} y: {helpers.or_ci(b, se)}" for _, a, b, se in o["age"]["at"]],
             f"{o['age']['test'][1]:.3g}", f"{o['age']['quadratic'][1]:.3g}",
             " / ".join(str(count(e)) for e in o["age"]["thirds"]["events"]))
            for k, (_, o) in parts.items() if "age" in o]
    if rows:
        L += ["Curvature OR per SD at the 10th, 50th and 90th percentile of age (age x curvature model), the LR tests of "
              "the slope and of a bend, and the segment rows with the outcome in the young / middle / old third:\n"]
        L += helpers.md_table(["part", "young", "middle", "old", "LR p, interaction (q = 1)", "LR p, bend (q = 1)",
                               "events by third"], rows)
    L += ["Caveats: part A compares the groups after the disease is present; plaque narrows the lumen and "
          "can move the centerline skeletonised from it, so a difference there can be the plaque's effect on the "
          + "measurement. "
          + (f"Part A leaves out scans with plaque below {KIND['grade']}, which inflates the random-intercept SD. "
             if KIND["group_rank"] == KIND["min_rank"] else
             "Part A takes every scan that is plaque-free or has plaque in the nine segments (scans with plaque only "
             "outside them are left out); segments with minimal or mild plaque count as 0. ")
          + "Part B's LR test is the prespecified curvature test of the thesis. No part is causal.\n"]
    for key, (flow, out) in parts.items():
        L += part_text(key, flow, out)
    return "\n".join(L)


# ---------------------------------------------------------------- checks (no data)

def _simulated(rng, m=1200, effect=0.5, sigma=1.0, followup=True, inter=0.0):
    """(P, C) with a planted curvature log-OR `effect` per SD (changing by `inter` per SD of age) and a person random
    intercept."""
    ids = [f"{i:05d}" for i in range(m)]
    P = pd.DataFrame({"age": rng.normal(58, 9, m), "sbp": rng.normal(134, 18, m), "tc": rng.normal(5.5, 1, m),
                      "hdl": rng.normal(1.6, 0.5, m), "male": rng.integers(0, 2, m).astype(float),
                      "smoking": rng.integers(0, 2, m).astype(float),
                      "years": rng.uniform(8, 12, m) if followup else np.nan}, index=ids)
    b = rng.normal(0, sigma, m)
    C = pd.DataFrame([(i, s) for i in ids for s in SEGS], columns=["id", "seg"])
    C["T"] = rng.normal(0.06, 0.02, len(C))
    z = (C["T"] - 0.06) / 0.02
    age = C["id"].map(P["age"])
    eta = -2.5 + (effect + inter * (age - 58) / 9) * z + 0.3 * (C["seg"] == "plad") + np.repeat(b, len(SEGS)) \
        + 0.04 * (age - 58)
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
    flow, P, C, U = scan_rows(bl, have, F)
    assert set(C["id"]) <= set(P.index) and P["years"].isna().all()
    assert U["segments"]["ungraded"].sum() == 1 and len(U["segments"]) >= len(C)
    assert not set(sick[10:]) & set(C["id"]), "scans with only non-obstructive plaque must be left out"
    assert C.loc[C["id"].isin(sick[:10]) & (C["seg"] == "plad"), "y"].eq(1).all()
    assert C.loc[C["id"].isin(sick[:3]) & (C["seg"] == "mlad"), "y"].eq(0).all()
    assert not ((C["id"] == sick[3]) & (C["seg"] == "dcx")).any(), "an ungraded segment must be left out"
    clean = bl.index[(bl["ct_cag_sis"].astype(float) == 0)]
    assert C.loc[C["id"].isin(clean), "y"].eq(0).all()
    assert C["T"].notna().all() and flow["segment rows left out: ungraded in the BL read"] == 1
    assert s06.starts_of(C["id"].to_numpy()).size == C["id"].nunique(), "rows must be grouped by participant"

    _, P3, C3, U3 = followup_rows(*helpers.synthetic(n=120))
    assert U3["segments"]["ungraded"].sum() >= 1 and set(U3["segments"]["id"]) >= set(C3["id"])
    assert U3["persons"]["ungraded"].sum() >= 1, "synthetic ids 1-4 have an unevaluable FU scan"
    assert C3["y"].notna().all() and C3["T"].notna().all() and P3.loc[C3["id"].unique(), "years"].gt(0).all()
    print(f"rows: A {C['id'].nunique()} participants, {len(C)} rows; B {C3['id'].nunique()} participants")


def check_models():
    rng = np.random.default_rng(3)
    outs = {}
    for key, followup in (("A", False), ("B", True)):
        P, C = _simulated(rng, followup=followup)
        outs[key] = out = analyse(C, P, followup, nodes=20, mundlak=True)
        f = out["fits"]["extended"]
        k = f["names"].index(CURV)
        assert ("log follow-up" in f["names"]) == followup
        assert abs(f["beta"][k] - 0.5) < 4 * f["se"][k], (f["beta"][k], f["se"][k])
        assert out["test"][1] < 0.001, out["test"]
        print(f"{key}: curvature OR {curvature_or(out)} (true {np.exp(0.5):.2f}), LR p {out['test'][1]:.2g}, "
              f"s {f['sigma']:.2f} (true 1.00)")
        sg = out["same segment"]
        marg = 0.5 / np.sqrt(1 + 0.346)  # population-averaged log-OR of a conditional 0.5 with s = 1 (Zeger 1988)
        assert abs(sg["or"][0] - marg) < 4 * sg["or"][1], (sg["or"], marg)
        assert sg["or"][1] > sg["se naive"], "the rows of one participant are correlated"
        print(f"{key}: same segment, between participants OR {helpers.or_ci(*sg['or'])} (about {np.exp(marg):.2f}), "
              f"robust SE {sg['or'][1]:.3f} vs naive {sg['se naive']:.3f}")
    for key, o in outs.items():
        m = o["mundlak"]
        assert ("log follow-up" in m["names"]) == (key == "B")
        Xe = o["fits"]["extended"]["X"]
        assert np.allclose(m["X"][:, -2] + m["X"][:, -1], Xe[:, -1]), "mean + deviation = curvature"
        kw = m["names"].index("curvature, deviation from person mean (per SD)")
        assert abs(m["beta"][kw] - 0.5) < 4 * m["se"][kw], (m["beta"][kw], m["se"][kw])  # planted within person
    rng2 = np.random.default_rng(11)
    P, C = _simulated(rng2, m=300, followup=True)
    C = C[(C["y"] == 0) | C["id"].isin(C.loc[C["y"] == 1, "id"].unique()[:12])]  # 12 participants with the outcome
    small = analyse(C, P, True, nodes=10, mundlak=True, loo=True)
    lo, kw = small["loo"], small["mundlak"]["names"].index(WITHIN)
    assert lo["n"] == len(lo["within"]) == 12
    assert lo["within"][:, 0].min() <= small["mundlak"]["beta"][kw] <= lo["within"][:, 0].max()
    outs["B"]["loo"] = lo
    P, C = _simulated(rng2, m=800)
    g = C.groupby("seg")["T"]
    z = (C["T"] - g.transform("mean")) / g.transform("std")
    U = C.assign(ungraded=(rng2.random(len(C)) < expit(-3 + 0.7 * z)).astype(float))
    ug = ungradable(U, nodes=20)
    assert abs(ug["or"][0] - 0.7) < 4 * ug["or"][1], ug["or"]
    assert ug["fifths"]["rate"].iloc[-1] > ug["fifths"]["rate"].iloc[0]
    pm = pd.DataFrame({"T": rng2.normal(size=2000)})
    pm["ungraded"] = (rng2.random(2000) < expit(-2 + 0.5 * pm["T"])).astype(float)
    up = ungradable(pm, nodes=20, person=True)
    assert abs(up["or"][0] - 0.5) < 4 * up["or"][1], up["or"]
    outs["B"]["ungradable"] = {"segments": ug, "persons": up}
    print(f"leave one out: {lo['n']} refits, within-person OR {np.exp(lo['within'][:, 0].min()):.2f} to "
          f"{np.exp(lo['within'][:, 0].max()):.2f}; ungradable OR per SD {np.exp(ug['or'][0]):.2f} (true "
          f"{np.exp(0.7):.2f}), persons {np.exp(up['or'][0]):.2f} (true {np.exp(0.5):.2f})")
    flow = {"participants": 1200}
    text = report({k: (flow, o) for k, o in outs.items()})
    assert "### Leave one out" in text and text.count("### Ungradable by curvature") == 2
    assert "## Summary" in text and all(parts_title(k) in text for k in PARTS)
    assert text.count("### Same segment, between participants") == 2
    assert text.count("### Mundlak split of curvature") == 2 and "deviation from person mean" in text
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
    use("split")
    try:
        text = report({k: (flow, o) for k, o in outs.items()})
        assert "obstructive plaque vs not obstructive" in text and "minimal or worse" not in text
        with tempfile.TemporaryDirectory() as d:
            assert all(f.name.startswith("curvature_bl_fu_forest_obstructive_vs_not") for f in plot_forest(outs, d))
    finally:
        use("obstructive")
    assert set(KINDS) == {"obstructive", "split"} and all(k["min_rank"] == MODERATE for k in KINDS.values())
    print("obstructive vs not version: labels and file names; every version has moderate or worse as the outcome")


def check_age():
    """A planted age x curvature effect is recovered, and the baseline gap check finds a planted widening gap."""
    rng = np.random.default_rng(5)
    P, C = _simulated(rng, m=2000, followup=True, inter=-0.4)
    out = analyse(C, P, True, nodes=20, mundlak=True)
    f = out["age"]["fit"]
    assert f["names"][-1] == INTER and abs(f["beta"][-1] + 0.4) < 4 * f["se"][-1], (f["beta"][-1], f["se"][-1])
    ors = [b for _, _, b, _ in out["age"]["at"]]
    assert ors[0] > ors[1] > ors[2], "planted: the curvature OR falls with age"
    T = out["age"]["thirds"]
    assert list(T["third"]) == [1, 2, 3] and T["n"].sum() == C["id"].nunique() and T["events"].sum() == C["y"].sum()
    assert T["b"].notna().all() and T["b"].iloc[0] > T["b"].iloc[1] > T["b"].iloc[2], T["b"]
    assert out["age"]["quadratic"][2] == 1 and np.isfinite(out["age"]["quadratic"][1])
    M = out["mundlak_age"]
    fw = M["fit"]
    assert fw["names"][-1].endswith(WITHIN) and abs(fw["beta"][-1] + 0.4) < 4 * fw["se"][-1], (fw["beta"][-1],
                                                                                              fw["se"][-1])
    assert M["test"][2] == 2 and M["test"][1] < 0.001, M["test"]
    for pan in ("between", "within"):
        Tm = M["thirds"][pan]
        assert Tm["b"].notna().all() and Tm["events"].sum() == C["y"].sum()
    assert M["thirds"]["within"]["b"].iloc[0] > M["thirds"]["within"]["b"].iloc[2], M["thirds"]["within"]["b"]
    print(f"Mundlak by age: within-person interaction {fw['beta'][-1]:+.2f} (true -0.40), between "
          f"{fw['beta'][-2]:+.2f} (SE {fw['se'][-2]:.2f}), LR p {M['test'][1]:.2g} (q = 2)")
    print("age thirds: curvature OR " + ", ".join(f"{r.age_lo:.0f}-{r.age_hi:.0f} y {np.exp(r.b):.2f} ({r.events} events)"
                                                 for r in T.itertuples())
          + f"; bend LR p {out['age']['quadratic'][1]:.2g} (planted straight)")
    print(f"age x curvature: interaction {f['beta'][-1]:+.2f} (true -0.40 per SD of age), curvature OR at "
          + ", ".join(f"{a:.0f} y {np.exp(b):.2f}" for _, a, b, _ in out["age"]["at"])
          + f", LR p {out['age']['test'][1]:.2g}")

    m = 3000  # baseline: cases' curvature rises with age faster than controls'
    ids = [f"{i:05d}" for i in range(m)]
    age = rng.uniform(45, 80, m)
    g = (rng.random(m) < 0.3).astype(float)
    shift = g * 0.03 * (age - 62)  # gap of 0.3 SD per 10 years
    P = pd.DataFrame({"age": age}, index=ids)
    C = pd.DataFrame([(i, s) for i in ids for s in SEGS], columns=["id", "seg"])
    C["T"] = 0.06 + 0.02 * (rng.normal(size=len(C)) + np.repeat(shift, len(SEGS)))
    C["y"] = np.repeat(g, len(SEGS)) * (C["seg"] == "plad")
    gap = age_gap(C, P)
    b, lo, hi, *_ = gap["trend"]
    assert lo < 0.3 < hi and lo > 0, (b, lo, hi)
    assert set(gap["table"]["fifth"]) == {1, 2, 3, 4, 5}
    with tempfile.TemporaryDirectory() as d:
        assert all(f.stat().st_size > 0 for f in plot_age(gap, d))
    lo_or = or_by_age(out["age"]["curve"], [a for _, a, _, _ in out["age"]["at"]])[0]
    assert np.allclose(np.log(lo_or), [b for _, _, b, _ in out["age"]["at"]]), "the curve matches the table"
    with tempfile.TemporaryDirectory() as d:
        files = plot_age_or({"A": out, "B": out}, d)
        assert len(files) == 2 and all(f.stat().st_size > 0 for f in files)
    text = report({"A": ({"n": m}, out | {"gap": gap}), "B": ({"n": m}, out)})
    assert "### Age x curvature" in text and "### Curvature by age at baseline" in text and "per 10 years" in text
    assert "Thirds of age" in text and "bend" in text and "### Mundlak split by age" in text
    print(f"baseline gap: change per 10 years {b:+.3f} SD (95% CI {lo:+.3f} to {hi:+.3f}; planted +0.300)")


def check_split_rows():
    """With KINDS "split", every scan enters with all its segments: moderate or worse 1, none, minimal or mild 0."""
    bl, _, have, F = helpers.synthetic(n=120)
    bl, sick = _with_grades(bl)
    _, _, Co, _ = scan_rows(bl, have, F)
    _, _, C3o, _ = followup_rows(*helpers.synthetic(n=120))
    use("split")
    try:
        flow, _, C, _ = scan_rows(bl, have, F)
        _, _, C3, _ = followup_rows(*helpers.synthetic(n=120))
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
    check_age()
    check_rows()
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
    _, D = helpers.groups(bl, have_bl, 1, "plaque")  # scans with any plaque cover the scans of both versions
    if args.from_rows:
        FA = pd.read_csv(rows / "baseline_features.csv", dtype={"id": str})
    else:
        rows.mkdir(parents=True, exist_ok=True)
        FA = feature_rows(D, ct_rows, args.workers, args.limit)
        FA.to_csv(rows / "baseline_features.csv", index=False)

    have, FB = helpers.load_rows(ct_rows)
    for kind in KINDS:
        use(kind)
        flowA, PA, CA, UA = scan_rows(bl, have_bl, FA)
        flowB, PB, CB, UB = followup_rows(bl, fu, have, FB)
        parts = {"A": (flowA, analyse(CA, PA, False, args.nodes, mundlak=True, loo=True)),
                 "B": (flowB, analyse(CB, PB, True, args.nodes, mundlak=True, loo=True))}
        parts["A"][1]["ungradable"] = {"segments": ungradable(UA["segments"], args.nodes)}
        parts["B"][1]["ungradable"] = {"segments": ungradable(UB["segments"], args.nodes),
                                       "persons": ungradable(UB["persons"], args.nodes, person=True)}
        parts["A"][1]["gap"] = age_gap(CA, PA)
        text = report(parts, __file__)
        out = Path(args.out)
        out = out.with_name(out.stem + KIND["suffix"] + out.suffix)
        out.write_text(text, encoding="utf-8")
        print(text)
        files = plot_forest({k: o for k, (_, o) in parts.items()}, out.parent) \
            + plot_quintiles({k: o for k, (_, o) in parts.items()}, out.parent) \
            + plot_age(parts["A"][1]["gap"], out.parent) \
            + plot_age_or({k: o for k, (_, o) in parts.items()}, out.parent)
        print(f"written to {out}; figures: {', '.join(str(f) for f in files)}; feature rows in {rows}")


if __name__ == "__main__":
    sys.exit(main())
