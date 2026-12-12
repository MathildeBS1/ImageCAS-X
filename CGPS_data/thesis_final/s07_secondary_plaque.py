"""Secondary Analyses (sec:method-secondary): severity and the cross-sectional comparison (2026-12-10), and the exploratory baseline comparisons.

    python CGPS_data/thesis_final/s07_secondary_plaque.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/s07_secondary_plaque.py --check               # every check of this section, no data

Commands (baseline and interval were scripts of their own until 2026-12-06; each docstring is DOC_<COMMAND> below):
  severity               Do the angle, |a| and curvature go with the severity of the plaque that develops? (partial proportional odds)
  cross                  The geometry and plaque in the same baseline scan, any plaque and severity, beside the longitudinal models
  baseline               Exploratory: does the baseline geometry differ between plaque-free participants and those with obstructive plaque at baseline?
  interval               Exploratory: where along each segment does the first FPCA component differ between plaque-free participants and those with plaque

The file keeps its name. Until 2026-12-10 sec:method-secondary was the refit of the main models in participants with
plaque at baseline (s06 --rows-plaque, removed); the user replaced it with severity and cross. Shared functions are
in helpers.py.
"""

import argparse
import os
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))  # figure_colours
from figure_colours import INK, INK2, PALETTE, SERIES, diverging_cmap  # noqa: E402  (the thesis colour scheme)
import helpers  # noqa: E402
from helpers import MIN_CELL  # noqa: E402


# ====================================================================================================
# baseline: was CGPS_data/thesis_final/baseline_plaque_geometry.py
# ====================================================================================================

DOC_BASELINE = """Does the baseline geometry differ between plaque-free participants and those with obstructive plaque at baseline?

    python CGPS_data/thesis_final/s07_secondary_plaque.py baseline [--rows DIR] [--ct-rows DIR] [--workers 8] [--limit N]
                                                              [--perm 2000] [--boot 500] [--from-rows] [--out MD]
    python CGPS_data/thesis_final/s07_secondary_plaque.py baseline --check   # synthetic data, needs no data

Written 2026-12-05 (user: "make a test with, adjusted for all of the risk factors, are there a significant difference
between the geometric features in people who are plaque free and have obstructive plaque at baseline scans ... angle,
assymetry average curvature and see if their first 3 shapes differ in fpca"; then for the FPCA: "only pLAD and mLAD,
... the shape fitted in the two groups seperately and them overlaid in a same plot"). Plan hashed-toasting-wren.
Groups made specific to each feature the same day (user: "the groups that has obstructive plaque needs to have it in
pLAD or and pLCx, for the average curvature ... the segment compared to with the sick cohort needs to have it in that
segment to be included. the same for fpca").

Cross-sectional, BL data only: no FU scan and no plaque outcome is read, so the prespecified tests are untouched.
Exploratory; not part of the thesis models.

Design:
  groups      from the BL visual read, one comparison per feature. plaque-free (0): ct_cag_sis == 0 and
              ct_cag_sss == 0 (as helpers.cohort), so no plaque in any segment; the same group in every
              comparison. obstructive (1), graded moderate or worse at BL in the segments of the feature: the angle
              and the asymmetry, the proximal LAD or proximal LCx (helpers.BIF_SEGS); the average curvature and
              the FPCA of a segment, that segment. Everyone else is left out of that comparison (plaque below moderate,
              or obstructive plaque only elsewhere; such participants can still enter the comparison of another
              segment). Both groups need the pruned BL tracer files and the six risk factors (helpers.RISK, BL);
              no FU is needed, so the plaque-free group is every plaque-free participant with tracer files, not only
              the analysed cohort.
              Two definitions of the group with plaque, every comparison, report and figure made for each (KINDS;
              2026-12-05, user: "make all of plots where any plaque in the specific segments count"): obstructive,
              moderate or worse (baseline_plaque_geometry.md, figures without suffix), and any plaque, minimal or
              worse (baseline_plaque_geometry_any.md, figures with suffix _any). The plaque-free group is the same.
  features    helpers.participant, unchanged: the LM bifurcation angle, a = ln(D_LCx/D_LAD) and the average
              curvature T of the proximal and mid LAD. Rows already saved by cohort_tables (--ct-rows) are reused.
  part 1      one logistic regression per feature (4), on the groups of its comparison: obstructive (1) vs
              plaque-free (0) ~ feature + age, systolic
              BP, total and HDL cholesterol (each centred and divided by its SD) + male + current smoking. The angle and
              T centred and per SD; |a| divided by its SD, not centred (as the main bifurcation model). OR per SD with
              Wald 95% CI, two-sided LR test against the model without the feature (q = 1). Complete cases per
              model. p values unadjusted for the 4 tests. The curvature only in the pLAD and mLAD (user, 2026-12-05:
              the only segments with many participants with obstructive plaque).
  part 1b     (2026-12-05, user: "make another test that says angle times assymetry") angle x signed asymmetry, as
              the secondary analysis of the thesis (s06_association_prediction.bif_design 'signed'), on the groups of the
              angle: base = the six risk factors + angle (centred, per SD) + |a| / SD(|a|); extended adds
              a / SD(a) (signed, not centred) and angle x that term. Two-sided LR test, q = 2; ORs of the two added
              terms with Wald 95% CI. With signed a the angle's effect can change sign with which branch is wider,
              which a product with |a| cannot show (root CLAUDE.md).
  part 2      on the groups of each segment's comparison, the curvature profiles of all nine segments (FPCA_SEGS; pLAD and mLAD, then the dLAD, then all nine
              on 2026-12-05, user: "make the fpca on all the segments and inclue the first 5 components")
              (helpers.seg_grids: segment ends aligned, 50
              grid values in degrees/mm, no smoothing; a segment under 10 mm or with fewer than five profile points is
              left out, as Methods 05). Each grid value is regressed by least squares on the group and the six risk
              factors over both groups, and the risk-factor part is subtracted (the group difference stays). Then an
              FPCA in each group separately (helpers.fpca: each curve minus its own mean, K = FPCA_K = 1); the
              obstructive eigenfunctions are given the sign of the plaque-free ones (sign of their inner product).
              Similarity of component k: |cos| between the two groups' eigenfunctions; of the first FPCA_K together:
              the mean squared cosine of the principal angles between the two FPCA_K-dimensional spans (with one component: cos^2). Components with
              close eigenvalues can swap order, so the best-matching obstructive component of each plaque-free
              component is reported too. Test: --perm permutations of the group labels (sizes fixed), residualising
              and both FPCAs redone each time; p = (1 + shuffles with similarity <= observed) / (1 + perm), one per
              component (nine in all with K = 1) and one for the span (descriptive). Band: --boot bootstrap samples within each
              group, every component given the sign of the group's own fit, pointwise 2.5th-97.5th percentiles.

Caveats (also in the report): in the obstructive group the lumen is narrowed, which acts on the diameters of the
asymmetry (5-10 mm from O) directly and can act on the centerline skeletonised from the lumen mask, so a difference
can be the plaque's effect on the measurement rather than a difference in the underlying geometry. The groups are
compared after the disease is present, so nothing here says that geometry precedes plaque.

  part 3      (2026-12-05, user: the component shapes are much the same in both groups; "can we test something with
              the shapes and the association to either group?" then "yes add it") do the groups sit at different
              places along shared shapes? Per segment (all nine), on the groups of its comparison: one FPCA over
              both groups together (helpers.fpca; the group is not used), K = FPCA_K = 1 (user,
              2026-12-05; was 3, 2, 3, 5), scores divided by
              sqrt(lambda) and then by their SD. Logistic regression obstructive vs plaque-free: base = the six risk
              factors + the segment's average curvature (mean of its 50 grid values, centred, per SD); extended adds
              the FPCA_K scores. Two-sided LR test, q = FPCA_K (1); OR per SD of each score with Wald 95% CI. Each curve is
              centred before the FPCA, so the scores describe where the segment bends and the average curvature how
              much (as the curvature profile model, Methods 05). Per group the mean score with its t 95% CI.

  part 4      (2026-12-05, user: "make a test to see if the curvature association direction differ between the
              segments") one model over the comparisons of all segments: a row per participant and segment s where
              the participant is plaque-free (y = 0) or has plaque in s (y = 1), and a curvature T_s. Segments with
              fewer than MIN_CELL participants in either group are left out. Logistic regression on these rows:
              segment intercepts + the six risk factors + curvature (centred and per SD within segment), one slope
              per segment; standard errors clustered by participant (sandwich), since a plaque-free participant
              enters up to nine rows. No person random intercept: every participant's rows are all 0 or all 1, so a
              random intercept would absorb the outcome. Wald test that all segment slopes are equal, q = segments
              - 1: do the curvature ORs differ between the segments (in size or direction)? Per segment the OR per SD
              with 95% CI, and the common OR from the model with one slope (same clustered errors). Figure baseline_curvature_segments: the ORs per segment beside the
              common one.

Figures (PDF only in --rows, user 2026-12-05; aggregates only, no participant curve or dot), n of each group in every panel:
  baseline_fpca_shapes_<artery>  one per artery (LAD, LCx, RCA): rows its proximal, mid and distal segment, columns
                           the first FPCA_K components, the two groups' eigenfunctions overlaid with
                           their bands.
  baseline_fpca_scores_<artery>  one per artery, rows its three segments: the shared eigenfunctions (part 3), and each group's mean score per
                           component with its 95% CI, the OR per SD of each score and the LR p.
  baseline_feature_groups  one panel per feature of part 1: each group's unadjusted mean with its t 95% CI, the
                           adjusted OR per SD and LR p above the panel; a fifth panel for part 1b: the angle's OR
                           per SD at signed a = -1, 0 and +1 SD (wider LAD, equal branches, wider LCx), Wald 95% CI
                           from the coefficient covariance, with the interaction OR and the LR p (q = 2); a sixth
                           panel: the mean angle of each group within thirds of the signed a over the participants of
                           the comparison (negative a: wider LAD), unadjusted, with t 95% CI (user, 2026-12-05).

Feature rows and profiles (individual data) are saved in --rows (baseline_features.csv, profiles.csv,
boundaries.csv; stay on the server); --from-rows rebuilds the report and figure from them. Writes
baseline_plaque_geometry.md in results/: aggregates only, counts 1-4 shown as <5 (cgps_stats), a mean only from
MIN_CELL values. The FPCA is fitted whatever the number of obstructive curves (user, 2026-12-05), but needs MIN_CELL
curves in each group: fewer would let an eigenfunction show a single participant's curve (disclosure rule).
"""


CURV_SEGS = ("plad", "mlad")


COMPARE = {"angle": helpers.BIF_SEGS, "asym": helpers.BIF_SEGS, **{f"T_{s}": (s,) for s in CURV_SEGS}}


FEATURES = {"angle": "LM bifurcation angle (degrees)", "asym": r"LAD/LCx asymmetry \|a\|",
            **{f"T_{s}": f"curvature {helpers.SEG_SHORT[s]} (degrees/mm)" for s in CURV_SEGS}}


FPCA_SEGS = {s: (a, i) for a in helpers.ARTERIES for i, s in enumerate(helpers.NAMES[a])}


COMP_COLOURS = (*SERIES, PALETTE[2], PALETTE[4])


SCORES = "first score" if helpers.FPCA_K == 1 else f"first {helpers.FPCA_K} scores"


ANGLE_AT = (-1.0, 0.0, 1.0)


# ---------------------------------------------------------------- part 1: adjusted tests

def scaled(x, col):
    """The feature on the scale of the model: |a| / SD(|a|) (not centred), the others centred and per SD."""
    if col == "asym":
        return x.abs() / x.abs().std()
    return (x - x.mean()) / x.std()


def adjusted_test(D, col):
    """OR per SD of D[col] for obstructive plaque in the segments of COMPARE[col] against plaque-free, adjusted for
    the six risk factors, and the LR test (q = 1)."""
    d = D.assign(group=helpers.group_of(D, COMPARE[col])).dropna(subset=[col, "group"])
    y = d["group"].to_numpy(float)
    out = {"n": len(d), "k": int(y.sum()),
           "x": [d.loc[d["group"] == gv, col] for gv in (0, 1)]}
    if min(out["k"], out["n"] - out["k"]) < 2:
        return out
    X0 = np.column_stack([np.ones(len(d)), helpers.risk_matrix(d)])
    f0 = helpers.fit_glm(X0, y)
    f1 = helpers.fit_glm(np.column_stack([X0, scaled(d[col], col).to_numpy(float)]), y)
    out["b"], out["se"] = f1["beta"][-1], f1["se"][-1]
    out["lr"], out["p"] = helpers.lr_test(f0, f1, 1)
    return out


def interaction_test(D):
    """Angle x signed a for obstructive plaque in the pLAD or pLCx against plaque-free (part 1b): the six risk
    factors, angle and |a| in both models; the extended model adds signed a and angle x signed a. LR test q = 2."""
    d = D.assign(group=helpers.group_of(D, helpers.BIF_SEGS)).dropna(subset=["angle", "asym", "group"])
    y = d["group"].to_numpy(float)
    out = {"n": len(d), "k": int(y.sum())}
    # the angle of each group within thirds of the signed a over the participants of the comparison (figure)
    cuts = d["asym"].quantile([1 / 3, 2 / 3]).to_numpy()
    band = np.digitize(d["asym"], cuts)
    out["cuts"] = cuts
    out["bands"] = [[d.loc[(band == j) & (y == gv), "angle"] for gv in (0, 1)] for j in range(3)]
    if min(out["k"], out["n"] - out["k"]) < 2:
        return out
    angle = scaled(d["angle"], "angle").to_numpy(float)
    a = (d["asym"] / d["asym"].std()).to_numpy(float)
    X0 = np.column_stack([np.ones(len(d)), helpers.risk_matrix(d), angle, scaled(d["asym"], "asym").to_numpy(float)])
    f0 = helpers.fit_glm(X0, y)
    X1 = np.column_stack([X0, a, angle * a])
    f1 = helpers.fit_glm(X1, y)
    out["terms"] = {"signed a (per SD)": (f1["beta"][-2], f1["se"][-2]),
                    "angle x signed a": (f1["beta"][-1], f1["se"][-1])}
    out["lr"], out["p"] = helpers.lr_test(f0, f1, 2)
    # OR per SD of the angle at signed a = -1, 0, +1 SD (wider LAD, equal branches, wider LCx), Wald 95% CI
    pr = expit(X1 @ f1["beta"])
    cov = np.linalg.pinv(X1.T @ (X1 * (pr * (1 - pr))[:, None]))
    ia, ii = X0.shape[1] - 2, X1.shape[1] - 1
    out["angle_at"] = []
    for az in ANGLE_AT:
        est = f1["beta"][ia] + az * f1["beta"][ii]
        se = np.sqrt(cov[ia, ia] + az ** 2 * cov[ii, ii] + 2 * az * cov[ia, ii])
        out["angle_at"].append((az, np.exp(est), np.exp(est - 1.96 * se), np.exp(est + 1.96 * se)))
    return out


def segment_rows(D):
    """Long rows (id, seg, y, z, risk factors) of part 4, sorted by participant: per segment with MIN_CELL in each
    group, the plaque-free (0) and those with plaque in it (1) that have its curvature; z = T_s centred and per SD."""
    rows = []
    for s in helpers.SEGS:
        col = f"T_{s}"
        if col not in D:
            continue
        y = helpers.group_of(D, (s,))
        d = D[y.notna() & D[col].notna()].assign(y=y, seg=s)
        if min(int((d["y"] == 1).sum()), int((d["y"] == 0).sum())) < MIN_CELL:
            continue
        rows.append(d.assign(z=(d[col] - d[col].mean()) / d[col].std())[["seg", "y", "z", *helpers.RISK]])
    L = pd.concat(rows).rename_axis("id").reset_index()
    order = {s: i for i, s in enumerate(helpers.SEGS)}
    return L.assign(o=L["seg"].map(order)).sort_values(["id", "o"], kind="stable").drop(columns="o")


def clustered(X, y, ids):
    """Logistic regression by Newton steps with standard errors clustered by participant (sandwich):
    (beta, covariance)."""
    f = helpers.fit_glm(X, y)
    pr = expit(X @ f["beta"])
    bread = np.linalg.pinv(X.T @ (X * (pr * (1 - pr))[:, None]))
    U = pd.DataFrame(X * (y - pr)[:, None]).groupby(np.asarray(ids)).sum().to_numpy()
    return f["beta"], bread @ (U.T @ U) @ bread


def curvature_by_segment(D):
    """Part 4: one curvature slope per segment on the stacked rows, clustered errors; Wald test of equal slopes."""
    from scipy.stats import chi2
    L = segment_rows(D)
    segs = [s for s in helpers.SEGS if s in set(L["seg"])]
    out = {"segs": segs, "n": {s: (int(((L["seg"] == s) & (L["y"] == 0)).sum()),
                                   int(((L["seg"] == s) & (L["y"] == 1)).sum())) for s in segs}}
    if len(segs) < 2:
        return out
    k = len(segs)
    S = np.column_stack([(L["seg"] == s).to_numpy(float) for s in segs])
    base = np.column_stack([S, helpers.risk_matrix(L)])
    z, y, ids = L["z"].to_numpy(float), L["y"].to_numpy(float), L["id"].to_numpy()
    b0, V0 = clustered(np.column_stack([base, z]), y, ids)
    b1, V1 = clustered(np.column_stack([base, S * z[:, None]]), y, ids)
    b, V = b1[-k:], V1[-k:, -k:]
    C = np.column_stack([-np.ones(k - 1), np.eye(k - 1)])  # each slope minus the first
    d = C @ b
    out["wald"] = float(d @ np.linalg.solve(C @ V @ C.T, d))
    out["p"], out["q"] = float(chi2.sf(out["wald"], k - 1)), k - 1
    out["common"] = (b0[-1], float(np.sqrt(V0[-1, -1])))
    out["by_seg"] = {s: (b[i], float(np.sqrt(V[i, i]))) for i, s in enumerate(segs)}
    out["n_people"] = int(L["id"].nunique())
    return out


# ---------------------------------------------------------------- part 2: FPCA per group

def residualise(X, g, R):
    """Curves minus the risk-factor part of a least-squares fit of each grid value on (1, group, R)."""
    M = np.column_stack([np.ones(len(g)), g, R])
    coef = np.linalg.lstsq(M, X, rcond=None)[0]
    return X - R @ coef[2:]


def align(V, ref):
    """V with each row given the sign of its inner product with the same row of ref."""
    return V * np.where(np.sum(V * ref, axis=1) < 0, -1.0, 1.0)[:, None]


def similarity(V0, V1):
    """(|cos| of each component pair, best-matching row of V1 for each row of V0, mean squared principal cosine)."""
    C = np.abs(V0 @ V1.T)
    s = np.linalg.svd(V0 @ V1.T, compute_uv=False)
    return np.diag(C).copy(), C.argmax(axis=1), float(np.mean(s ** 2))


def group_fpca(X, g, R, k=helpers.FPCA_K):
    """Residualise, then an FPCA in each group; the obstructive components aligned to the plaque-free ones."""
    Xr = residualise(X, g, R)
    f = [helpers._fpca(Xr[g == gv], k) for gv in (0, 1)]
    V0, V1 = f[0][1], align(f[1][1], f[0][1])
    cos, best, span = similarity(V0, V1)
    return {"Xr": Xr, "V": (V0, V1), "lam": (f[0][2], f[1][2]), "fve": (f[0][3], f[1][3]),
            "mu": (f[0][0], f[1][0]), "cos": cos, "best": best, "span": span}


def perm_test(X, g, R, perm, seed=0, k=helpers.FPCA_K):
    """Permutation p of each component's |cos| and of the span similarity (small = less alike than by chance)."""
    obs = group_fpca(X, g, R, k)
    rng = np.random.default_rng(seed)
    cos = np.empty((perm, k))
    span = np.empty(perm)
    for b in range(perm):
        gb = rng.permutation(g)
        Xr = residualise(X, gb, R)
        V0, V1 = (helpers._fpca(Xr[gb == gv], k)[1] for gv in (0, 1))
        cos[b], _, span[b] = similarity(V0, V1)
    p = (1 + (cos <= obs["cos"][None]).sum(axis=0)) / (1 + perm)
    return obs | {"p": p, "p_span": (1 + int((span <= obs["span"]).sum())) / (1 + perm)}


def bands(Xr, V, boot, seed=0, k=helpers.FPCA_K):
    """Pointwise 2.5th and 97.5th percentiles of each component over bootstrap samples of the curves Xr, every
    sample's components given the sign of V (the group's own fit). Array (2, k, grid)."""
    rng = np.random.default_rng(seed)
    B = np.empty((boot, k, Xr.shape[1]))
    for b in range(boot):
        B[b] = align(helpers._fpca(Xr[rng.integers(0, len(Xr), len(Xr))], k)[1], V)
    return np.percentile(B, [2.5, 97.5], axis=0)


def seg_rows(D, grids, seg):
    """(curves, participant rows, group 0/1) of the comparison of segment seg: plaque-free vs obstructive in seg."""
    X, ids = grids[FPCA_SEGS[seg]]
    keep = np.isin(ids.astype(str), D.index.astype(str))
    X, ids = X[keep], ids[keep].astype(str)
    y = helpers.group_of(D.loc[ids], (seg,))
    m = y.notna().to_numpy()
    return X[m], D.loc[ids][m], y[m].to_numpy(float)


def fpca_part(D, grids, perm, boot):
    """{seg: result} of part 2 for each segment of FPCA_SEGS; grids = fpca_options.seg_grids(...)."""
    out = {}
    for seg in FPCA_SEGS:
        X, d, g = seg_rows(D, grids, seg)
        n = (int((g == 0).sum()), int((g == 1).sum()))
        out[seg] = {"n": n}
        if min(n) < helpers.FPCA_MIN:
            continue
        res = perm_test(X, g, helpers.risk_matrix(d), perm)
        res["bands"] = [bands(res["Xr"][g == gv], res["V"][gv], boot, seed=gv) for gv in (0, 1)]
        out[seg] |= res
    return out


def score_part(D, grids):
    """{seg: result} of part 3 for each segment of FPCA_SEGS."""
    out = {}
    for seg in FPCA_SEGS:
        X, d, g = seg_rows(D, grids, seg)
        n = (int((g == 0).sum()), int((g == 1).sum()))
        out[seg] = {"n": n} | (helpers.score_test(X, g, d) if min(n) >= helpers.FPCA_MIN else {})
    return out


def shown(col, x):
    """The feature in the units of the report and figure: curvature in degrees/mm, the asymmetry as |a|."""
    return np.degrees(x) if col.startswith("T_") else (x.abs() if col == "asym" else x)


def report_baseline(flow, D, part1, part2, part3, perm, boot):
    from helpers import count, count_of

    L = [f"# Baseline geometry: plaque-free vs {helpers.W['title']}\n",
         "Cross-sectional, BL only (baseline_plaque_geometry.py). Exploratory: p values are unadjusted for the number "
         f"of tests. In the {helpers.W['sick']} group the narrowed lumen acts on the asymmetry's diameters and can act on the "
         "centerline, so a difference may be the plaque's effect on the measurement. Nothing here says that geometry "
         "precedes plaque.\n", "## Flow\n"]
    L += helpers.md_table(["step", "n"], [(k, count(v)) for k, v in flow.items()])

    L += ["## 1. Each feature, adjusted for the six risk factors\n",
          f"Logistic regression {helpers.W['sick']} (in the segments of the comparison) vs plaque-free ~ feature + age, systolic BP, total and HDL cholesterol, "
          "male, current smoking. OR per SD of the feature (|a| per SD, not centred); two-sided LR test, q = 1.\n"]
    rows = []
    for col, name in FEATURES.items():
        r = part1[col]
        nd = 3 if col.startswith("T_") or col == "asym" else 1
        means = [helpers.mean_sd(shown(col, x), nd) for x in r["x"]]
        rows.append((name, " or ".join(helpers.SEG_SHORT[s] for s in COMPARE[col]), r["n"], helpers.n_pct(r["k"], r["n"]), *means,
                     helpers.or_ci(r["b"], r["se"]) if "b" in r else "", f"{r['lr']:.2f}" if "lr" in r else "",
                     helpers.fmt_p(r.get("p"))))
    L += helpers.md_table(["feature", f"{helpers.W['sick']} in", "n", f"{helpers.W['sick']}, n (%)", "plaque-free, mean (SD)", f"{helpers.W['sick']}, mean (SD)",
                      "adjusted OR per SD (95% CI)", "LR", "p"], rows)

    r = part1["angle x a"]
    L += ["## 1b. Angle x signed asymmetry\n",
          f"{helpers.W['Sick']} in the pLAD or pLCx vs plaque-free. Base: the six risk factors + angle (per SD) + |a| (per SD, "
          "not centred). Extended: + signed a = ln(D_LCx/D_LAD) (per SD, not centred) + angle x signed a. "
          f"Two-sided LR test, q = 2. A positive interaction: the angle goes with {helpers.W['plaque']} more when the "
          "LCx is the wider branch, less when the LAD is.\n"]
    if "lr" in r:
        L += helpers.md_table(["term", "OR (95% CI)"], [(t, helpers.or_ci(b, se)) for t, (b, se) in r["terms"].items()])
        L.append(f"n = {r['n']}, {helpers.W['sick']} {helpers.n_pct(r['k'], r['n'])}. LR = {r['lr']:.2f}, q = 2, "
                 f"p = {helpers.fmt_p(r['p'])}.\n")
    else:
        L.append("Not fitted: fewer than two participants in a group.\n")

    L += ["## 2. Curvature profile shapes, FPCA fitted in each group (all nine segments)\n",
          f"Plaque-free vs {helpers.W['sick']} in that segment. Curves residualised on the six risk factors (group kept), each minus its own mean; FPCA per group, K = {helpers.FPCA_K}. "
          f"|cos| 1 = same shape. Permutation p over {perm} shuffles of the group labels (small: the shapes differ "
          f"more than by chance). Bands in the figure: {boot} bootstrap samples within each group.\n"]
    for seg, r in part2.items():
        L.append(f"### {helpers.SEG_SHORT[seg]} (plaque-free n = {count_of(r['n'][0], sum(r['n']))}, {helpers.W['sick']} in the "
                 f"{helpers.SEG_SHORT[seg]} n = "
                 f"{count_of(r['n'][1], sum(r['n']))})\n")
        if "V" not in r:
            L.append(f"Not fitted: a group has fewer than {helpers.FPCA_MIN} curves (disclosure rule, and more curves than "
                     "components).\n")
            continue
        if min(r["n"]) < helpers.GRID_N:
            L.append(f"A group has fewer than {helpers.GRID_N} curves, the number of grid points: its eigenfunctions are "
                     "very noisy; read the bands.\n")
        L += helpers.md_table(["component", "FVE plaque-free, %", f"FVE {helpers.W['sick']}, %", r"\|cos\|", "permutation p",
                          rf"best-matching {helpers.W['sick']} component (\|cos\|)"],
                         [(k + 1, f"{100 * r['fve'][0][k]:.1f}", f"{100 * r['fve'][1][k]:.1f}", f"{r['cos'][k]:.2f}",
                           helpers.fmt_p(r["p"][k]),
                           f"{r['best'][k] + 1} ({abs(r['V'][0][k] @ r['V'][1][r['best'][k]]):.2f})")
                          for k in range(helpers.FPCA_K)])
        L.append(f"First {helpers.FPCA_K} components together: mean squared principal cosine {r['span']:.2f}, permutation p "
                 f"{helpers.fmt_p(r['p_span'])} (descriptive).\n")

    L += ["## 3. Shape scores on shared components, adjusted (all nine segments)\n",
          f"One FPCA over both groups (the group not used), K = {helpers.FPCA_K}. Logistic regression {helpers.W['sick']} in the "
          f"segment vs plaque-free ~ the six risk factors + the segment's average curvature (per SD) + the "
          f"{SCORES} (per SD). Two-sided LR test of the {SCORES}, q = {helpers.FPCA_K}. Mean score per group "
          "unadjusted, with t 95% CI.\n"]
    for seg, r in part3.items():
        L.append(f"### {helpers.SEG_SHORT[seg]} (plaque-free n = {count_of(r['n'][0], sum(r['n']))}, {helpers.W['sick']} in the "
                 f"{helpers.SEG_SHORT[seg]} n = {count_of(r['n'][1], sum(r['n']))})\n")
        if "lr" not in r:
            L.append(f"Not fitted: a group has fewer than {helpers.FPCA_MIN} curves (disclosure rule, and more curves than "
                     "components).\n")
            continue
        L += helpers.md_table(["component", "FVE, %", "plaque-free, mean score (95% CI)", f"{helpers.W['sick']}, mean score (95% CI)",
                          "adjusted OR per SD (95% CI)"],
                         [(j + 1, f"{100 * r['fve'][j]:.1f}",
                           *(f"{m:.2f} ({lo:.2f} to {hi:.2f})" for _, m, lo, hi in (r["means"][0][j], r["means"][1][j])),
                           helpers.or_ci(r["b"][j], r["se"][j])) for j in range(helpers.FPCA_K)])
        L.append(f"LR = {r['lr']:.2f}, q = {helpers.FPCA_K}, p = {helpers.fmt_p(r['p'])}.\n")

    r = part1["curv by segment"]
    L += ["## 4. Does the curvature association differ between the segments?\n",
          f"One logistic regression over the comparisons of the segments (a row per participant and segment: "
          f"plaque-free = 0, {helpers.W['sick']} in that segment = 1), segment intercepts + the six risk factors + curvature "
          "per SD within segment, one slope per segment; standard errors clustered by participant. Wald test that "
          "all slopes are equal, q = segments - 1. Segments with fewer than MIN_CELL in either group are left out.\n"]
    if "wald" in r:
        L += helpers.md_table(["segment", "plaque-free", helpers.W["sick"], "OR per SD (95% CI)"],
                         [(helpers.SEG_SHORT[s], count(r["n"][s][0]), count(r["n"][s][1]), helpers.or_ci(*r["by_seg"][s]))
                          for s in r["segs"]])
        L.append(f"Common OR per SD: {helpers.or_ci(*r['common'])}. Equal slopes: Wald = {r['wald']:.2f}, q = {r['q']}, "
                 f"p = {helpers.fmt_p(r['p'])}. {r['n_people']} participants.\n")
    else:
        L.append("Not fitted: fewer than two segments with enough participants.\n")
    return "\n".join(L)


# ---------------------------------------------------------------- figure

def save_pdf(fig, folder, name):
    """The figure as PDF only (user, 2026-12-05: "dont save both pdf and png")."""
    out = Path(folder) / f"{name}.pdf"
    fig.savefig(out)
    return [out]


PLOT_NAMES = {"angle": "LM bifurcation angle", "asym": "LAD/LCx asymmetry $|a|$",
              **{f"T_{s}": f"curvature, {helpers.SEG_SHORT[s]}" for s in CURV_SEGS}}


PLOT_UNITS = {"angle": "degrees", "asym": "$|a|$", **{f"T_{s}": "degrees/mm" for s in CURV_SEGS}}


def plot_segments(part1, folder):
    """Part 4: the curvature OR per SD of each segment with its 95% CI, the common OR and the LR p."""
    import matplotlib.pyplot as plt
    from helpers import count
    helpers.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    r = part1["curv by segment"]
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    helpers.style(ax)
    ax.axvline(1, color=INK2, lw=0.5, ls=":")
    if "wald" in r:
        segs = r["segs"]
        y = np.arange(len(segs))[::-1]
        b0, s0 = r["common"]
        ax.axvspan(np.exp(b0 - 1.96 * s0), np.exp(b0 + 1.96 * s0), color=INK2, alpha=0.08, lw=0)
        ax.axvline(np.exp(b0), color=INK2, lw=0.8, ls="--")
        for yi, sg in zip(y, segs):
            b, se = r["by_seg"][sg]
            c = helpers.group_colours(2)[1]
            ax.errorbar([np.exp(b)], [yi], xerr=[[np.exp(b) - np.exp(b - 1.96 * se)], [np.exp(b + 1.96 * se) - np.exp(b)]],
                        fmt="o", ms=4, color=c, ecolor=c, elinewidth=1.2, capsize=0)
        ax.set_yticks(y, [f"{helpers.SEG_SHORT[sg]}  ($n$ = {count(r['n'][sg][0])} / {count(r['n'][sg][1])})" for sg in segs],
                      fontsize=7)
        ax.set_xscale("log")
        lo, hi = ax.get_xlim()
        ax.set_xticks([v for v in (0.25, 0.5, 0.7, 0.85, 1, 1.2, 1.5, 2, 3, 4) if lo <= v <= hi])
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        stat = f"common OR {np.exp(b0):.2f} (dashed, band 95% CI)\nsame OR in every segment: Wald test $p$ {helpers.fmt_p_tex(r['p'])} " \
               f"($q$ = {r['q']})"
    else:
        stat = "not fitted"
    ax.set_xlabel("OR per SD of curvature (log scale)", fontsize=8, color=INK2)
    ax.set_title(f"Curvature and {helpers.W['plaque']} by segment", fontsize=8.5, color=INK, loc="left", pad=24)
    ax.text(0, 1.02, stat, transform=ax.transAxes, fontsize=6.5, color=INK2, ha="left", va="bottom")
    fig.tight_layout()
    files = save_pdf(fig, folder, "baseline_curvature_segments" + helpers.W["suffix"])
    plt.close(fig)
    return files


def plot_features(part1, folder):
    """One panel per feature of part 1: the mean of each group with its t 95% CI (unadjusted; only for a group of
    MIN_CELL values), n under each group, and the adjusted OR per SD and LR p above the panel."""
    import matplotlib.pyplot as plt
    from helpers import count
    helpers.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    cols = helpers.group_colours(2)
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 6.8))
    place = {"angle": axes[0, 0], "asym": axes[0, 1], "T_plad": axes[1, 0], "T_mlad": axes[1, 1]}
    for col, ax in place.items():
        r = part1[col]
        helpers.style(ax)
        segs = " or ".join(helpers.SEG_SHORT[s] for s in COMPARE[col])
        for gv, x in enumerate(r["x"]):
            n, m, lo, hi = helpers.mean_ci(shown(col, x))
            if n >= MIN_CELL:
                ax.errorbar([gv], [m], yerr=[[m - lo], [hi - m]], fmt="o", ms=4, color=cols[gv], ecolor=cols[gv],
                            elinewidth=1.2, capsize=0)
        ax.set_xticks([0, 1], [f"plaque-free\n$n$ = {count(len(r['x'][0]))}",
                               f"{helpers.W['sick']}\n$n$ = {count(len(r['x'][1]))}"], fontsize=6.5)
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylabel(PLOT_UNITS[col], fontsize=7.5, color=INK2)
        ax.set_title(PLOT_NAMES[col], fontsize=8.5, color=INK, loc="left", pad=27)
        stat = f"{helpers.W['sick']} in {segs}\nOR {np.exp(r['b']):.2f} ({np.exp(r['b'] - 1.96 * r['se']):.2f}-" \
               f"{np.exp(r['b'] + 1.96 * r['se']):.2f})\n$p$ {helpers.fmt_p_tex(r['p'])}" if "b" in r else \
               f"{helpers.W['sick']} in {segs}\nnot fitted"
        ax.text(0, 1.02, stat, transform=ax.transAxes, fontsize=6.5, color=INK2, ha="left", va="bottom")
    ax, r = axes[0, 2], part1["angle x a"]
    helpers.style(ax)
    ax.set_title("angle x asymmetry", fontsize=8.5, color=INK, loc="left", pad=27)
    ax.axhline(1, color=INK2, lw=0.4, ls=":")
    if "angle_at" in r:
        x = np.arange(len(ANGLE_AT))
        est = np.array([e for _, e, _, _ in r["angle_at"]])
        lo = np.array([v for _, _, v, _ in r["angle_at"]])
        hi = np.array([v for _, _, _, v in r["angle_at"]])
        ax.errorbar(x, est, yerr=[est - lo, hi - est], fmt="o", ms=4, color=cols[1], ecolor=cols[1], elinewidth=1.2,
                    capsize=0)
        b, se = r["terms"]["angle x signed a"]
        stat = f"$n$ = {count(r['n'] - r['k'])} / {count(r['k'])}\ninteraction OR {np.exp(b):.2f}\n" \
               f"$p$ {helpers.fmt_p_tex(r['p'])} ($q$ = 2)"
    else:
        stat = "not fitted"
    ax.text(0, 1.02, stat, transform=ax.transAxes, fontsize=6.5, color=INK2, ha="left", va="bottom")
    ax.set_xticks(range(len(ANGLE_AT)), ["wider\nLAD", "equal", "wider\nLCx"], fontsize=6.5)
    ax.set_xlim(-0.5, len(ANGLE_AT) - 0.5)
    ax.set_ylabel("OR per SD of the angle", fontsize=7.5, color=INK2)
    ax = axes[1, 2]
    helpers.style(ax)
    ax.set_title("angle by asymmetry band", fontsize=8.5, color=INK, loc="left", pad=40)
    ax.text(0, 1.02, f"{helpers.W['sick']} in pLAD or pLCx\nthirds of signed $a = \\ln(D_{{LCx}}/D_{{LAD}})$\nunadjusted",
            transform=ax.transAxes, fontsize=6.5, color=INK2, ha="left", va="bottom")
    if "bands" in r:
        c1, c2 = r["cuts"]
        names = [f"$a<${c1:.2f}", f"{c1:.2f} to {c2:.2f}", f"$a>${c2:.2f}"]
        for j, cells in enumerate(r["bands"]):
            for gv, off in ((0, -0.12), (1, 0.12)):
                n, m, lo, hi = helpers.mean_ci(cells[gv])
                if n >= MIN_CELL:
                    ax.errorbar([j + off], [m], yerr=[[m - lo], [hi - m]], fmt="o", ms=4, color=cols[gv],
                                ecolor=cols[gv], elinewidth=1.2, capsize=0,
                                label=("plaque-free", helpers.W["sick"])[gv] if j == 0 else None)
        ax.set_xticks(range(3), [f"{nm}\n$n$ = {count(len(c[0]))} / {count(len(c[1]))}"
                                 for nm, c in zip(names, r["bands"])], fontsize=6)
        ax.legend(fontsize=6.5, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.17), ncol=2,
                  handletextpad=0.2, columnspacing=0.8, borderaxespad=0)
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylabel("degrees", fontsize=7.5, color=INK2)
    fig.text(0.5, 0.005, "Group panels: mean with 95% CI, unadjusted; n plaque-free / with plaque. OR per SD adjusted "
             "for the six risk factors, p from the LR test.\nangle x asymmetry: the angle's OR at signed a = -1, 0, +1 SD "
             "(wider LAD, equal, wider LCx); p of signed a and angle x signed a (q = 2).", fontsize=6, color=INK2,
             ha="center", va="bottom")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    files = save_pdf(fig, folder, "baseline_feature_groups" + helpers.W["suffix"])
    plt.close(fig)
    return files


def plot_scores(part3, folder):
    """One figure per artery; per segment the shared eigenfunctions, and each group's mean score per component."""
    return [f for a in helpers.ARTERIES for f in plot_scores_artery({s: part3[s] for s in helpers.NAMES[a] if s in part3},
                                                               folder, helpers.ARTERY_LABEL[a])]


def plot_scores_artery(part3, folder, artery):
    import matplotlib.pyplot as plt
    from helpers import count
    helpers.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    cols = helpers.group_colours(2)
    fig, axes = plt.subplots(len(part3), 2, figsize=(7.2, 2.7 * len(part3)), squeeze=False,
                             gridspec_kw={"width_ratios": (1.2, 1)})
    t = np.linspace(0, 1, helpers.GRID_N)
    for i, (seg, r) in enumerate(part3.items()):
        a, b = axes[i]
        for ax in (a, b):
            helpers.style(ax)
        a.set_title(f"{helpers.SEG_SHORT[seg]}, shared components", fontsize=8.5, color=INK, loc="left", pad=20)
        b.set_title(f"{helpers.SEG_SHORT[seg]}, mean score", fontsize=8.5, color=INK, loc="left", pad=20)
        if "lr" not in r:
            continue
        a.axhline(0, color=INK2, lw=0.4, ls=":")
        for j in range(helpers.FPCA_K):
            a.plot(t, r["V"][j], color=COMP_COLOURS[j], lw=1.4, label=f"component {j + 1} ({100 * r['fve'][j]:.0f}%)")
        a.legend(fontsize=6, frameon=False, loc="best", ncol=2, handlelength=1.2, columnspacing=0.8)
        a.set_ylabel("eigenfunction", fontsize=8, color=INK2)
        a.text(0, 1.02, f"$n$ = {count(r['n'][0])} plaque-free / {count(r['n'][1])} {helpers.W['sick']}\n"
               f"LR test of the {SCORES}: $p$ {helpers.fmt_p_tex(r['p'])}", transform=a.transAxes, fontsize=6.5,
               color=INK2, ha="left", va="bottom")
        b.axhline(0, color=INK2, lw=0.4, ls=":")
        for gv, off in ((0, -0.12), (1, 0.12)):
            for j, (n_, m, lo, hi) in enumerate(r["means"][gv]):
                if n_ >= MIN_CELL:
                    c = COMP_COLOURS[j] if gv == 0 else helpers.darken(COMP_COLOURS[j], 0.45)  # the component's colour; darker: plaque
                    b.errorbar([j + off], [m], yerr=[[m - lo], [hi - m]], fmt="o", ms=4, color=c, ecolor=c,
                               elinewidth=1.2, capsize=0)
        b.set_xticks(range(helpers.FPCA_K), [f"{j + 1}\nOR {np.exp(r['b'][j]):.2f}" for j in range(helpers.FPCA_K)],
                     fontsize=6.5)
        b.set_xlim(-0.5, helpers.FPCA_K - 0.5)
        b.set_ylabel("score (SD units)", fontsize=8, color=INK2)
        b.text(0, 1.02, f"left: plaque-free, right (darker): {helpers.W['group']}", transform=b.transAxes, fontsize=6.5,
               color=INK2, ha="left", va="bottom")
        if i == len(part3) - 1:
            a.set_xlabel("position along the segment, $t$", fontsize=8.5, color=INK2)
            b.set_xlabel("component", fontsize=8.5, color=INK2)
    fig.text(0.5, 0.01, "Mean score in the colour of its component: plaque-free in that colour, with plaque in a darker "
             "shade.\nOR per SD of each score, adjusted for the six risk factors and the average curvature.",
             fontsize=7, color=INK2, ha="center", va="bottom")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    files = save_pdf(fig, folder, f"baseline_fpca_scores_{artery}" + helpers.W["suffix"])
    plt.close(fig)
    return files


def plot_baseline(part2, folder):
    """One figure per artery: rows its three segments, columns the components, both groups' eigenfunctions."""
    return [f for a in helpers.ARTERIES for f in plot_artery({s: part2[s] for s in helpers.NAMES[a] if s in part2},
                                                        folder, helpers.ARTERY_LABEL[a])]


def plot_artery(part2, folder, artery):
    import matplotlib.pyplot as plt
    from helpers import count
    helpers.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    cols = helpers.group_colours(2)
    fig, axes = plt.subplots(len(part2), helpers.FPCA_K, figsize=(min(7.2, 1.8 + 1.8 * helpers.FPCA_K), 2.3 * len(part2)),
                             sharex=True, squeeze=False)
    t = np.linspace(0, 1, helpers.GRID_N)
    for i, (seg, r) in enumerate(part2.items()):
        for k in range(helpers.FPCA_K):
            ax = axes[i, k]
            helpers.style(ax)
            ax.axhline(0, color=INK2, lw=0.4, ls=":")
            ax.set_title(f"{helpers.SEG_SHORT[seg]}, comp. {k + 1}", fontsize=8, color=INK, loc="left", pad=27)
            if "V" not in r:
                continue
            for gv in (0, 1):
                lo, hi = r["bands"][gv][0][k], r["bands"][gv][1][k]
                ax.fill_between(t, lo, hi, color=cols[gv], alpha=0.25, lw=0)
                ax.plot(t, r["V"][gv][k], color=cols[gv], lw=1.4, label=("plaque-free", helpers.W["group"])[gv])
            ax.text(0, 1.02, f"$n$ = {count(r['n'][0])} / {count(r['n'][1])}\n"
                    f"FVE {100 * r['fve'][0][k]:.0f}% / {100 * r['fve'][1][k]:.0f}%\n"
                    f"$|\\cos|$ = {r['cos'][k]:.2f}, $p$ {helpers.fmt_p_tex(r['p'][k])}", transform=ax.transAxes,
                    fontsize=5.5, color=INK2, ha="left", va="bottom")
            ax.tick_params(labelsize=6.5)
            if i == len(part2) - 1:
                ax.set_xlabel("$t$", fontsize=8, color=INK2)
            if k == 0:
                ax.set_ylabel("eigenfunction", fontsize=8, color=INK2)
    handles, labels = next((ax.get_legend_handles_labels() for ax in axes.flat if ax.lines[1:]), ([], []))
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    files = save_pdf(fig, folder, f"baseline_fpca_shapes_{artery}" + helpers.W["suffix"])
    plt.close(fig)
    return files


# ---------------------------------------------------------------- run

def analyse(D, grids, perm, boot):
    part1 = {col: adjusted_test(D, col) for col in FEATURES} | {"angle x a": interaction_test(D),
                                                                 "curv by segment": curvature_by_segment(D)}
    return part1, fpca_part(D, grids, perm, boot), score_part(D, grids)


def feature_rows(D, ct_rows, workers, limit):
    """Feature rows of the ids of D: saved cohort_tables rows where they exist, the rest computed."""
    ids = sorted(D.index, key=int)[:limit]
    F = pd.DataFrame({"id": []})
    f = Path(ct_rows) / "cohort_features.csv"
    if f.exists():
        F = pd.read_csv(f, dtype={"id": str})
        F = F[F["id"].isin(ids)]
    todo = [i for i in ids if i not in set(F["id"])]
    if todo:
        F = pd.concat([F, helpers.features(todo, workers)], ignore_index=True)
    return F


def merged(D, F):
    F = F.assign(id=F["id"].astype(str)).drop_duplicates("id").set_index("id")
    cols = [c for c in [*FEATURES, *(f"T_{s}" for s in helpers.SEGS)] if c in F]
    cols = list(dict.fromkeys(cols))
    return D.join(F[cols], how="inner")


def synthetic_baseline(seed=0, n=800, shape_shift=False, score_shift=0.0):
    """(D, grids) with a planted angle effect and either shared or different curvature components per group."""
    rng = np.random.default_rng(seed)
    D = pd.DataFrame({"age": rng.normal(57, 9, n), "sbp": rng.normal(135, 18, n), "tc": rng.normal(5.6, 1, n),
                      "hdl": rng.normal(1.6, 0.4, n), "male": rng.integers(0, 2, n).astype(float),
                      "smoking": (rng.random(n) < 0.15).astype(float)}, index=[str(i) for i in range(n)])
    D["angle"] = rng.normal(80, 20, n)
    D["asym"] = rng.normal(0, 0.2, n)
    for s in helpers.SEGS:
        D[f"T_{s}"] = np.abs(rng.normal(0.004, 0.001, n))
    eta = -1.5 + 0.08 * (D["age"] - 57) + 0.5 * D["male"] + np.log(2.0) * (D["angle"] - 80) / 20
    D["group"] = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
    D["clean"] = 1 - D["group"]
    for s in helpers.SEGS:
        D[f"obs_{s}"] = D["group"]
    t = np.linspace(0, 1, helpers.GRID_N)
    basis = np.array([np.sin(np.pi * t), np.cos(np.pi * t), np.sin(2 * np.pi * t), np.cos(3 * np.pi * t)])
    basis = basis - basis.mean(axis=1, keepdims=True)
    basis /= np.linalg.norm(basis, axis=1, keepdims=True)
    grids = {}
    for key in FPCA_SEGS.values():
        sc = rng.normal(size=(n, 3)) * np.array([3.0, 1.5, 0.8])
        sc[:, 1] += score_shift * 1.5 * D["group"].to_numpy()  # obstructive group further along component 2
        V = np.repeat(basis[None, :3], n, axis=0)
        if shape_shift:  # obstructive group: component 1 is another shape
            V[D["group"].to_numpy() == 1, 0] = basis[3]
        X = 0.25 + np.einsum("nk,nkg->ng", sc, V) * 0.01 + 0.002 * (D["age"].to_numpy() - 57)[:, None] * t[None]
        X += rng.normal(0, 0.002, X.shape)
        grids[key] = (X, D.index.to_numpy(dtype=object))
    return D, grids


def check_baseline():
    from scipy.stats import kstest

    # groups: plaque-free, obstructive per segment, left out; tracer and risk-factor rules
    from helpers import SEGMENTS
    bl = pd.DataFrame({"ct_cag_sis": [0, 2, 1, 0, 3, 1, 1], "ct_cag_sss": [0, 4, 1, 0, 6, 3, 3],
                       **{f"ct_cag_{s}_stenosis": "none" for s in SEGMENTS},
                       "scan_age": [50, 60, 55, 52, np.nan, 58, 61], "male": [1, 0, 1, 0, 1, 1, 0],
                       "hist_smoking_current": [0, 1, 0, 0, 1, 0, 0],
                       "clin_bp_sys_mean": [120, 140, 130, 125, 150, 135, 128],
                       "tot_cholesterol": [5, 6, 5.5, 5.2, 6, 5.8, 5.1], "hdl": [1.5, 1.2, 1.4, 1.6, 1.1, 1.3, 1.4]},
                      index=[str(i) for i in range(1, 8)])
    bl.loc["2", "ct_cag_plad_stenosis"] = "moderate"
    bl.loc["3", "ct_cag_mcx_stenosis"] = "mild"
    bl.loc["5", "ct_cag_prca_stenosis"] = "severe"
    bl.loc["6", "ct_cag_d1_stenosis"] = "moderate"  # obstructive outside the nine segments
    bl.loc["7", "ct_cag_mlad_stenosis"] = "severe"
    flow, D = helpers.groups(bl, {"1", "2", "3", "5", "6", "7"})
    assert list(D.index) == ["1", "2", "7"], D
    assert helpers.group_of(D, helpers.BIF_SEGS).tolist()[:2] == [0.0, 1.0] and np.isnan(helpers.group_of(D, helpers.BIF_SEGS)["7"])
    assert helpers.group_of(D, ("mlad",))["7"] == 1.0 and np.isnan(helpers.group_of(D, ("mlad",))["2"])
    assert flow["plaque, none moderate or worse in the nine segments (in no comparison)"] == 2
    assert flow["plaque-free: no tracer files"] == 1 and flow["obstructive in any of the nine: missing risk factor"] == 1
    flow_any, D_any = helpers.groups(bl, {"1", "2", "3", "5", "6", "7"}, 1, "plaque")
    assert list(D_any.index) == ["1", "2", "3", "7"] and helpers.group_of(D_any, ("mcx",))["3"] == 1.0, D_any
    assert flow_any["plaque, none minimal or worse in the nine segments (in no comparison)"] == 1

    # part 1: planted OR 2 per SD of the angle recovered; null p values uniform
    D, grids = synthetic_baseline()
    r = adjusted_test(D, "angle")
    lo, hi = np.exp(r["b"] - 1.96 * r["se"]), np.exp(r["b"] + 1.96 * r["se"])
    assert lo < 2.0 < hi and r["p"] < 0.001, (lo, hi, r["p"])
    ps = []
    for s in range(200):
        Dn = synthetic_baseline(seed=100 + s, n=300)[0]
        ps.append(adjusted_test(Dn, "T_plad")["p"])
    assert kstest(ps, "uniform").pvalue > 0.01, np.mean(np.array(ps) < 0.05)

    # angle x signed a: a planted interaction is recovered; none planted in synthetic(): p not small
    rng = np.random.default_rng(7)
    Di = synthetic_baseline(seed=7, n=3000)[0]
    z, az = (Di["angle"] - 80) / 20, Di["asym"] / 0.2
    eta = -1.0 + 0.08 * (Di["age"] - 57) + np.log(1.8) * z * az
    Di["group"] = (rng.random(len(Di)) < 1 / (1 + np.exp(-eta))).astype(float)
    Di["clean"] = 1 - Di["group"]
    for s in helpers.SEGS:
        Di[f"obs_{s}"] = Di["group"]
    ri = interaction_test(Di)
    b, se = ri["terms"]["angle x signed a"]
    assert np.exp(b - 1.96 * se) < 1.8 < np.exp(b + 1.96 * se) and ri["p"] < 0.001, (np.exp(b), ri["p"])
    assert interaction_test(synthetic_baseline(seed=8)[0])["p"] > 0.01
    ors = [e for _, e, _, _ in ri["angle_at"]]
    assert ors[0] < ors[1] < ors[2] and abs(ors[2] / ors[1] - np.exp(b)) < 1e-9, ors

    # part 3: a planted shift along component 2 is found; none planted: p not small
    Dp, gp = synthetic_baseline(seed=3, score_shift=0.6)
    Xp, dp, g_p = seg_rows(Dp, gp, "plad")
    sp = helpers.score_test(Xp, g_p, dp)
    assert sp["p"] < 0.001, sp["p"]  # which component carries it depends on the order the FPCA gives
    Xn, dn, g_n = seg_rows(*synthetic_baseline(seed=4), "plad")
    assert helpers.score_test(Xn, g_n, dn)["p"] > 0.01

    # part 4: opposite curvature slopes in the LAD and RCA are found; one common slope is not rejected
    def seg_sim(slopes, seed, n=1500):
        rng = np.random.default_rng(seed)
        Dh = synthetic_baseline(seed=seed, n=n)[0]
        b = rng.normal(0, 0.8, n)  # person effect
        for s in helpers.SEGS:
            zt = (Dh[f"T_{s}"] - Dh[f"T_{s}"].mean()) / Dh[f"T_{s}"].std()
            Dh[f"obs_{s}"] = (rng.random(n) < expit(-2.5 + b + slopes[s] * zt)).astype(float)
        Dh["clean"] = (Dh[[f"obs_{s}" for s in helpers.SEGS]].sum(axis=1) == 0).astype(float)
        return Dh
    het = curvature_by_segment(seg_sim({s: (0.7 if s in helpers.NAMES["LAD"] else -0.7 if s in helpers.NAMES["RCA"] else 0.0)
                                         for s in helpers.SEGS}, 21))
    assert het["p"] < 0.001 and np.exp(het["by_seg"]["plad"][0]) > 1 > np.exp(het["by_seg"]["prca"][0]), het["p"]
    hom = curvature_by_segment(seg_sim({s: 0.5 for s in helpers.SEGS}, 22))
    assert hom["p"] > 0.01 and np.exp(hom["common"][0]) > 1.3, (hom["p"], np.exp(hom["common"][0]))

    # residualising removes a planted risk-factor effect on the curves, keeps the group effect
    X, ids = grids[("LAD", 0)]
    g = D["group"].to_numpy(float)
    R = helpers.risk_matrix(D)
    Xg = X + 0.05 * g[:, None]
    Xr = residualise(Xg, g, R)
    coef = np.linalg.lstsq(np.column_stack([np.ones(len(g)), g, R]), Xr, rcond=None)[0]
    assert np.abs(coef[2:]).max() < 1e-10 and np.allclose(coef[1], 0.05, atol=0.01)

    # sign alignment
    V = np.eye(3, helpers.GRID_N)
    assert np.allclose(align(-V, V), V)

    # shared shapes: |cos| near 1, p not small; component 1 replaced in the obstructive group: |cos| low, p small
    same = perm_test(X, g, R, 199)
    assert same["cos"][0] > 0.9 and same["p"][0] > 0.01, (same["cos"], same["p"])
    Ds, gs = synthetic_baseline(shape_shift=True)
    Xs = gs[("LAD", 0)][0]
    diff = perm_test(Xs, Ds["group"].to_numpy(float), helpers.risk_matrix(Ds), 199)
    assert diff["cos"][0] < 0.5 and diff["p"][0] < 0.05, (diff["cos"], diff["p"])

    # end to end on the synthetic rows for both definitions, figures in a temporary folder
    flow = Counter({"BL participants": len(Ds)})
    part1, part2, part3 = analyse(Ds, gs, 99, 50)
    with tempfile.TemporaryDirectory() as tmp:
        for kind in helpers.KINDS:
            helpers.use(kind)
            text = report_baseline(flow, Ds, part1, part2, part3, 99, 50)
            files = plot_baseline(part2, tmp) + plot_features(part1, tmp) + plot_scores(part3, tmp) + plot_segments(part1, tmp)
            assert all(f.exists() for f in files) and all(f.stem.endswith(helpers.W["suffix"]) for f in files)
        assert len(list(Path(tmp).glob("*.pdf"))) == 2 * (2 + 2 * len(helpers.ARTERIES))
        helpers.use("obstructive")
    print(text)
    print("\nall checks passed")


def main_baseline():
    ap = argparse.ArgumentParser(description=DOC_BASELINE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--perm", type=int, default=2000, help="permutations of the group labels")
    ap.add_argument("--boot", type=int, default=500, help="bootstrap samples for the bands")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "baseline_plaque_geometry.md"))
    ap.add_argument("--rows", default=None, help="folder for the feature rows, profiles and figure")
    ap.add_argument("--ct-rows", default=None, help="folder of the saved cohort_tables feature rows")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants (1: no pool)")
    ap.add_argument("--from-rows", action="store_true", help="reuse the feature rows and profiles of an earlier run")
    args = ap.parse_args()
    if args.check:
        check_baseline()
        return
    from helpers import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "baseline_plaque_geometry")
    bl, _ = helpers.cohort_sheets()
    have = helpers.tracer_ids()
    runs = {kind: helpers.groups(bl, have, k["min_rank"], k["sick"]) for kind, k in helpers.KINDS.items()}
    D = pd.concat([d for _, d in runs.values()])
    D = D[~D.index.duplicated()]  # everyone in either run; their features are computed once
    if args.from_rows:
        F = pd.read_csv(rows / "baseline_features.csv", dtype={"id": str})
        prof = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
        meta = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    else:
        F = feature_rows(D, args.ct_rows or Path(OUT_DIR) / "cohort_tables", args.workers, args.limit)
        prof, meta = helpers.collect(sorted(F["id"].astype(str), key=int), args.workers)
        rows.mkdir(parents=True, exist_ok=True)
        F.to_csv(rows / "baseline_features.csv", index=False)
        prof.to_csv(rows / "profiles.csv", index=False)
        meta.to_csv(rows / "boundaries.csv", index=False)
    grids = helpers.seg_grids(helpers.by_artery(prof, meta), 0.0)
    for kind, (flow, Dk) in runs.items():
        helpers.use(kind)
        Dk = merged(Dk, F)
        part1, part2, part3 = analyse(Dk, grids, args.perm, args.boot)
        text = report_baseline(flow, Dk, part1, part2, part3, args.perm, args.boot)
        out = Path(args.out)
        out = out.with_name(out.stem + helpers.W["suffix"] + out.suffix)
        out.write_text(text, encoding="utf-8")
        files = plot_baseline(part2, rows) + plot_features(part1, rows) + plot_scores(part3, rows) + plot_segments(part1, rows)
        print(text)
        print(f"written to {out}; rows and figures in {rows} ({', '.join(f.name for f in files)})")


# ====================================================================================================
# interval: was CGPS_data/thesis_final/baseline_interval_scan.py
# ====================================================================================================

DOC_INTERVAL = """Where along each segment does the first FPCA component differ between plaque-free participants and those with plaque
at baseline? A scan over sub-intervals of every segment.

    python CGPS_data/thesis_final/s07_secondary_plaque.py interval [--rows DIR] [--min-length 10] [--out MD]
    python CGPS_data/thesis_final/s07_secondary_plaque.py interval --check   # synthetic profiles, needs no data

Written 2026-12-05 (user: "make code that finds association, don't care about cherry picking, it will be used to look
at a difference in this specific area in the 10 year ahead. try different interval ... in each segment return all
where the first component in these segment vary significantly between obstructive and plaque free"). Plan
hashed-toasting-wren.

A deliberate search, cherry picking accepted: it picks a region for a later look, it does not test one. BL data only:
the BL plaque groups and the BL geometry; no FU scan and no plaque outcome are read. The plaque-free group is the same
cohort as the prospective analysis, so a region chosen here must be written down (root CLAUDE.md, dated) before the
FU outcome is linked for it, and its follow-up test is an added test, not one of the prespecified ones.

Design:
  rows        the profiles and boundaries that s07_secondary_plaque.py (baseline) saved (--rows, default
              <OUT_DIR>/baseline_plaque_geometry; profiles.csv, boundaries.csv).
  groups      per segment s, as baseline_plaque_geometry part 3: plaque-free (BL ct_cag_sis == 0 and ct_cag_sss == 0)
              against plaque in s, for both definitions of KINDS (obstructive: moderate or worse; any: minimal or
              worse), with BL tracer files and the six risk factors (helpers.groups, group_of).
  intervals   INTERVALS, fractions of the segment's arc length: the whole segment, halves, thirds, quarters and the
              middle half (11). The segment's profile points inside the interval are put on the 50-point grid
              (helpers.segment_grids, the gridding of Methods 05) and each curve minus its own mean. A cut
              curve shorter than --min-length mm (default 10, the rule of Methods 05) or with fewer than five points
              is left out, so short intervals keep fewer participants; n is reported per cell.
  test        helpers.score_test with k = 1: one FPCA over both groups (component 1, sign positive
              at the interval's start), logistic regression plaque ~ the six risk factors + the interval's average
              curvature (+ the first score); LR test q = 1, OR per SD of the score, each group's mean score. A cell
              with fewer than helpers.FPCA_MIN curves in a group is not tested.
  report      every cell sorted by p, then the hits (p < 0.05). For information only, not used to filter: the
              Benjamini-Hochberg q over the tested cells of the definition and whether p passes Bonferroni over them.
              An OR above 1 means a higher score goes with plaque: more bending at the interval's start and less where
              the component is negative (read the shape with figures_exploratory.py (extremes) --quantiles).

Junctions (2026-12-05, user: "yes add the junction interval test", after the pRCA and mRCA first scores pointed in
opposite directions, both towards their shared boundary): for each artery and each of its two segment boundaries
(proximal/mid, mid/distal), an interval across the boundary, the last fraction f of the upper segment and the first f
of the lower one (f = 1/4, 1/3, 1/2, JUNCTION_FRACS), put on the grid with the boundary at t = 0.5 (piecewise linear
in arc length) and each curve minus its own mean. Groups: plaque-free against plaque in either adjoining segment. The
same first-score test. Boundary position: the boundary's arc length as a fraction of the artery's traced length (the
landmark the segments are cut at), per group mean (SD) and the adjusted OR per SD with LR p (logistic regression on
the six risk factors), since a boundary placed differently with plaque would shift bends between the segments by
itself.

Writes baseline_interval_scan.md and baseline_interval_scan_any.md in results/ (aggregates only, counts 1-4
as <5) and the heat maps baseline_interval_scan[_any].pdf in --rows: segments as rows, intervals as columns, colour
-log10 p signed by the direction of the OR, hits outlined.
"""


INTERVALS = (("whole", 0.0, 1.0), ("first half", 0.0, 0.5), ("last half", 0.5, 1.0),
             ("first third", 0.0, 1 / 3), ("middle third", 1 / 3, 2 / 3), ("last third", 2 / 3, 1.0),
             ("first quarter", 0.0, 0.25), ("second quarter", 0.25, 0.5), ("third quarter", 0.5, 0.75),
             ("last quarter", 0.75, 1.0), ("middle half", 0.25, 0.75))


ALPHA = 0.05


JUNCTION_FRACS = (("quarter", 0.25), ("third", 1 / 3), ("half", 0.5))


JUNCTIONS = ((0, "proximal/mid"), (1, "mid/distal"))


# ---------------------------------------------------------------- scan (pure, tested by --check)

def scan(by_art, D, min_length=helpers.MIN_LENGTH):
    """One row per segment and interval: n of each group, FVE of component 1, mean scores, OR and p."""
    rows = []
    for a in helpers.ARTERIES:
        for part, seg in enumerate(helpers.NAMES[a]):
            y_all = helpers.group_of(D, (seg,))
            for label, lo, hi in INTERVALS:
                ids, X = helpers.segment_grids(by_art.get(a, []), part, 0.0, (lo, hi), min_length)
                y = y_all.reindex([str(i) for i in ids]).to_numpy(float)
                keep = ~np.isnan(y)
                n0, n1 = int((y[keep] == 0).sum()), int((y[keep] == 1).sum())
                row = {"seg": seg, "interval": label, "lo": lo, "hi": hi, "n0": n0, "n1": n1}
                if min(n0, n1) >= helpers.FPCA_MIN:
                    r = helpers.score_test(X[keep], y[keep], D.loc[[str(i) for i, k in zip(ids, keep) if k]], k=1)
                    row |= {"fve": r["fve"][0], "b": r["b"][0], "se": r["se"][0], "p": r["p"],
                            "m0": r["means"][0][0][1], "m1": r["means"][1][0][1]}
                rows.append(row)
    S = pd.DataFrame(rows)
    for c in ("fve", "b", "se", "p", "m0", "m1"):
        if c not in S:
            S[c] = np.nan
    tested = S["p"].notna()
    m = int(tested.sum())
    S["q"] = np.nan
    if m:
        p = S.loc[tested, "p"].to_numpy()
        o = np.argsort(p)
        q = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]
        S.loc[S.index[tested][o], "q"] = np.minimum(q, 1.0)
    S["bonferroni"] = S["p"] < ALPHA / max(m, 1)
    return S


def junction_grids(profiles, junction, frac, min_length=helpers.MIN_LENGTH):
    """(ids, grid matrix) of the interval across boundary junction (0: pm, 1: md): the last frac of the upper segment
    and the first frac of the lower one, on the grid with the boundary at t = 0.5, each curve minus nothing yet."""
    ids, rows = [], []
    for pos, kappa, pm, md, pid in profiles:
        pos, kappa = np.asarray(pos, float), np.asarray(kappa, float)
        u0, b0, l1 = (pos[0], pm, md) if junction == 0 else (pm, md, pos[-1])
        if not u0 < b0 < l1:
            continue
        a, b = b0 - frac * (b0 - u0), b0 + frac * (l1 - b0)
        m = (pos >= a) & (pos <= b)
        if m.sum() < helpers.MIN_POINTS or pos[m][-1] - pos[m][0] < min_length or not pos[m][0] < b0 < pos[m][-1]:
            continue
        rows.append(helpers.to_grid(pos[m], kappa[m], (pos[m][0], b0, pos[m][-1]), (0.0, 0.5, 1.0)))
        ids.append(pid)
    return ids, np.array(rows).reshape(-1, helpers.GRID_N)


def junction_scan(by_art, D, min_length=helpers.MIN_LENGTH):
    """One row per artery, boundary and fraction: the first-score test across the boundary."""
    rows = []
    for a in helpers.ARTERIES:
        for j, name in JUNCTIONS:
            segs = helpers.NAMES[a][j:j + 2]
            y_all = helpers.group_of(D, segs)
            for label, f in JUNCTION_FRACS:
                ids, X = junction_grids(by_art.get(a, []), j, f, min_length)
                y = y_all.reindex([str(i) for i in ids]).to_numpy(float)
                keep = ~np.isnan(y)
                n0, n1 = int((y[keep] == 0).sum()), int((y[keep] == 1).sum())
                row = {"artery": a, "junction": name, "segs": segs, "interval": f"last {label} + first {label}",
                       "n0": n0, "n1": n1}
                if min(n0, n1) >= helpers.FPCA_MIN:
                    r = helpers.score_test(X[keep], y[keep], D.loc[[str(i) for i, k in zip(ids, keep) if k]], k=1)
                    row |= {"fve": r["fve"][0], "b": r["b"][0], "se": r["se"][0], "p": r["p"],
                            "m0": r["means"][0][0][1], "m1": r["means"][1][0][1]}
                rows.append(row)
    return pd.DataFrame(rows)


def boundary_test(by_art, D):
    """Per artery and boundary: its arc length as a fraction of the artery's traced length, per group (plaque-free vs
    plaque in either adjoining segment), and the adjusted OR per SD with the LR test."""
    rows = []
    for a in helpers.ARTERIES:
        frac = {}
        for pos, _, pm, md, pid in by_art.get(a, []):
            L = pos[-1] - pos[0]
            if L > 0:
                frac[str(pid)] = ((pm - pos[0]) / L, (md - pos[0]) / L)
        for j, name in JUNCTIONS:
            segs = helpers.NAMES[a][j:j + 2]
            y = helpers.group_of(D, segs)
            d = D.assign(y=y, x=pd.Series({k: v[j] for k, v in frac.items()}, dtype=float)).dropna(subset=["y", "x"])
            row = {"artery": a, "junction": name, "segs": segs, "n0": int((d["y"] == 0).sum()),
                   "n1": int((d["y"] == 1).sum()), "x0": d.loc[d["y"] == 0, "x"], "x1": d.loc[d["y"] == 1, "x"]}
            if min(row["n0"], row["n1"]) >= helpers.MIN_CELL and d["x"].std() > 0:
                X0 = np.column_stack([np.ones(len(d)), helpers.risk_matrix(d)])
                f0 = helpers.fit_glm(X0, d["y"].to_numpy(float))
                f1 = helpers.fit_glm(np.column_stack([X0, ((d["x"] - d["x"].mean()) / d["x"].std()).to_numpy()]),
                                d["y"].to_numpy(float))
                row |= {"b": f1["beta"][-1], "se": f1["se"][-1], "p": helpers.lr_test(f0, f1, 1)[1]}
            rows.append(row)
    return rows


# ---------------------------------------------------------------- report and figure

def report_interval(S, J=None, B=None):
    from helpers import count
    t = S[S["p"].notna()].sort_values("p")
    m = len(t)

    def line(r):
        return (helpers.SEG_SHORT[r.seg], r.interval, f"{r.lo:.2f}-{r.hi:.2f}", count(r.n0), count(r.n1),
                f"{100 * r.fve:.0f}", f"{r.m0:+.2f}", f"{r.m1:+.2f}",
                f"{np.exp(r.b):.2f} ({np.exp(r.b - 1.96 * r.se):.2f} to {np.exp(r.b + 1.96 * r.se):.2f})",
                helpers.fmt_p(r.p), f"{r.q:.3f}", "yes" if r.bonferroni else "")
    head = ["segment", "interval", "fraction", "n plaque-free", f"n {helpers.W['sick']}", "FVE comp. 1, %",
            "mean score plaque-free", f"mean score {helpers.W['sick']}", "OR per SD (95% CI)", "p", "BH q",
            f"Bonferroni ({m})"]
    hits = t[t["p"] < ALPHA]
    L = [f"# Interval scan: first FPCA component, plaque-free vs {helpers.W['title']}\n",
         "A deliberate search over segment sub-intervals, cherry picking accepted (baseline_interval_scan.py). BL data "
         "only; no follow-up outcome is read. A region chosen here must be written down before the follow-up outcome "
         "is linked for it. An OR above 1: a higher first score goes with plaque (more bending at the interval's "
         "start). The q values and the Bonferroni column are for information; nothing is filtered on them.\n",
         f"## Hits (p < {ALPHA}): {len(hits)} of {m} tested cells\n"]
    L += helpers.md_table(head, [line(r) for r in hits.itertuples()]) if len(hits) else ["None.\n"]
    L += ["## All tested cells, sorted by p\n"]
    L += helpers.md_table(head, [line(r) for r in t.itertuples()])
    if J is not None and len(J):
        L += ["## Junctions: intervals across a segment boundary (boundary at t = 0.5)\n",
              f"Plaque-free against {helpers.W['plaque']} in either adjoining segment. Same first-score test. The "
              "component's sign is positive at the interval's start; across a boundary component 1 is often a bump or "
              "dip at the boundary (t = 0.5), so read the OR's direction with the component's shape.\n"]
        L += helpers.md_table(["artery", "boundary", "interval", "n plaque-free", f"n {helpers.W['sick']}", "FVE comp. 1, %",
                          "mean score plaque-free", f"mean score {helpers.W['sick']}", "OR per SD (95% CI)", "p"],
                         [(helpers.ARTERY_LABEL[r.artery], f"{r.junction} ({' / '.join(helpers.SEG_SHORT[x] for x in r.segs)})",
                           r.interval, count(r.n0), count(r.n1),
                           *((f"{100 * r.fve:.0f}", f"{r.m0:+.2f}", f"{r.m1:+.2f}",
                              f"{np.exp(r.b):.2f} ({np.exp(r.b - 1.96 * r.se):.2f} to {np.exp(r.b + 1.96 * r.se):.2f})",
                              helpers.fmt_p(r.p)) if not np.isnan(getattr(r, "p", np.nan)) else ("",) * 5))
                          for r in J.itertuples()])
    if B:
        L += ["## Boundary position (fraction of the artery's traced length)\n",
              "A boundary placed differently with plaque would by itself move bends between the two segments. Mean (SD) "
              "per group; OR per SD adjusted for the six risk factors, LR test.\n"]
        L += helpers.md_table(["artery", "boundary", "n plaque-free", f"n {helpers.W['sick']}", "plaque-free, mean (SD)",
                          f"{helpers.W['sick']}, mean (SD)", "OR per SD (95% CI)", "p"],
                         [(helpers.ARTERY_LABEL[r["artery"]], f"{r['junction']} ({' / '.join(helpers.SEG_SHORT[x] for x in r['segs'])})",
                           count(r["n0"]), count(r["n1"]), helpers.mean_sd(r["x0"], 3), helpers.mean_sd(r["x1"], 3),
                           (f"{np.exp(r['b']):.2f} ({np.exp(r['b'] - 1.96 * r['se']):.2f} to "
                            f"{np.exp(r['b'] + 1.96 * r['se']):.2f})") if "p" in r else "", helpers.fmt_p(r.get("p")))
                          for r in B])
    skipped = S[S["p"].isna()]
    if len(skipped):
        L += [f"## Not tested (fewer than {helpers.FPCA_MIN} curves in a group)\n"]
        L += helpers.md_table(["segment", "interval", "n plaque-free", f"n {helpers.W['sick']}"],
                         [(helpers.SEG_SHORT[r.seg], r.interval, count(r.n0), count(r.n1)) for r in skipped.itertuples()])
    return "\n".join(L)


def plot_interval(S, folder):
    """Heat map: segments as rows, intervals as columns, -log10 p signed by the OR direction; hits outlined."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.patches import Rectangle
    helpers.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    labels = [lab for lab, _, _ in INTERVALS]
    M = np.full((len(helpers.SEGS), len(labels)), np.nan)
    for r in S.itertuples():
        if not np.isnan(r.p):
            M[helpers.SEGS.index(r.seg), labels.index(r.interval)] = np.sign(r.b) * -np.log10(max(r.p, 1e-12))
    lim = max(2.0, np.nanmax(np.abs(M)) if np.isfinite(M).any() else 2.0)
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    im = ax.imshow(np.ma.masked_invalid(M), cmap=diverging_cmap(), norm=TwoSlopeNorm(0, -lim, lim), aspect="auto")
    for r in S.itertuples():
        i, j = helpers.SEGS.index(r.seg), labels.index(r.interval)
        if np.isnan(r.p):
            ax.text(j, i, "-", ha="center", va="center", fontsize=6, color=INK2)
        elif r.p < ALPHA:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=INK, lw=1.2))
            ax.text(j, i, "$<$0.001" if r.p < 0.001 else f"{r.p:.3f}", ha="center", va="center", fontsize=5.5,
                    color=INK)
    ax.set_xticks(range(len(labels)), [f"{lab}\n{lo:.2f}-{hi:.2f}" for lab, lo, hi in INTERVALS], fontsize=6,
                  rotation=45, ha="right")
    ax.set_yticks(range(len(helpers.SEGS)), [helpers.SEG_SHORT[s] for s in helpers.SEGS], fontsize=7)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("$-\\log_{10} p$, signed by OR direction\n(positive: higher score with plaque)", fontsize=7,
                 color=INK2)
    cb.ax.tick_params(labelsize=6.5)
    ax.set_title(f"First FPCA component by interval: plaque-free vs {helpers.W['plaque']} (outlined: $p<${ALPHA})",
                 fontsize=8.5, color=INK, loc="left")
    fig.tight_layout()
    out = folder / f"baseline_interval_scan{helpers.W['suffix']}.pdf"
    fig.savefig(out)
    plt.close(fig)
    return [out]


# ---------------------------------------------------------------- check

def synthetic_interval(seed=0, n=900, shift=0.7, junction_shift=0.0):
    """(profiles by artery, D): smooth random profiles; participants with plaque in the dRCA have their first half of
    the dRCA shifted along its dominant shape (positive at its start)."""
    rng = np.random.default_rng(seed)
    ids = [str(i) for i in range(n)]
    D = pd.DataFrame({"age": rng.normal(57, 9, n), "sbp": rng.normal(135, 18, n), "tc": rng.normal(5.6, 1, n),
                      "hdl": rng.normal(1.6, 0.4, n), "male": rng.integers(0, 2, n).astype(float),
                      "smoking": (rng.random(n) < 0.15).astype(float)}, index=ids)
    for s in helpers.SEGS:
        D[f"obs_{s}"] = (rng.random(n) < 0.12).astype(float)
    D["clean"] = (D[[f"obs_{s}" for s in helpers.SEGS]].sum(axis=1) == 0).astype(float)
    pos = np.arange(0.0, 90.0, 0.5)
    by_art = {}
    for a in helpers.ARTERIES:
        rows = []
        for i, pid in enumerate(ids):
            pm, md = 30.0 + rng.normal(0, 1.5), 60.0 + rng.normal(0, 1.5)
            k = 0.06 + 0.002 * rng.normal(size=len(pos))
            for c in rng.uniform(0, 90, 6):  # smooth bumps anywhere
                k += rng.normal(0, 0.01) * np.exp(-0.5 * ((pos - c) / 4.0) ** 2)
            if a == "RCA":  # the first half of the dRCA: one dominant shape, shifted with plaque in the dRCA
                u = (pos - md) / 15.0
                inside = (u >= 0) & (u <= 1)
                z = rng.normal() + shift * D.at[pid, "obs_drca"]
                k = k + inside * 0.03 * z * np.cos(np.pi * np.clip(u, 0, 1))
                if junction_shift:  # a bend at the pRCA/mRCA boundary, sharper with plaque in either segment
                    zj = rng.normal() + junction_shift * max(D.at[pid, "obs_prca"], D.at[pid, "obs_mrca"])
                    k = k + 0.03 * zj * np.exp(-0.5 * ((pos - pm) / 3.0) ** 2)
            rows.append((pos, k, pm, md, pid))
        by_art[a] = rows
    return by_art, D


def check_interval():
    by_art, D = synthetic_interval()
    ids, X = helpers.segment_grids(by_art["RCA"], 2, 0.0, (0.0, 0.5))
    Xf, _ = helpers.curves([p[:4] for p in by_art["RCA"]], 2, "ends", 0.0)
    assert len(ids) == len(X) and X.shape[1] == helpers.GRID_N and len(Xf) == len(X), "cut curves on the grid"
    S = scan(by_art, D)
    assert len(S) == len(helpers.SEGS) * len(INTERVALS)
    hit = S[(S["seg"] == "drca") & (S["interval"] == "first half")].iloc[0]
    assert hit.p < 0.001 and hit.b > 0, (hit.p, hit.b)
    null = S[~S["seg"].isin(["drca"]) & S["p"].notna()]
    assert (null["p"] < ALPHA).mean() < 0.15, (null["p"] < ALPHA).mean()
    S.loc[S.index[:3], "p"] = np.nan  # a few untested cells
    for kind in helpers.KINDS:
        helpers.use(kind)
        text = report_interval(S)
        assert "drca" not in text and "dRCA" in text and "## Hits" in text
        with tempfile.TemporaryDirectory() as tmp:
            assert all(f.exists() for f in plot_interval(S, tmp))
    helpers.use("obstructive")
    ids_j, Xj = junction_grids(by_art["RCA"], 0, 0.5)
    assert len(ids_j) and Xj.shape[1] == helpers.GRID_N
    bj, Dj = synthetic_interval(seed=4, junction_shift=0.8)
    J = junction_scan(bj, Dj)
    assert len(J) == len(helpers.ARTERIES) * len(JUNCTIONS) * len(JUNCTION_FRACS)
    hitj = J[(J["artery"] == "RCA") & (J["junction"] == "proximal/mid")]
    assert (hitj["p"] < 0.001).any(), hitj[["interval", "p"]]
    nullj = J[J["artery"] != "RCA"]
    assert (nullj["p"] < ALPHA).mean() < 0.3, nullj["p"]
    B = boundary_test(bj, Dj)
    assert len(B) == len(helpers.ARTERIES) * len(JUNCTIONS) and all(0.001 < r["p"] for r in B if "p" in r)
    text = report_interval(scan(by_art, D), J, B)
    assert "## Junctions" in text and "## Boundary position" in text
    print(text[:1500])
    print("\nall checks passed")


# ---------------------------------------------------------------- main

def main_interval():
    ap = argparse.ArgumentParser(description=DOC_INTERVAL, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--rows", default=None, help="the baseline_plaque_geometry folder (profiles.csv, boundaries.csv)")
    ap.add_argument("--min-length", type=float, default=helpers.MIN_LENGTH, help="shortest cut curve in mm (default 10)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "baseline_interval_scan.md"))
    args = ap.parse_args()
    if args.check:
        check_interval()
        return
    from helpers import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "baseline_plaque_geometry")
    prof = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
    meta = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    by_art = helpers.by_artery(prof, meta)
    bl, _ = helpers.cohort_sheets()
    have = helpers.tracer_ids()
    for kind, k in helpers.KINDS.items():
        helpers.use(kind)
        _, D = helpers.groups(bl, have, k["min_rank"], k["sick"])
        S = scan(by_art, D, args.min_length)
        J = junction_scan(by_art, D, args.min_length)
        B = boundary_test(by_art, D)
        text = report_interval(S, J, B)
        out = Path(args.out)
        out = out.with_name(out.stem + helpers.W["suffix"] + out.suffix)
        out.write_text(text, encoding="utf-8")
        files = plot_interval(S, rows)
        hits = S[S["p"] < ALPHA].sort_values("p")
        print(f"{kind}: {len(hits)} hits of {int(S['p'].notna().sum())} tested cells")
        for r in hits.itertuples():
            print(f"  {helpers.SEG_SHORT[r.seg]:5s} {r.interval:15s} p = {r.p:.4f}, OR {np.exp(r.b):.2f}")
        for r in J[J["p"] < ALPHA].sort_values("p").itertuples():
            print(f"  {helpers.ARTERY_LABEL[r.artery]} {r.junction} boundary, {r.interval}: p = {r.p:.4f}, OR {np.exp(r.b):.2f}")
        for r in B:
            if r.get("p", 1) < ALPHA:
                print(f"  boundary position {helpers.ARTERY_LABEL[r['artery']]} {r['junction']}: p = {r['p']:.4f}")
        print(f"written to {out} and {', '.join(str(f) for f in files)}")


# ====================================================================================================
# command line
# ====================================================================================================
# severity and cross: the two secondary analyses of sec:method-secondary (2026-12-10)
# ====================================================================================================

DOC_SEVERITY = """Severity (sec:method-secondary): do the angle, |a| and curvature go with the severity of the plaque that develops?

    python CGPS_data/thesis_final/s07_secondary_plaque.py severity [--ct-rows DIR] [--nodes 30] [--out MD]
    python CGPS_data/thesis_final/s07_secondary_plaque.py severity --check   # simulated data, needs no data

Written 2026-12-10 (user: "a secondary test ... that looks at severity, does the angle, assymetry and curvature go
with severity of plaque (the proportional model)"; 4 grades, proportional odds and its LR test). Secondary analysis
(user, 2026-12-10: the note that it was decided after the outcome was linked was a mistake from the earlier outcomes).

Switched from proportional odds to partial proportional odds on 2026-12-10 (user: "switch to Partial proportional
odds for all code"). Not a consequence of the LR test of proportional odds (user, 2026-12-10: the earlier note
saying so was a mistake from the earlier outcomes).

Rows: those of the main models (s04 cohort rows, helpers.cohort, s06.analysis_rows): the plaque-free cohort, the same
participants and segment rows. The grade at FU: none (0) < minimal (1) < mild (2) < moderate or worse (3).
  Model         partial proportional odds: P(grade >= k) = expit(alpha_k + x'beta + z'gamma_k), k = 1, 2, 3, with the
                risk factors (and segment intercepts, log follow-up) in x with one slope, and the geometry in z with its
                own slope at each cut point (OR at minimal or worse, mild or worse, moderate or worse). LR test of the
                geometry against the risk factors, q = 3 per geometry term.
  Bifurcation   the worst grade of the pLAD and pLCx (both graded, as bif_y), with mild and moderate or worse merged
                (BIF_TOP; three levels, two cut points), helpers.fit_ordinal, x = the covariates of the bifurcation
                model (s06.bif_design; the cut points take the intercept), z = angle and |a|: LR test q = 4, ORs per
                SD at each cut point. Merged on 2026-12-11 (user), after the run: with 9 participants at moderate or
                worse, the partial fit gave P(moderate or worse) above P(mild or worse) in 8 rows (excess up to 0.26).
  Curvature     the grade of each of the nine segments, the same model with a person random intercept
                (helpers.fit_ordinal_glmm, Gauss-Hermite, --nodes), x = the curvature model's covariates (s06.curv_design;
                the first segment intercept dropped, the cut points take it), z = curvature: LR test q = 3, ORs per SD
                at each cut point conditional on the random intercept.
  For comparison   the proportional odds model (one geometry OR over all cut points) and the LR test of proportional
                odds (partial against proportional, q = 2 and q = 2; the likelihood ratio form of Brant's test, for
                the geometry terms only).
An OR above 1 means a higher grade per SD. Fitted only when every grade holds at least MIN_CELL rows. Writes
severity.md and severity.pdf/png (ORs per cut point beside the proportional odds OR) in results/: aggregates only.
"""

LEVELS = ("none", "minimal", "mild", "moderate or worse")
CUT_LABELS = {1: "minimal or worse", 2: "mild or worse", 3: "moderate or worse"}
BIF_TOP = 2  # bifurcation: mild and moderate or worse merged (2026-12-11, user; DOC_SEVERITY)
SEV_TERMS = {"bifurcation": ("angle (per SD)", "|a| (per SD)"), "curvature": ("curvature (per SD)",)}


def severity_rows(bl, fu, ct_rows):
    """(curvature segment rows with grade, person table P, bifurcation participants with grade) of the main models."""
    import s06_association_prediction as s06
    have, F = helpers.load_rows(Path(ct_rows))
    _, P, S = helpers.cohort(bl, fu, have, F)
    C, B, _ = s06.analysis_rows(P, S)
    R = helpers.ranks(fu.reindex(P.index), helpers.SEGS).clip(upper=helpers.MODERATE)
    C = C.assign(grade=[R.at[i, s] for i, s in zip(C["id"], C["seg"])])
    B = B.assign(grade=R.loc[B.index, list(helpers.BIF_SEGS)].max(axis=1))
    return C.dropna(subset=["grade"]).reset_index(drop=True), P, B.dropna(subset=["grade"])


def fit_severity(X, names, g, terms, ids=None, nodes=30, top=len(LEVELS) - 1):
    """Partial proportional odds fit of one model (the analysis), with its base and the proportional odds fit for
    comparison: counts per grade, the geometry ORs, and the LR tests. X holds the extended covariates without an
    intercept column. top: the highest grade fitted, the grades above it merged into it (cut points 1..top); counts
    stay per grade of LEVELS."""
    g = np.asarray(g, int)
    out = {"counts": [int((g == v).sum()) for v in range(len(LEVELS))], "top": top}
    g = np.minimum(g, top)
    if min(int((g == v).sum()) for v in range(top + 1)) < MIN_CELL:
        return out
    cols = [names.index(t) for t in terms]
    base = [j for j in range(len(names)) if j not in cols]
    fit = ((lambda X_, free=(): helpers.fit_ordinal(X_, g, free)) if ids is None else
           (lambda X_, free=(): helpers.fit_ordinal_glmm(X_, g, ids, nodes, free)))
    f0, f1 = fit(X[:, base]), fit(X)
    fp = fit(X, free=cols)
    out["po"] = {t: helpers.slope(f1, j, 1) for t, j in zip(terms, cols)}
    out["cuts"] = {t: {k: helpers.slope(fp, j, k) for k in range(1, top + 1)} for t, j in zip(terms, cols)}
    out["test geometry"] = (*helpers.lr_test(f0, fp, top * len(cols)), top * len(cols))
    out["test partial"] = (*helpers.lr_test(f1, fp, (top - 1) * len(cols)), (top - 1) * len(cols))
    out["ok"] = bool(f0["ok"] and f1["ok"] and fp["ok"])
    out["fits"] = {"base": f0, "proportional odds": f1, "partial proportional odds": fp}
    if ids is not None:
        out["sigma"] = f1["sigma"]
    return out


def run_severity(C, P, B, nodes=30, followup=True):
    """Severity fits of both models; followup=False drops log follow-up (the cross-sectional design of cross)."""
    import s06_association_prediction as s06
    res = {}
    X, names = s06.bif_design(B, "extended")
    X, names = (X, names) if followup else _drop_followup(X, names)
    k = names.index("intercept")
    res["bifurcation"] = fit_severity(np.delete(X, k, axis=1), names[:k] + names[k + 1:], B["grade"],
                                      SEV_TERMS["bifurcation"], top=BIF_TOP)
    res["bifurcation"]["n"] = len(B)
    X, names = s06.curv_design(C, P, "extended")
    X, names = (X, names) if followup else _drop_followup(X, names)
    X, names = X[:, 1:], names[1:]  # the first segment intercept: the cut points take it
    res["curvature"] = fit_severity(X, names, C["grade"], SEV_TERMS["curvature"], C["id"].to_numpy(), nodes)
    res["curvature"]["n"] = int(C["id"].nunique())
    return res


def fit_warnings(r):
    """One line per fit of one fit_severity result that fails the ok check (2026-12-11, user: "add code that checks"):
    which fit (base, proportional odds, partial proportional odds), whether the optimiser converged (its message and
    the largest absolute gradient), and between which cut points the cumulative probabilities cross, with the number of
    rows (helpers.count: 1-4 shown as <5) and the largest excess."""
    lines = []
    for name, f in r.get("fits", {}).items():
        if f["ok"]:
            continue
        c, parts = f["checks"], []
        if not c["converged"]:
            # BFGS often reports precision loss at the maximum: the gradient says whether it is one
            parts.append(f"optimiser did not report convergence ({c['message']}; largest |gradient| "
                         f"{c['max_grad']:.1e})")
        for k, (n, worst) in c["crossing"].items():
            if n:
                parts.append(f"P({CUT_LABELS[k + 1]}) above P({CUT_LABELS[k]}) in {helpers.count(n)} rows "
                             f"(largest excess {worst:.1e})")
        lines.append(f"{name} fit: " + ("; ".join(parts) or "flagged, no reason found"))
    return lines or ["a fit did not converge or its cumulative probabilities cross"]


def severity_tables(res, design=()):
    """(rows per grade, ORs, LR tests) of one run_severity result as markdown lines; design: leading cells of every
    row (the design column of cross)."""
    from helpers import count, or_ci
    head = ["design"] if design else []
    counts = [(*design, m, count(r["n"]), *(count(c) for c in r["counts"])) for m, r in res.items()]
    rows, tests = [], []
    for m, r in res.items():
        if "po" not in r:
            rows.append((*design, m, "not fitted (a grade below MIN_CELL)", "", "", "", ""))
            continue
        for t, (b, se) in r["po"].items():
            rows.append((*design, m, t, *(or_ci(*r["cuts"][t][k]) if k in r["cuts"][t] else
                                          f"merged into {CUT_LABELS[r['top']]}" for k in CUT_LABELS), or_ci(b, se)))
        for key, nm in (("test geometry", "geometry, partial proportional odds vs risk factors"),
                        ("test partial", "proportional odds of the geometry (partial vs proportional)")):
            lr, p, q = r[key]
            tests.append((*design, m, nm, f"{lr:.2f}", q, helpers.fmt_p(p)))
        if not r["ok"]:
            tests += [(*design, m, f"warning: {w}", "", "", "") for w in fit_warnings(r)]
    return (helpers.md_table([*head, "model", "participants", *LEVELS], counts),
            helpers.md_table([*head, "model", "term", *(f"at {v}" for v in CUT_LABELS.values()),
                              "proportional odds (comparison)"], rows),
            helpers.md_table([*head, "model", "test", "LR", "q", "p"], tests))


def report_severity(res, script=None):
    import hashlib
    code = hashlib.sha256(Path(script).read_bytes()).hexdigest()[:12] if script else "-"
    counts, ors, tests = severity_tables(res)
    L = ["# Severity: geometry and the grade of plaque at follow-up (sec:method-secondary)\n",
         f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Script sha256 {code}. Plaque-free cohort, rows of the "
         "main models. Partial proportional odds (cumulative logit, the geometry with its own OR at each cut point), "
         "OR per SD > 1: a higher grade. Bifurcation: worst grade of the pLAD and pLCx, one row per participant. "
         "Bifurcation: mild and moderate or worse merged (two cut points, LR q = 4). "
         "Curvature: grade per segment, person random intercept (OR conditional on it).\n",
         "## Rows per grade\n", *counts,
         "## Odds ratios per SD (Wald 95% CI)\n",
         "Partial proportional odds: the OR at each cut point. Proportional odds, for comparison: one OR over all cut "
         "points.\n", *ors,
         "## Likelihood ratio tests\n", *tests]
    if "sigma" in res["curvature"]:
        L += [f"Curvature model: SD of the person random intercept {res['curvature']['sigma']:.2f}.\n"]
    return "\n".join(L)


SEVERITY_TERM = {"angle (per SD)": "Bifurcation angle", "|a| (per SD)": "LAD/LCx asymmetry $|a|$",
                 "curvature (per SD)": "Curvature"}  # as s06 TERM_LABEL (2026-12-10, user: clearer figures)


def severity_plot_rows(res):
    """Tidy rows of draw_severity from one run_severity result or {design label: result}: (design, term, cut, log OR,
    SE), cut 1-3 for the cut points of the partial proportional odds model and "PO" for the proportional odds OR."""
    designs = res if "curvature" not in res else {"": res}
    rows = []
    for lab, r_ in designs.items():
        for m, r in r_.items():
            for t in r.get("po", {}) if isinstance(r, dict) else ():
                rows += [(lab, SEVERITY_TERM.get(t, t), k, *r["cuts"][t][k]) for k in r["cuts"][t]]
                rows.append((lab, SEVERITY_TERM.get(t, t), "PO", *r["po"][t]))
    return rows


SEVERITY_MODEL = {"Bifurcation angle": "Bifurcation", "LAD/LCx asymmetry $|a|$": "Bifurcation", "Curvature": "Curvature"}
SEVERITY_UNIT = {"Bifurcation": "participants", "Curvature": "segments"}  # what n under each OR counts


def severity_events(res):
    """{(design, model): {cut: rows at or above the cut point}} of draw_severity from one run_severity result or
    {design label: result}; participants in the bifurcation model, segments in the curvature model; counts below
    MIN_CELL hidden (helpers.count)."""
    designs = res if "curvature" not in res else {"": res}
    return {(lab, m.capitalize()): {k: helpers.count(sum(r["counts"][k:])) for k in CUT_LABELS}
            for lab, r_ in designs.items() for m, r in r_.items() if "po" in r}


def plot_severity(res, folder, name="severity"):
    """ORs per SD at each cut point (partial proportional odds) in one panel per feature (severity_plot_rows ->
    draw_severity). res: one run_severity result (with the numbers and the LR p), or {design label: result} side by
    side. 2026-12-10: severity_rows renamed severity_plot_rows here; the two functions shared a name, so the data
    runs (main_severity, main_cross) called this one with the arguments of the other."""
    rows = severity_plot_rows(res)
    # no heading above the panels (user, 2026-12-10: "remove the top of figure 7.9 and put in a table instead"); the
    # rows and the two p are in tab:results-severity (severity.md)
    return draw_severity(rows, Path(folder) / name, None, severity_events(res)) if rows else []


def draw_severity(rows, stem, heads=None, events=None):
    """One panel per feature, the three cut points of the partial proportional odds model along the x axis and the
    OR per SD (95% CI) on a log y axis, so a rise or fall with the grade reads left to right (no line joins the points:
    there is no grade between the cut points; user, 2026-12-10); the OR (95% CI) of each point under its cut point, in
    the colour of its design. Above the panels of a model one heading over them with its rows and, on the next lines,
    the p of its LR test of the geometry and of the test of proportional odds, each named (heads, one design only; none
    without heads, the panel titles name the features). A second design is drawn beside the first in dark pink, with a
    legend above the panels. 2026-12-10 (user: "it is to show that it rises or falls with the grades"; "keep the style
    with having the values in the plot"): replaces the forest plot of earlier that day (in git history). The
    proportional odds OR ("PO" rows) is left out (user, 2026-12-10: the comparison model, in the text and the report
    only). events ({(design, model): {cut: n}}, severity_events): n at or above each cut point under its OR (user,
    2026-12-10), since it sets the width of the CI; what n counts (participants or segments) under the values of each
    panel, and the legend of two designs under the figure (user, 2026-12-10). Later on 2026-12-10
    (user: "fix all of them"): cut points written out ("Mild or worse"), the two p values named, the unit of n, the
    second design's numbers darker and the legend above."""
    import matplotlib.pyplot as plt
    from matplotlib.transforms import blended_transform_factory
    import s06_association_prediction as s06
    helpers.setup_mpl()
    heads, events = heads or {}, events or {}
    rows = [r for r in rows if r[2] != "PO" and np.isfinite(r[4])]
    designs = list(dict.fromkeys(r[0] for r in rows))
    terms = list(dict.fromkeys(r[1] for r in rows))
    colour = dict(zip(designs, (helpers.ONE, helpers.darken(helpers.TWO, 0.25))))
    off = {d: (i - (len(designs) - 1) / 2) * 0.18 for i, d in enumerate(designs)}
    cuts = sorted(CUT_LABELS)
    lines = 3 if events else 2  # OR, CI and n under each cut point
    block = 0.36 if lines == 2 else 0.44  # inches per design
    unit = 0.18 if events else 0  # what n counts, under the values (user, 2026-12-10)
    table = block * len(designs) + 0.25 + unit  # under the axis: the cut point labels, the values, what n counts
    legend = 0.28 if len(designs) > 1 else 0  # under everything (user, 2026-12-10)
    top = 1.0 if heads else 0.3
    height = 1.25 + top + table + legend
    fig, axes = plt.subplots(1, len(terms), figsize=(helpers.FIG_W, height), sharey=True)
    axes = np.atleast_1d(axes)
    fig.subplots_adjust(left=0.08, right=0.99, wspace=0.12, top=1 - top / height,
                        bottom=(0.1 + table + legend) / height)
    for ax, t in zip(axes, terms):
        tr = blended_transform_factory(ax.transData, ax.transAxes)
        model = SEVERITY_MODEL.get(t, t)
        for i, d in enumerate(designs):
            est = {k: (b, se) for d_, t_, k, b, se in rows if d_ == d and t_ == t}
            x = np.array([cuts.index(k) for k in cuts if k in est]) + off[d]
            b, se = map(np.array, zip(*(est[k] for k in cuts if k in est)))
            ax.errorbar(x, np.exp(b), yerr=[np.exp(b) - np.exp(b - 1.96 * se), np.exp(b + 1.96 * se) - np.exp(b)],
                        fmt="o", ms=4, lw=1.0, capsize=0, color=colour[d], label=d, zorder=3)
            n = events.get((d, model), {})
            for xx, k in zip(x - off[d], (k for k in cuts if k in est)):
                b_, se_ = est[k]
                text = f"{np.exp(b_):.2f}\n({np.exp(b_ - 1.96 * se_):.2f} to {np.exp(b_ + 1.96 * se_):.2f})"
                if k in n:  # "<5" in math mode: cmr10 draws "<" as an inverted exclamation mark
                    text += f"\n$n$ = {n[k]:,}" if isinstance(n[k], int) else \
                        "\n$n " + str(n[k]).replace("<", "< ") + "$"
                ax.annotate(text, (xx, 0), xycoords=tr, xytext=(0, -26 - 72 * block * i),
                            textcoords="offset points", ha="center", va="top", fontsize=6.5, color=colour[d],
                            linespacing=1.15)
        ax.set_title(t, fontsize=8.5, loc="left", pad=4)
        if events:  # what n counts, once per panel under the values (too wide to repeat under every OR)
            ax.annotate(f"$n$: {SEVERITY_UNIT.get(model, 'rows')}", (0.5, 0), xycoords="axes fraction",
                        xytext=(0, -20 - 72 * block * len(designs)), textcoords="offset points", ha="center",
                        va="top", fontsize=6.5, color=helpers.INK2)
        ax.set_xticks(range(len(cuts)))
        ax.set_xticklabels([CUT_LABELS[k].capitalize().replace(" or", "\nor") for k in cuts], fontsize=7,
                           linespacing=1.0)
        ax.set_xlim(-0.5, len(cuts) - 0.5)
        helpers.style(ax)
    lo = min(np.exp(b - 1.96 * se) for *_, b, se in rows)
    hi = max(np.exp(b + 1.96 * se) for *_, b, se in rows)
    axes[0].set_ylim(min(lo, 0.8) / 1.1, max(hi, 1.25) * 1.1)
    for ax in axes:
        helpers.or_axis(ax, "y")
    axes[0].set_ylabel("Odds ratio per SD (95% CI)", fontsize=8, color=helpers.INK2)
    fig.canvas.draw()
    for model in [m for m in dict.fromkeys(SEVERITY_MODEL.get(t, t) for t in terms) if m in heads]:  # one heading
        group = [ax for ax, t in zip(axes, terms) if SEVERITY_MODEL.get(t, t) == model]
        x0, x1 = group[0].get_position().x0, group[-1].get_position().x1
        y = group[0].get_position().y1 + 0.36 / height
        tests = f"LR test of the geometry: {s06.p_text(heads[model][1])}"
        if len(heads[model]) > 2:
            tests += f"\ntest of proportional odds: {s06.p_text(heads[model][2])}"
        fig.text(x0, y + 0.03 / height, f"{model} model, {heads[model][0]}\n{tests}", ha="left", va="bottom",
                 fontsize=7.5, color=helpers.INK2, linespacing=1.3)
        fig.add_artist(plt.Line2D([x0, x1], [y, y], transform=fig.transFigure, color=helpers.INK2, lw=0.5))
    if len(designs) > 1:
        fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=len(designs), fontsize=7.5,
                   frameon=False, bbox_to_anchor=(0.53, 0.0))
    return helpers.save(fig, stem)


def _simulated_grades(rng, X, slopes, cuts=(-0.5, -1.5, -2.5), b=None):
    """Grades 0..3 from a cumulative logit with slope vectors per cut point (rows of slopes) and an optional random
    intercept per row b."""
    from scipy.special import expit as _expit
    eta = X @ np.asarray(slopes).T + np.asarray(cuts)[None, :] + (0 if b is None else b[:, None])
    S = np.sort(_expit(eta), axis=1)[:, ::-1]  # keep P(grade >= k) decreasing in k
    return (rng.random(len(X))[:, None] < S).sum(1)


def check_severity():
    rng = np.random.default_rng(0)
    # bifurcation-sized GLM: proportional odds recovered, the PO test keeps its size and rejects changing slopes
    rej = 0
    for _ in range(40):
        X = rng.normal(size=(1200, 3))
        g = _simulated_grades(rng, X, [[0.4, -0.3, 0.2]] * 3)
        r = fit_severity(X, ["angle (per SD)", "|a| (per SD)", "x"], g, SEV_TERMS["bifurcation"])
        rej += r["test partial"][1] < 0.05
    assert rej <= 6, rej  # nominal 2 of 40
    assert abs(r["po"]["angle (per SD)"][0] - 0.4) < 0.2 and r["test geometry"][1] < 1e-6
    assert r["test geometry"][2] == 6 and abs(r["cuts"]["angle (per SD)"][3][0] - 0.4) < 0.3
    X = rng.normal(size=(3000, 3))
    g = _simulated_grades(rng, X, [[0.8, -0.3, 0.2], [0.4, -0.3, 0.2], [0.0, -0.3, 0.2]])
    r = fit_severity(X, ["angle (per SD)", "|a| (per SD)", "x"], g, SEV_TERMS["bifurcation"])
    a = r["cuts"]["angle (per SD)"]
    assert r["test partial"][1] < 1e-3 and a[1][0] > a[2][0] > a[3][0], a
    # curvature-sized GLMM: recovery and the analytic gradient
    m, J = 700, 9
    ids = np.repeat(np.arange(m), J)
    X = np.column_stack([rng.normal(size=m * J), rng.normal(size=m)[ids]])
    g = _simulated_grades(rng, X, [[0.5, 0.3]] * 3, b=rng.normal(0, 1.0, m)[ids])
    r = fit_severity(X, ["curvature (per SD)", "age"], g, SEV_TERMS["curvature"], ids, nodes=15)
    assert abs(r["po"]["curvature (per SD)"][0] - 0.5) < 0.12 and abs(r["sigma"] - 1.0) < 0.25, r
    assert r["test geometry"][2] == 3 and abs(r["cuts"]["curvature (per SD)"][1][0] - 0.5) < 0.15, r["cuts"]
    from scipy.optimize import check_grad as _cg
    f = helpers.fit_ordinal_glmm(X, g, ids, 15, free=[0])
    err = _cg(lambda t: helpers._ordinal_glmm_nll(t, *f["args"])[0], lambda t: helpers._ordinal_glmm_nll(t, *f["args"])[1],
              f["theta_full"] + 0.05)
    assert err < 1e-2 * np.sqrt(len(f["theta_full"])), err
    res = {"bifurcation": r | {"n": 10}, "curvature": r | {"n": m}}
    res["bifurcation"] = fit_severity(X[:, :1].copy(), ["angle (per SD)"], g, ("angle (per SD)",)) | {"n": len(g)}
    res["bifurcation"]["counts"][0] = 3  # a hidden count
    text = report_severity(res)
    for s in ("## Rows per grade", "| curvature | curvature (per SD) |", "proportional odds of the geometry",
              "geometry, partial proportional odds vs risk factors", "<5"):
        assert s in text, s
    with tempfile.TemporaryDirectory() as d:
        assert all(f.stat().st_size > 0 for f in plot_severity(res, d))
    print(f"severity: PO test rejections under PO {rej}/40; all checks passed")


def main_severity():
    ap = argparse.ArgumentParser(description=DOC_SEVERITY, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated checks, no data")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort_tables --rows)")
    ap.add_argument("--nodes", type=int, default=30)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "severity.md"))
    args = ap.parse_args()
    if args.check:
        check_severity()
        return
    from helpers import OUT_DIR
    bl, fu = helpers.cohort_sheets()
    C, P, B = severity_rows(bl, fu, args.ct_rows or Path(OUT_DIR) / "cohort_tables")
    res = run_severity(C, P, B, args.nodes)
    text = report_severity(res, __file__)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    print("figures:", ", ".join(str(f) for f in plot_severity(res, Path(args.out).parent)))


DOC_CROSS = """Cross-sectional comparison (sec:method-secondary): the geometry and plaque in the same baseline scan, the design
most of the literature uses, beside the longitudinal main models.

    python CGPS_data/thesis_final/s07_secondary_plaque.py cross [--rows DIR] [--ct-rows DIR] [--workers 8] [--limit N]
                                                           [--from-rows] [--nodes 30] [--out MD]
    python CGPS_data/thesis_final/s07_secondary_plaque.py cross --check   # simulated data, needs no data

Written 2026-12-10 (user: "my secondary analysis will be to test cross [sectional] ... the test that the literature
most do, to see any implications of where the plaque remodelling skew the result"); replaces the refit in the
plaque-at-baseline cohort. Secondary analysis
(user, 2026-12-10: the note that it was decided after the outcome was linked was a mistake from the earlier outcomes).

Rows: every BL scan plaque-free or with plaque (minimal or worse) in at least one of the nine segments, with BL tracer
files and the six risk factors (helpers.groups, rank 1). Features of every such participant (feature_rows: the saved
s04 rows where they exist, the rest computed; saved in --rows as cross_features.csv, reused with --from-rows).
  Curvature     segment rows, y = the segment graded minimal or worse in the same BL scan (an ungraded segment of a
                scan with plaque is left out; every segment of a plaque-free scan is 0). The curvature model of s06
                without log follow-up: GLMM, person random intercept, LR test q = 1, OR per SD within segment.
  Bifurcation   one row per participant, y = pLAD or pLCx minimal or worse in the same BL scan (both graded; 0 for a
                plaque-free scan). The bifurcation model of s06 without log follow-up: LR test q = 2, ORs per SD.
  Severity      the severity models of the severity command on the BL grade of the same rows (none < minimal < mild
                < moderate or worse; the worst of the pLAD and pLCx for the bifurcation, mild and moderate or worse
                merged as in the severity command (BIF_TOP, 2026-12-11), each segment for curvature), without log
                follow-up (run_severity, followup=False): partial proportional odds LR test of the geometry (q = 4
                bifurcation, q = 3 curvature) and ORs per cut point; the proportional odds ORs and the LR test of
                proportional odds (q = 2, q = 2) for comparison. Until 2026-12-10 the proportional odds
                LR test (q = 2, q = 1) was the test here (user, 2026-12-10: "a prespecified test of the
                cross-sectional comparison"); it was switched with the severity command.
                Fitted only when every grade holds at least MIN_CELL rows.
Standardisation over the cross-sectional rows. The longitudinal models (s06, any plaque at FU, plaque-free cohort,
the s04 rows) and their severity models (as the severity command) are refitted here so that the report and the
figures hold both designs side by side. Caveat: in the cross-sectional rows the geometry is measured on the scan that
holds the plaque, so plaque and its remodelling can have changed the lumen and centerline that were measured. Writes
cross_sectional.md, cross_sectional.pdf/png (forest plot, any plaque) and cross_sectional_severity.pdf/png (severity
ORs per cut point, both designs in each panel).
"""

CROSS_TITLES = {"long": "Longitudinal: plaque-free at baseline, plaque at follow-up",
                "cross": "Cross-sectional: plaque in the baseline scan"}
CROSS_SHORT = {"long": "Longitudinal", "cross": "Cross-sectional"}  # figure legends (2026-12-10, user: clean figures)


def _drop_followup(X, names):
    k = names.index("log follow-up")
    return np.delete(X, k, axis=1), names[:k] + names[k + 1:]


def cross_rows(bl, have, FA):
    """(person table P, curvature segment rows C sorted by participant, bifurcation participants B) of the
    cross-sectional analysis; years = NaN (no follow-up term). grade: the BL grade 0..3 (moderate or worse = 3) of the
    segment (C) or the worst of the pLAD and pLCx (B), for the severity models; y and bif_y are grade >= 1."""
    _, D = helpers.groups(bl, have, 1, "plaque")
    F = FA.assign(id=FA["id"].astype(str)).drop_duplicates("id").set_index("id")
    P = D[list(helpers.RISK)].assign(years=np.nan)
    R = helpers.ranks(bl.loc[D.index], helpers.SEGS).clip(upper=helpers.MODERATE)
    clean = D["clean"] == 1
    R.loc[clean] = 0.0
    rows = []
    for s in helpers.SEGS:
        T = F[f"T_{s}"].reindex(D.index) if f"T_{s}" in F else pd.Series(np.nan, index=D.index)
        rows.append(pd.DataFrame({"id": D.index.astype(str), "seg": s, "T": T.to_numpy(float),
                                  "grade": R[s].to_numpy(float), "y": (R[s] >= 1).astype(float).where(R[s].notna())}))
    C = pd.concat(rows, ignore_index=True).dropna(subset=["T", "y"])
    order = {s: i for i, s in enumerate(helpers.SEGS)}
    C = C.sort_values(["id", "seg"], key=lambda c: c.map(order) if c.name == "seg" else c,
                      kind="stable").reset_index(drop=True)
    Rb = R[list(helpers.BIF_SEGS)]
    gb = Rb.max(axis=1).where(Rb.notna().all(axis=1))
    cols = [c for c in ("angle", "asym") if c in F]
    B = P.assign(bif_y=(gb >= 1).astype(float).where(gb.notna()), grade=gb).join(F[cols], how="inner")
    return P, C, B.dropna(subset=["angle", "asym", "bif_y"])


def fit_design(C, P, B, followup, nodes=30):
    """{"fits": {"main bifurcation": {base, extended}, "main curvature": {base, extended}}, "tests", "n"} in the form
    s06.geometry_estimates and s06.plot_forest read."""
    import s06_association_prediction as s06
    out = {"fits": {}, "tests": {}, "n": {}}
    yb = B["bif_y"].to_numpy(float)
    out["n"]["bifurcation"] = (len(B), int(yb.sum()))
    if s06.enough(yb):
        fits = {}
        for m in ("base", "extended"):
            X, names = s06.bif_design(B, m)
            X, names = (X, names) if followup else _drop_followup(X, names)
            fits[m] = helpers.fit_glm(X, yb) | {"names": names}
        out["fits"]["main bifurcation"] = fits
        out["tests"]["main bifurcation"] = (*helpers.lr_test(fits["base"], fits["extended"], 2), 2)
    yc, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    out["n"]["curvature"] = (int(C["id"].nunique()), len(C), int(yc.sum()))
    if s06.enough(yc):
        fits = {}
        for m in ("base", "extended"):
            X, names = s06.curv_design(C, P, m)
            X, names = (X, names) if followup else _drop_followup(X, names)
            fits[m] = s06.fit_glmm(X, yc, ids, nodes) | {"names": names}
        out["fits"]["main curvature"] = fits
        out["tests"]["main curvature"] = (*helpers.lr_test(fits["base"], fits["extended"], 1), 1)
    return out


def report_cross(outs, script=None, sev=None):
    import hashlib
    import s06_association_prediction as s06
    from helpers import count
    code = hashlib.sha256(Path(script).read_bytes()).hexdigest()[:12] if script else "-"
    L = ["# Cross-sectional and longitudinal designs side by side (sec:method-secondary)\n",
         f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Script sha256 {code}. Outcome any plaque (minimal or "
         "worse): in the same BL scan (cross-sectional) or at FU in the plaque-free cohort (longitudinal, the main "
         "models). Adjusted for the six risk factors; log follow-up in the longitudinal models only. Each design "
         "standardised over its own rows. In the cross-sectional rows the geometry is measured on the scan that holds "
         "the plaque.\n", "## Participants and events\n"]
    rows = []
    for w, o in outs.items():
        nb, eb = o["n"]["bifurcation"]
        nc, rc, ec = o["n"]["curvature"]
        rows += [(CROSS_TITLES[w], "bifurcation", count(nb), count(nb), count(eb)),
                 (CROSS_TITLES[w], "curvature", count(nc), count(rc), count(ec))]
    L += helpers.md_table(["design", "model", "participants", "rows", "rows with plaque"], rows)
    ors = {w: s06.geometry_ors(o) for w, o in outs.items()}
    keys = list(dict.fromkeys(k for o in ors.values() for k in o))
    L += ["## Odds ratios per SD (Wald 95% CI)\n"]
    L += helpers.md_table(["model", "term", *(CROSS_TITLES[w] for w in outs)],
                          [(m, t, *(ors[w].get((m, t), "not fitted") for w in outs)) for m, t in keys])
    trow = []
    for k in ("main bifurcation", "main curvature"):
        cells = []
        for o in outs.values():
            t_ = o["tests"].get(k)
            cells.append("not fitted" if t_ is None else f"LR {t_[0]:.2f}, q = {t_[2]}, p = {helpers.fmt_p(t_[1])}")
        trow.append((k, *cells))
    L += ["## Likelihood ratio tests (geometry against the risk factors)\n"]
    L += helpers.md_table(["model", *(CROSS_TITLES[w] for w in outs)], trow)
    if sev:
        parts = [severity_tables(r, (CROSS_TITLES[w],)) for w, r in sev.items()]
        merged_ = [parts[0][i][:-1] + [ln for p in parts[1:] for ln in p[i][2:-1]] + [""] for i in range(3)]
        L += ["## Severity: partial proportional odds on the grade in both designs\n",
              "Grade none < minimal < mild < moderate or worse, in the same BL scan (cross-sectional) or at FU "
              "(longitudinal, as severity.md). The models of the tables above with the grade as the outcome; in the "
              "bifurcation model mild and moderate or worse merged (two cut points). OR per SD > 1: a higher grade.\n", "### Rows per grade\n", *merged_[0],
              "### Odds ratios per SD (Wald 95% CI)\n",
              "Partial proportional odds: the OR at each cut point. Proportional odds, for comparison: one OR over all "
              "cut points.\n",
              *merged_[1], "### Likelihood ratio tests\n", *merged_[2]]
    return "\n".join(L)


def _simulated_cross(rng, n=600):
    """A tiny BL sheet (helpers.groups columns) and feature rows with a planted curvature and angle effect on the
    grade (proportional odds, grades none to moderate)."""
    from scipy.special import expit as _expit, logit as _logit
    ids = [str(i) for i in range(1, n + 1)]
    bl = pd.DataFrame(index=pd.Index(ids, name="id"))
    for k, c in helpers.RISK.items():
        bl[c] = rng.integers(0, 2, n) if k in ("male", "smoking") else rng.normal(60, 8, n)
    bl[helpers.RISK["smoking"]] = np.where(bl[helpers.RISK["smoking"]] == 1, "yes", "no")
    F = pd.DataFrame({"id": ids, "angle": rng.normal(70, 20, n), "asym": rng.normal(0, 0.3, n)})
    b = rng.normal(0, 0.8, n)
    for s in helpers.SEGS:
        F[f"T_{s}"] = rng.normal(0.05, 0.01, n)
        p = _expit(-2 + 0.5 * (F[f"T_{s}"] - 0.05) / 0.01 + b
                   + (0.4 * (F["angle"] - 70) / 20 if s in helpers.BIF_SEGS else 0))
        u = rng.random(n)  # grade from a cumulative logit: minimal or worse at p, then two cut points lower
        g = sum((u < _expit(_logit(p) - c)).astype(int) for c in (0.0, 1.0, 2.0))
        bl[f"ct_cag_{s}_stenosis"] = np.array(["none", "minimal", "mild", "moderate"])[g]
    any_ = (bl[[f"ct_cag_{s}_stenosis" for s in helpers.SEGS]] != "none").any(axis=1)
    bl["ct_cag_sis"] = any_.astype(int)
    bl["ct_cag_sss"] = any_.astype(int)
    return bl, F


def check_cross():
    rng = np.random.default_rng(0)
    bl, F = _simulated_cross(rng)
    P, C, B = cross_rows(bl, set(F["id"]), F)
    assert P["years"].isna().all() and len(B) == len(P) == len(bl), (len(B), len(P))
    assert C.groupby("id").size().max() == len(helpers.SEGS)
    clean = set(bl.index[bl["ct_cag_sis"] == 0])
    assert C.loc[C["id"].isin(clean), "y"].eq(0).all() and B.loc[B.index.isin(clean), "bif_y"].eq(0).all()
    assert C.loc[~C["id"].isin(clean), "y"].sum() > 0
    assert C["y"].eq(C["grade"] >= 1).all() and B["bif_y"].eq(B["grade"] >= 1).all() and C["grade"].max() == 3
    assert B.loc[B.index.isin(clean), "grade"].eq(0).all()
    out = fit_design(C, P, B, followup=False, nodes=10)
    import s06_association_prediction as s06
    est = s06.geometry_estimates(out)
    assert abs(est[("curvature", "curvature (per SD)")][0] - 0.5) < 0.2, est
    assert est[("bifurcation", "angle (per SD)")][0] > 0.1, est
    assert "log follow-up" not in out["fits"]["main curvature"]["extended"]["names"]
    sev = run_severity(C, P, B, nodes=10, followup=False)
    assert abs(sev["curvature"]["po"]["curvature (per SD)"][0] - 0.5) < 0.15, sev["curvature"]["po"]
    assert sev["bifurcation"]["po"]["angle (per SD)"][0] > 0.1 and sev["curvature"]["test partial"][1] > 0.001
    assert sev["bifurcation"]["test geometry"][2] == 4 and sev["bifurcation"]["test partial"][2] == 2
    assert set(sev["bifurcation"]["cuts"]["angle (per SD)"]) == {1, 2} and sev["curvature"]["test geometry"][2] == 3
    text = report_cross({"long": out, "cross": out}, sev={"long": sev, "cross": sev})
    for s in ("## Participants and events", CROSS_TITLES["cross"], "| curvature | curvature (per SD) |",
              "| main curvature | LR", "## Severity: partial proportional odds", f"| {CROSS_TITLES['cross']} | curvature | "
              "curvature (per SD) |", "proportional odds of the geometry"):
        assert s in text, s
    assert text.count("| design | model | test | LR | q | p |") == 1  # one table for both designs
    with tempfile.TemporaryDirectory() as d:
        files = s06.plot_forest({CROSS_SHORT[w]: out for w in ("long", "cross")}, d, "cross_sectional")
        files += plot_severity({CROSS_SHORT[w]: sev for w in ("long", "cross")}, d, "cross_sectional_severity")
        assert len(files) == 4 and all(f.stat().st_size > 0 for f in files)
    print("cross: all checks passed")


def main_cross():
    ap = argparse.ArgumentParser(description=DOC_CROSS, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated checks, no data")
    ap.add_argument("--rows", default=None, help="folder for the BL feature rows (individual data, server only)")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort_tables --rows)")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--from-rows", action="store_true", help="reuse the feature rows of an earlier run")
    ap.add_argument("--nodes", type=int, default=30)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "cross_sectional.md"))
    args = ap.parse_args()
    if args.check:
        check_cross()
        return
    import s06_association_prediction as s06
    from helpers import OUT_DIR
    rows = Path(args.rows or Path(OUT_DIR) / "cross_sectional")
    ct_rows = Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables")
    bl, fu = helpers.cohort_sheets()
    have = helpers.tracer_ids()
    _, D = helpers.groups(bl, have, 1, "plaque")
    if args.from_rows:
        FA = pd.read_csv(rows / "cross_features.csv", dtype={"id": str})
    else:
        rows.mkdir(parents=True, exist_ok=True)
        FA = feature_rows(D, ct_rows, args.workers, args.limit)
        FA.to_csv(rows / "cross_features.csv", index=False)
    P, C, B = cross_rows(bl, have, FA)
    CL, PL, BL_ = severity_rows(bl, fu, ct_rows)  # the rows of the main models, with the FU grade
    outs = {"long": fit_design(CL, PL, BL_, followup=True, nodes=args.nodes),
            "cross": fit_design(C, P, B, followup=False, nodes=args.nodes)}
    sev = {"long": run_severity(CL, PL, BL_, args.nodes),
           "cross": run_severity(C, P, B, args.nodes, followup=False)}
    text = report_cross(outs, __file__, sev)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    files = s06.plot_forest({CROSS_SHORT[w]: o for w, o in outs.items()}, Path(args.out).parent, "cross_sectional")
    files += plot_severity({CROSS_SHORT[w]: r for w, r in sev.items()}, Path(args.out).parent,
                           "cross_sectional_severity")
    print("figures:", ", ".join(str(f) for f in files))


# ====================================================================================================

COMMANDS = {
    "baseline": main_baseline,
    "interval": main_interval,
    "severity": main_severity,
    "cross": main_cross,
}
CHECKS = ("severity", "cross", "baseline", "interval")  # the commands with a --check


def main():
    prog, args = Path(sys.argv[0]).name, sys.argv[1:]
    if args[:1] == ["--check"]:
        for cmd in CHECKS:
            print(f"== {cmd}", flush=True)
            sys.argv = [f"{prog} {cmd}", "--check"]
            COMMANDS[cmd]()
        return None
    if not args or args[0] not in COMMANDS:
        print(__doc__)
        return 0 if args[:1] in (["-h"], ["--help"]) else 2
    sys.argv = [f"{prog} {args[0]}"] + args[1:]
    return COMMANDS[args[0]]()


if __name__ == "__main__":
    sys.exit(main())
