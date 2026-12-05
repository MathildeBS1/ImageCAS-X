"""Does the baseline geometry differ between plaque-free participants and those with obstructive plaque at baseline?

    python CGPS_data/thesis_final/baseline_plaque_geometry.py [--rows DIR] [--ct-rows DIR] [--workers 8] [--limit N]
                                                              [--perm 2000] [--boot 500] [--from-rows] [--out MD]
    python CGPS_data/thesis_final/baseline_plaque_geometry.py --check   # synthetic data, needs no data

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
              ct_cag_sss == 0 (as cohort_tables.cohort), so no plaque in any segment; the same group in every
              comparison. obstructive (1), graded moderate or worse at BL in the segments of the feature: the angle
              and the asymmetry, the proximal LAD or proximal LCx (cohort_tables.BIF_SEGS); the average curvature and
              the FPCA of a segment, that segment. Everyone else is left out of that comparison (plaque below moderate,
              or obstructive plaque only elsewhere; such participants can still enter the comparison of another
              segment). Both groups need the pruned BL tracer files and the six risk factors (cohort_tables.RISK, BL);
              no FU is needed, so the plaque-free group is every plaque-free participant with tracer files, not only
              the analysed cohort.
              Two definitions of the group with plaque, every comparison, report and figure made for each (KINDS;
              2026-12-05, user: "make all of plots where any plaque in the specific segments count"): obstructive,
              moderate or worse (baseline_plaque_geometry.md, figures without suffix), and any plaque, minimal or
              worse (baseline_plaque_geometry_any.md, figures with suffix _any). The plaque-free group is the same.
  features    cohort_tables.participant, unchanged: the LM bifurcation angle, a = ln(D_LCx/D_LAD) and the average
              curvature T of the proximal and mid LAD. Rows already saved by cohort_tables (--ct-rows) are reused.
  part 1      one logistic regression per feature (4), on the groups of its comparison: obstructive (1) vs
              plaque-free (0) ~ feature + age, systolic
              BP, total and HDL cholesterol (each centred and divided by its SD) + male + current smoking. The angle and
              T centred and per SD; |a| divided by its SD, not centred (as the main bifurcation model). OR per SD with
              Wald 95% CI, two-sided LR test against the model without the feature (q = 1). Complete cases per
              model. p values unadjusted for the 4 tests. The curvature only in the pLAD and mLAD (user, 2026-12-05:
              the only segments with many participants with obstructive plaque).
  part 1b     (2026-12-05, user: "make another test that says angle times assymetry") angle x signed asymmetry, as
              the secondary analysis of the thesis (association_models.bif_design 'signed'), on the groups of the
              angle: base = the six risk factors + angle (centred, per SD) + |a| / SD(|a|); extended adds
              a / SD(a) (signed, not centred) and angle x that term. Two-sided LR test, q = 2; ORs of the two added
              terms with Wald 95% CI. With signed a the angle's effect can change sign with which branch is wider,
              which a product with |a| cannot show (root CLAUDE.md).
  part 2      on the groups of each segment's comparison, the curvature profiles of all nine segments (FPCA_SEGS; pLAD and mLAD, then the dLAD, then all nine
              on 2026-12-05, user: "make the fpca on all the segments and inclue the first 5 components")
              (fpca_options.seg_grids: segment ends aligned, 50
              grid values in degrees/mm, no smoothing; a segment under 10 mm or with fewer than five profile points is
              left out, as Methods 05). Each grid value is regressed by least squares on the group and the six risk
              factors over both groups, and the risk-factor part is subtracted (the group difference stays). Then an
              FPCA in each group separately (curvature_covariates.fpca: each curve minus its own mean, K = FPCA_K = 1); the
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
              both groups together (curvature_covariates.fpca; the group is not used), K = FPCA_K = 1 (user,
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
baseline_plaque_geometry.md next to this script: aggregates only, counts 1-4 shown as <5 (cgps_stats), a mean only from
MIN_CELL values. The FPCA is fitted whatever the number of obstructive curves (user, 2026-12-05), but needs MIN_CELL
curves in each group: fewer would let an eigenfunction show a single participant's curve (disclosure rule).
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # the shared modules in CGPS_data/
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))
import association_models as am  # noqa: E402
import cohort_tables as ct  # noqa: E402
import curvature_covariates as cc  # noqa: E402
import fpca_options as fo  # noqa: E402
from cgps_stats import MIN_CELL  # noqa: E402
from figure_colours import INK, INK2, PALETTE, SERIES  # noqa: E402

KINDS = {  # the two definitions of the group with plaque; every comparison is run for both (user, 2026-12-05)
    "obstructive": dict(min_rank=3, sick="obstructive", Sick="Obstructive", plaque="obstructive plaque",
                        title="obstructive plaque at baseline", group="obstructive in the segment", suffix=""),
    "any": dict(min_rank=1, sick="plaque", Sick="Plaque", plaque="plaque",
                title="any plaque at baseline (minimal or worse)", group="plaque in the segment", suffix="_any")}
W = dict(KINDS["obstructive"])  # the definition of the current run (use)


def use(kind):
    W.clear()
    W.update(KINDS[kind])


CURV_SEGS = ("plad", "mlad")  # the segments with many obstructive participants (user, 2026-12-05)
COMPARE = {"angle": ct.BIF_SEGS, "asym": ct.BIF_SEGS, **{f"T_{s}": (s,) for s in CURV_SEGS}}  # segments where obstructive counts
FEATURES = {"angle": "LM bifurcation angle (degrees)", "asym": r"LAD/LCx asymmetry \|a\|",
            **{f"T_{s}": f"curvature {cc.SEG_SHORT[s]} (degrees/mm)" for s in CURV_SEGS}}
FPCA_SEGS = {s: (a, i) for a in ct.ARTERIES for i, s in enumerate(ct.NAMES[a])}  # all nine (user, 2026-12-05)
COMP_COLOURS = (*SERIES, PALETTE[2], PALETTE[4])  # components 1-5: the thesis series, then green and blue
CONT = ("age", "sbp", "tc", "hdl")
FPCA_K = 1  # components in parts 2 and 3 (user, 2026-12-05: 3, 2, 3, 5, then "only be the first components": 1)
SCORES = "first score" if FPCA_K == 1 else f"first {FPCA_K} scores"  # wording in report and figure
FPCA_MIN = max(MIN_CELL, FPCA_K + 1)  # curves per group: the disclosure rule, and more curves than components
ANGLE_AT = (-1.0, 0.0, 1.0)  # signed a in SD units at which the angle's OR is shown (wider LAD, equal, wider LCx)
MODERATE = 3  # rank of "moderate" in hoe10y_qc.GRADES (none, minimal, mild, moderate, severe, occlusion)


# ---------------------------------------------------------------- groups (pure, tested by --check)

def groups(bl, have, min_rank=MODERATE, word="obstructive"):
    """(flow, person table D) of the participants who can enter a comparison: plaque-free or with plaque graded
    min_rank or worse (MODERATE: obstructive; 1: any plaque) in at least one of the nine segments, with BL tracer files
    and the six risk factors. Columns: clean (1 plaque-free), obs_<seg> (1 graded min_rank or worse in that segment at
    BL) and the risk factors. bl indexed by id (cohort_tables.by_id), have the ids with tracer files."""
    from hoe10y_qc import GRADES
    from cgps_stats import num, yes

    clean = (num(bl["ct_cag_sis"]) == 0) & (num(bl["ct_cag_sss"]) == 0)
    obs = (ct.ranks(bl, ct.SEGS) >= min_rank) & ~clean.to_numpy()[:, None]
    D = pd.DataFrame({"clean": clean.astype(float), **{f"obs_{s}": obs[s].astype(float) for s in ct.SEGS}})
    for k, c in ct.RISK.items():
        D[k] = (yes if k in ("male", "smoking") else num)(bl[c]) if c in bl else np.nan
    tracer = D.index.isin(list(have))
    risk_ok = D[list(ct.RISK)].notna().all(axis=1)
    any_obs = obs.any(axis=1)
    bif = obs[list(ct.BIF_SEGS)].any(axis=1)

    flow = Counter()
    flow["BL participants"] = len(bl)
    flow["plaque-free at baseline"] = int(clean.sum())
    flow[f"{word} in the pLAD or pLCx"] = int(bif.sum())
    for s in ct.SEGS:
        flow[f"{word} in the {cc.SEG_SHORT[s]}"] = int(obs[s].sum())
    flow[f"plaque, none {GRADES[min_rank]} or worse in the nine segments (in no comparison)"] = \
        int((~clean & ~any_obs).sum())
    for name, m in (("plaque-free", clean), (f"{word} in any of the nine", any_obs)):
        flow[f"{name}: no tracer files"] = int((m & ~tracer).sum())
        flow[f"{name}: missing risk factor"] = int((m & tracer & ~risk_ok).sum())
        flow[f"{name}: with tracer files and risk factors"] = int((m & tracer & risk_ok).sum())
    return flow, D[(clean | any_obs) & tracer & risk_ok]


def group_of(D, segs):
    """0 plaque-free, 1 obstructive in any of segs, NaN for everyone else (left out of this comparison)."""
    y = pd.Series(np.nan, index=D.index)
    y[D["clean"] == 1] = 0.0
    y[(D[[f"obs_{s}" for s in segs]] == 1).any(axis=1)] = 1.0
    return y


def risk_matrix(D, ref=None):
    """The six risk factors: the four continuous ones centred and divided by their SD over ref (default D)."""
    ref = D if ref is None else ref
    cols = [(D[c] - ref[c].mean()) / ref[c].std() for c in CONT] + [D["male"], D["smoking"]]
    return np.column_stack(cols).astype(float)


# ---------------------------------------------------------------- part 1: adjusted tests

def scaled(x, col):
    """The feature on the scale of the model: |a| / SD(|a|) (not centred), the others centred and per SD."""
    if col == "asym":
        return x.abs() / x.abs().std()
    return (x - x.mean()) / x.std()


def adjusted_test(D, col):
    """OR per SD of D[col] for obstructive plaque in the segments of COMPARE[col] against plaque-free, adjusted for
    the six risk factors, and the LR test (q = 1)."""
    d = D.assign(group=group_of(D, COMPARE[col])).dropna(subset=[col, "group"])
    y = d["group"].to_numpy(float)
    out = {"n": len(d), "k": int(y.sum()),
           "x": [d.loc[d["group"] == gv, col] for gv in (0, 1)]}
    if min(out["k"], out["n"] - out["k"]) < 2:
        return out
    X0 = np.column_stack([np.ones(len(d)), risk_matrix(d)])
    f0 = am.fit_glm(X0, y)
    f1 = am.fit_glm(np.column_stack([X0, scaled(d[col], col).to_numpy(float)]), y)
    out["b"], out["se"] = f1["beta"][-1], f1["se"][-1]
    out["lr"], out["p"] = am.lr_test(f0, f1, 1)
    return out


def interaction_test(D):
    """Angle x signed a for obstructive plaque in the pLAD or pLCx against plaque-free (part 1b): the six risk
    factors, angle and |a| in both models; the extended model adds signed a and angle x signed a. LR test q = 2."""
    d = D.assign(group=group_of(D, ct.BIF_SEGS)).dropna(subset=["angle", "asym", "group"])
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
    X0 = np.column_stack([np.ones(len(d)), risk_matrix(d), angle, scaled(d["asym"], "asym").to_numpy(float)])
    f0 = am.fit_glm(X0, y)
    X1 = np.column_stack([X0, a, angle * a])
    f1 = am.fit_glm(X1, y)
    out["terms"] = {"signed a (per SD)": (f1["beta"][-2], f1["se"][-2]),
                    "angle x signed a": (f1["beta"][-1], f1["se"][-1])}
    out["lr"], out["p"] = am.lr_test(f0, f1, 2)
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
    for s in ct.SEGS:
        col = f"T_{s}"
        if col not in D:
            continue
        y = group_of(D, (s,))
        d = D[y.notna() & D[col].notna()].assign(y=y, seg=s)
        if min(int((d["y"] == 1).sum()), int((d["y"] == 0).sum())) < MIN_CELL:
            continue
        rows.append(d.assign(z=(d[col] - d[col].mean()) / d[col].std())[["seg", "y", "z", *ct.RISK]])
    L = pd.concat(rows).rename_axis("id").reset_index()
    order = {s: i for i, s in enumerate(ct.SEGS)}
    return L.assign(o=L["seg"].map(order)).sort_values(["id", "o"], kind="stable").drop(columns="o")


def clustered(X, y, ids):
    """Logistic regression by Newton steps with standard errors clustered by participant (sandwich):
    (beta, covariance)."""
    f = am.fit_glm(X, y)
    pr = expit(X @ f["beta"])
    bread = np.linalg.pinv(X.T @ (X * (pr * (1 - pr))[:, None]))
    U = pd.DataFrame(X * (y - pr)[:, None]).groupby(np.asarray(ids)).sum().to_numpy()
    return f["beta"], bread @ (U.T @ U) @ bread


def curvature_by_segment(D):
    """Part 4: one curvature slope per segment on the stacked rows, clustered errors; Wald test of equal slopes."""
    from scipy.stats import chi2
    L = segment_rows(D)
    segs = [s for s in ct.SEGS if s in set(L["seg"])]
    out = {"segs": segs, "n": {s: (int(((L["seg"] == s) & (L["y"] == 0)).sum()),
                                   int(((L["seg"] == s) & (L["y"] == 1)).sum())) for s in segs}}
    if len(segs) < 2:
        return out
    k = len(segs)
    S = np.column_stack([(L["seg"] == s).to_numpy(float) for s in segs])
    base = np.column_stack([S, risk_matrix(L)])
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


def _fpca(X, k):
    """curvature_covariates.fpca without the warning for a zero eigenvalue in a small group (scores unused)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return cc.fpca(X, k)


def align(V, ref):
    """V with each row given the sign of its inner product with the same row of ref."""
    return V * np.where(np.sum(V * ref, axis=1) < 0, -1.0, 1.0)[:, None]


def similarity(V0, V1):
    """(|cos| of each component pair, best-matching row of V1 for each row of V0, mean squared principal cosine)."""
    C = np.abs(V0 @ V1.T)
    s = np.linalg.svd(V0 @ V1.T, compute_uv=False)
    return np.diag(C).copy(), C.argmax(axis=1), float(np.mean(s ** 2))


def group_fpca(X, g, R, k=FPCA_K):
    """Residualise, then an FPCA in each group; the obstructive components aligned to the plaque-free ones."""
    Xr = residualise(X, g, R)
    f = [_fpca(Xr[g == gv], k) for gv in (0, 1)]
    V0, V1 = f[0][1], align(f[1][1], f[0][1])
    cos, best, span = similarity(V0, V1)
    return {"Xr": Xr, "V": (V0, V1), "lam": (f[0][2], f[1][2]), "fve": (f[0][3], f[1][3]),
            "mu": (f[0][0], f[1][0]), "cos": cos, "best": best, "span": span}


def perm_test(X, g, R, perm, seed=0, k=FPCA_K):
    """Permutation p of each component's |cos| and of the span similarity (small = less alike than by chance)."""
    obs = group_fpca(X, g, R, k)
    rng = np.random.default_rng(seed)
    cos = np.empty((perm, k))
    span = np.empty(perm)
    for b in range(perm):
        gb = rng.permutation(g)
        Xr = residualise(X, gb, R)
        V0, V1 = (_fpca(Xr[gb == gv], k)[1] for gv in (0, 1))
        cos[b], _, span[b] = similarity(V0, V1)
    p = (1 + (cos <= obs["cos"][None]).sum(axis=0)) / (1 + perm)
    return obs | {"p": p, "p_span": (1 + int((span <= obs["span"]).sum())) / (1 + perm)}


def bands(Xr, V, boot, seed=0, k=FPCA_K):
    """Pointwise 2.5th and 97.5th percentiles of each component over bootstrap samples of the curves Xr, every
    sample's components given the sign of V (the group's own fit). Array (2, k, grid)."""
    rng = np.random.default_rng(seed)
    B = np.empty((boot, k, Xr.shape[1]))
    for b in range(boot):
        B[b] = align(_fpca(Xr[rng.integers(0, len(Xr), len(Xr))], k)[1], V)
    return np.percentile(B, [2.5, 97.5], axis=0)


def seg_rows(D, grids, seg):
    """(curves, participant rows, group 0/1) of the comparison of segment seg: plaque-free vs obstructive in seg."""
    X, ids = grids[FPCA_SEGS[seg]]
    keep = np.isin(ids.astype(str), D.index.astype(str))
    X, ids = X[keep], ids[keep].astype(str)
    y = group_of(D.loc[ids], (seg,))
    m = y.notna().to_numpy()
    return X[m], D.loc[ids][m], y[m].to_numpy(float)


def fpca_part(D, grids, perm, boot):
    """{seg: result} of part 2 for each segment of FPCA_SEGS; grids = fpca_options.seg_grids(...)."""
    out = {}
    for seg in FPCA_SEGS:
        X, d, g = seg_rows(D, grids, seg)
        n = (int((g == 0).sum()), int((g == 1).sum()))
        out[seg] = {"n": n}
        if min(n) < FPCA_MIN:
            continue
        res = perm_test(X, g, risk_matrix(d), perm)
        res["bands"] = [bands(res["Xr"][g == gv], res["V"][gv], boot, seed=gv) for gv in (0, 1)]
        out[seg] |= res
    return out


# ---------------------------------------------------------------- part 3: scores on shared shapes

def score_test(X, g, d, k=FPCA_K):
    """Shared FPCA of the curves X (both groups), then obstructive ~ risk factors + average curvature (+ the k scores):
    LR test q = k, OR per SD of each score, and each group's mean score with its 95% CI."""
    _, V, lam, fve, Z = _fpca(X, k)
    Z = Z / Z.std(axis=0, ddof=1)
    avg = X.mean(axis=1)
    X0 = np.column_stack([np.ones(len(g)), risk_matrix(d), (avg - avg.mean()) / avg.std(ddof=1)])
    f0 = am.fit_glm(X0, g)
    f1 = am.fit_glm(np.column_stack([X0, Z]), g)
    lr, p = am.lr_test(f0, f1, k)
    return {"V": V, "fve": fve, "b": f1["beta"][-k:], "se": f1["se"][-k:], "lr": lr, "p": p,
            "means": [[cc.mean_ci(Z[g == gv, j]) for j in range(k)] for gv in (0, 1)]}


def score_part(D, grids):
    """{seg: result} of part 3 for each segment of FPCA_SEGS."""
    out = {}
    for seg in FPCA_SEGS:
        X, d, g = seg_rows(D, grids, seg)
        n = (int((g == 0).sum()), int((g == 1).sum()))
        out[seg] = {"n": n} | (score_test(X, g, d) if min(n) >= FPCA_MIN else {})
    return out


# ---------------------------------------------------------------- report

def fmt_p(p):
    return "" if p is None or np.isnan(p) else (f"{p:.3f}" if p >= 0.001 else "<0.001")


def fmt_p_tex(p):
    """'= 0.012' or '< 0.001' for a figure (cmr10 has no '<' glyph, so it goes through mathtext)."""
    t = fmt_p(p)
    return f"$<$ {t[1:]}" if t.startswith("<") else f"= {t}"


def shown(col, x):
    """The feature in the units of the report and figure: curvature in degrees/mm, the asymmetry as |a|."""
    return np.degrees(x) if col.startswith("T_") else (x.abs() if col == "asym" else x)


def report(flow, D, part1, part2, part3, perm, boot):
    from cgps_stats import count, count_of

    L = [f"# Baseline geometry: plaque-free vs {W['title']}\n",
         "Cross-sectional, BL only (baseline_plaque_geometry.py). Exploratory: p values are unadjusted for the number "
         f"of tests. In the {W['sick']} group the narrowed lumen acts on the asymmetry's diameters and can act on the "
         "centerline, so a difference may be the plaque's effect on the measurement. Nothing here says that geometry "
         "precedes plaque.\n", "## Flow\n"]
    L += ct.md_table(["step", "n"], [(k, count(v)) for k, v in flow.items()])

    L += ["## 1. Each feature, adjusted for the six risk factors\n",
          f"Logistic regression {W['sick']} (in the segments of the comparison) vs plaque-free ~ feature + age, systolic BP, total and HDL cholesterol, "
          "male, current smoking. OR per SD of the feature (|a| per SD, not centred); two-sided LR test, q = 1.\n"]
    rows = []
    for col, name in FEATURES.items():
        r = part1[col]
        nd = 3 if col.startswith("T_") or col == "asym" else 1
        means = [ct.mean_sd(shown(col, x), nd) for x in r["x"]]
        rows.append((name, " or ".join(cc.SEG_SHORT[s] for s in COMPARE[col]), r["n"], ct.n_pct(r["k"], r["n"]), *means,
                     am.or_ci(r["b"], r["se"]) if "b" in r else "", f"{r['lr']:.2f}" if "lr" in r else "",
                     fmt_p(r.get("p"))))
    L += ct.md_table(["feature", f"{W['sick']} in", "n", f"{W['sick']}, n (%)", "plaque-free, mean (SD)", f"{W['sick']}, mean (SD)",
                      "adjusted OR per SD (95% CI)", "LR", "p"], rows)

    r = part1["angle x a"]
    L += ["## 1b. Angle x signed asymmetry\n",
          f"{W['Sick']} in the pLAD or pLCx vs plaque-free. Base: the six risk factors + angle (per SD) + |a| (per SD, "
          "not centred). Extended: + signed a = ln(D_LCx/D_LAD) (per SD, not centred) + angle x signed a. "
          f"Two-sided LR test, q = 2. A positive interaction: the angle goes with {W['plaque']} more when the "
          "LCx is the wider branch, less when the LAD is.\n"]
    if "lr" in r:
        L += ct.md_table(["term", "OR (95% CI)"], [(t, am.or_ci(b, se)) for t, (b, se) in r["terms"].items()])
        L.append(f"n = {r['n']}, {W['sick']} {ct.n_pct(r['k'], r['n'])}. LR = {r['lr']:.2f}, q = 2, "
                 f"p = {fmt_p(r['p'])}.\n")
    else:
        L.append("Not fitted: fewer than two participants in a group.\n")

    L += ["## 2. Curvature profile shapes, FPCA fitted in each group (all nine segments)\n",
          f"Plaque-free vs {W['sick']} in that segment. Curves residualised on the six risk factors (group kept), each minus its own mean; FPCA per group, K = {FPCA_K}. "
          f"|cos| 1 = same shape. Permutation p over {perm} shuffles of the group labels (small: the shapes differ "
          f"more than by chance). Bands in the figure: {boot} bootstrap samples within each group.\n"]
    for seg, r in part2.items():
        L.append(f"### {cc.SEG_SHORT[seg]} (plaque-free n = {count_of(r['n'][0], sum(r['n']))}, {W['sick']} in the "
                 f"{cc.SEG_SHORT[seg]} n = "
                 f"{count_of(r['n'][1], sum(r['n']))})\n")
        if "V" not in r:
            L.append(f"Not fitted: a group has fewer than {FPCA_MIN} curves (disclosure rule, and more curves than "
                     "components).\n")
            continue
        if min(r["n"]) < cc.GRID_N:
            L.append(f"A group has fewer than {cc.GRID_N} curves, the number of grid points: its eigenfunctions are "
                     "very noisy; read the bands.\n")
        L += ct.md_table(["component", "FVE plaque-free, %", f"FVE {W['sick']}, %", r"\|cos\|", "permutation p",
                          rf"best-matching {W['sick']} component (\|cos\|)"],
                         [(k + 1, f"{100 * r['fve'][0][k]:.1f}", f"{100 * r['fve'][1][k]:.1f}", f"{r['cos'][k]:.2f}",
                           fmt_p(r["p"][k]),
                           f"{r['best'][k] + 1} ({abs(r['V'][0][k] @ r['V'][1][r['best'][k]]):.2f})")
                          for k in range(FPCA_K)])
        L.append(f"First {FPCA_K} components together: mean squared principal cosine {r['span']:.2f}, permutation p "
                 f"{fmt_p(r['p_span'])} (descriptive).\n")

    L += ["## 3. Shape scores on shared components, adjusted (all nine segments)\n",
          f"One FPCA over both groups (the group not used), K = {FPCA_K}. Logistic regression {W['sick']} in the "
          f"segment vs plaque-free ~ the six risk factors + the segment's average curvature (per SD) + the "
          f"{SCORES} (per SD). Two-sided LR test of the {SCORES}, q = {FPCA_K}. Mean score per group "
          "unadjusted, with t 95% CI.\n"]
    for seg, r in part3.items():
        L.append(f"### {cc.SEG_SHORT[seg]} (plaque-free n = {count_of(r['n'][0], sum(r['n']))}, {W['sick']} in the "
                 f"{cc.SEG_SHORT[seg]} n = {count_of(r['n'][1], sum(r['n']))})\n")
        if "lr" not in r:
            L.append(f"Not fitted: a group has fewer than {FPCA_MIN} curves (disclosure rule, and more curves than "
                     "components).\n")
            continue
        L += ct.md_table(["component", "FVE, %", "plaque-free, mean score (95% CI)", f"{W['sick']}, mean score (95% CI)",
                          "adjusted OR per SD (95% CI)"],
                         [(j + 1, f"{100 * r['fve'][j]:.1f}",
                           *(f"{m:.2f} ({lo:.2f} to {hi:.2f})" for _, m, lo, hi in (r["means"][0][j], r["means"][1][j])),
                           am.or_ci(r["b"][j], r["se"][j])) for j in range(FPCA_K)])
        L.append(f"LR = {r['lr']:.2f}, q = {FPCA_K}, p = {fmt_p(r['p'])}.\n")

    r = part1["curv by segment"]
    L += ["## 4. Does the curvature association differ between the segments?\n",
          f"One logistic regression over the comparisons of the segments (a row per participant and segment: "
          f"plaque-free = 0, {W['sick']} in that segment = 1), segment intercepts + the six risk factors + curvature "
          "per SD within segment, one slope per segment; standard errors clustered by participant. Wald test that "
          "all slopes are equal, q = segments - 1. Segments with fewer than MIN_CELL in either group are left out.\n"]
    if "wald" in r:
        L += ct.md_table(["segment", "plaque-free", W["sick"], "OR per SD (95% CI)"],
                         [(cc.SEG_SHORT[s], count(r["n"][s][0]), count(r["n"][s][1]), am.or_ci(*r["by_seg"][s]))
                          for s in r["segs"]])
        L.append(f"Common OR per SD: {am.or_ci(*r['common'])}. Equal slopes: Wald = {r['wald']:.2f}, q = {r['q']}, "
                 f"p = {fmt_p(r['p'])}. {r['n_people']} participants.\n")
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
              **{f"T_{s}": f"curvature, {cc.SEG_SHORT[s]}" for s in CURV_SEGS}}
PLOT_UNITS = {"angle": "degrees", "asym": "$|a|$", **{f"T_{s}": "degrees/mm" for s in CURV_SEGS}}


def plot_segments(part1, folder):
    """Part 4: the curvature OR per SD of each segment with its 95% CI, the common OR and the LR p."""
    import matplotlib.pyplot as plt
    from cgps_stats import count
    cc.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    r = part1["curv by segment"]
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    cc.style(ax)
    ax.axvline(1, color=INK2, lw=0.5, ls=":")
    if "wald" in r:
        segs = r["segs"]
        y = np.arange(len(segs))[::-1]
        b0, s0 = r["common"]
        ax.axvspan(np.exp(b0 - 1.96 * s0), np.exp(b0 + 1.96 * s0), color=INK2, alpha=0.08, lw=0)
        ax.axvline(np.exp(b0), color=INK2, lw=0.8, ls="--")
        for yi, sg in zip(y, segs):
            b, se = r["by_seg"][sg]
            c = cc.group_colours(2)[1]
            ax.errorbar([np.exp(b)], [yi], xerr=[[np.exp(b) - np.exp(b - 1.96 * se)], [np.exp(b + 1.96 * se) - np.exp(b)]],
                        fmt="o", ms=4, color=c, ecolor=c, elinewidth=1.2, capsize=0)
        ax.set_yticks(y, [f"{cc.SEG_SHORT[sg]}  ($n$ = {count(r['n'][sg][0])} / {count(r['n'][sg][1])})" for sg in segs],
                      fontsize=7)
        ax.set_xscale("log")
        lo, hi = ax.get_xlim()
        ax.set_xticks([v for v in (0.25, 0.5, 0.7, 0.85, 1, 1.2, 1.5, 2, 3, 4) if lo <= v <= hi])
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        stat = f"common OR {np.exp(b0):.2f} (dashed, band 95% CI)\nsame OR in every segment: Wald test $p$ {fmt_p_tex(r['p'])} " \
               f"($q$ = {r['q']})"
    else:
        stat = "not fitted"
    ax.set_xlabel("OR per SD of curvature (log scale)", fontsize=8, color=INK2)
    ax.set_title(f"Curvature and {W['plaque']} by segment", fontsize=8.5, color=INK, loc="left", pad=24)
    ax.text(0, 1.02, stat, transform=ax.transAxes, fontsize=6.5, color=INK2, ha="left", va="bottom")
    fig.tight_layout()
    files = save_pdf(fig, folder, "baseline_curvature_segments" + W["suffix"])
    plt.close(fig)
    return files


def plot_features(part1, folder):
    """One panel per feature of part 1: the mean of each group with its t 95% CI (unadjusted; only for a group of
    MIN_CELL values), n under each group, and the adjusted OR per SD and LR p above the panel."""
    import matplotlib.pyplot as plt
    from cgps_stats import count
    cc.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    cols = cc.group_colours(2)
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 6.8))
    place = {"angle": axes[0, 0], "asym": axes[0, 1], "T_plad": axes[1, 0], "T_mlad": axes[1, 1]}
    for col, ax in place.items():
        r = part1[col]
        cc.style(ax)
        segs = " or ".join(cc.SEG_SHORT[s] for s in COMPARE[col])
        for gv, x in enumerate(r["x"]):
            n, m, lo, hi = cc.mean_ci(shown(col, x))
            if n >= MIN_CELL:
                ax.errorbar([gv], [m], yerr=[[m - lo], [hi - m]], fmt="o", ms=4, color=cols[gv], ecolor=cols[gv],
                            elinewidth=1.2, capsize=0)
        ax.set_xticks([0, 1], [f"plaque-free\n$n$ = {count(len(r['x'][0]))}",
                               f"{W['sick']}\n$n$ = {count(len(r['x'][1]))}"], fontsize=6.5)
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylabel(PLOT_UNITS[col], fontsize=7.5, color=INK2)
        ax.set_title(PLOT_NAMES[col], fontsize=8.5, color=INK, loc="left", pad=27)
        stat = f"{W['sick']} in {segs}\nOR {np.exp(r['b']):.2f} ({np.exp(r['b'] - 1.96 * r['se']):.2f}-" \
               f"{np.exp(r['b'] + 1.96 * r['se']):.2f})\n$p$ {fmt_p_tex(r['p'])}" if "b" in r else \
               f"{W['sick']} in {segs}\nnot fitted"
        ax.text(0, 1.02, stat, transform=ax.transAxes, fontsize=6.5, color=INK2, ha="left", va="bottom")
    ax, r = axes[0, 2], part1["angle x a"]
    cc.style(ax)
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
               f"$p$ {fmt_p_tex(r['p'])} ($q$ = 2)"
    else:
        stat = "not fitted"
    ax.text(0, 1.02, stat, transform=ax.transAxes, fontsize=6.5, color=INK2, ha="left", va="bottom")
    ax.set_xticks(range(len(ANGLE_AT)), ["wider\nLAD", "equal", "wider\nLCx"], fontsize=6.5)
    ax.set_xlim(-0.5, len(ANGLE_AT) - 0.5)
    ax.set_ylabel("OR per SD of the angle", fontsize=7.5, color=INK2)
    ax = axes[1, 2]
    cc.style(ax)
    ax.set_title("angle by asymmetry band", fontsize=8.5, color=INK, loc="left", pad=40)
    ax.text(0, 1.02, f"{W['sick']} in pLAD or pLCx\nthirds of signed $a = \\ln(D_{{LCx}}/D_{{LAD}})$\nunadjusted",
            transform=ax.transAxes, fontsize=6.5, color=INK2, ha="left", va="bottom")
    if "bands" in r:
        c1, c2 = r["cuts"]
        names = [f"$a<${c1:.2f}", f"{c1:.2f} to {c2:.2f}", f"$a>${c2:.2f}"]
        for j, cells in enumerate(r["bands"]):
            for gv, off in ((0, -0.12), (1, 0.12)):
                n, m, lo, hi = cc.mean_ci(cells[gv])
                if n >= MIN_CELL:
                    ax.errorbar([j + off], [m], yerr=[[m - lo], [hi - m]], fmt="o", ms=4, color=cols[gv],
                                ecolor=cols[gv], elinewidth=1.2, capsize=0,
                                label=("plaque-free", W["sick"])[gv] if j == 0 else None)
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
    files = save_pdf(fig, folder, "baseline_feature_groups" + W["suffix"])
    plt.close(fig)
    return files


def plot_scores(part3, folder):
    """One figure per artery; per segment the shared eigenfunctions, and each group's mean score per component."""
    return [f for a in ct.ARTERIES for f in plot_scores_artery({s: part3[s] for s in ct.NAMES[a] if s in part3},
                                                               folder, ct.ARTERY_LABEL[a])]


def plot_scores_artery(part3, folder, artery):
    import matplotlib.pyplot as plt
    from cgps_stats import count
    cc.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    cols = cc.group_colours(2)
    fig, axes = plt.subplots(len(part3), 2, figsize=(7.2, 2.7 * len(part3)), squeeze=False,
                             gridspec_kw={"width_ratios": (1.2, 1)})
    t = np.linspace(0, 1, cc.GRID_N)
    for i, (seg, r) in enumerate(part3.items()):
        a, b = axes[i]
        for ax in (a, b):
            cc.style(ax)
        a.set_title(f"{cc.SEG_SHORT[seg]}, shared components", fontsize=8.5, color=INK, loc="left", pad=20)
        b.set_title(f"{cc.SEG_SHORT[seg]}, mean score", fontsize=8.5, color=INK, loc="left", pad=20)
        if "lr" not in r:
            continue
        a.axhline(0, color=INK2, lw=0.4, ls=":")
        for j in range(FPCA_K):
            a.plot(t, r["V"][j], color=COMP_COLOURS[j], lw=1.4, label=f"component {j + 1} ({100 * r['fve'][j]:.0f}%)")
        a.legend(fontsize=6, frameon=False, loc="best", ncol=2, handlelength=1.2, columnspacing=0.8)
        a.set_ylabel("eigenfunction", fontsize=8, color=INK2)
        a.text(0, 1.02, f"$n$ = {count(r['n'][0])} plaque-free / {count(r['n'][1])} {W['sick']}\n"
               f"LR test of the {SCORES}: $p$ {fmt_p_tex(r['p'])}", transform=a.transAxes, fontsize=6.5,
               color=INK2, ha="left", va="bottom")
        b.axhline(0, color=INK2, lw=0.4, ls=":")
        for gv, off in ((0, -0.12), (1, 0.12)):
            for j, (n_, m, lo, hi) in enumerate(r["means"][gv]):
                if n_ >= MIN_CELL:
                    c = COMP_COLOURS[j] if gv == 0 else cc.darken(COMP_COLOURS[j], 0.45)  # the component's colour; darker: plaque
                    b.errorbar([j + off], [m], yerr=[[m - lo], [hi - m]], fmt="o", ms=4, color=c, ecolor=c,
                               elinewidth=1.2, capsize=0)
        b.set_xticks(range(FPCA_K), [f"{j + 1}\nOR {np.exp(r['b'][j]):.2f}" for j in range(FPCA_K)],
                     fontsize=6.5)
        b.set_xlim(-0.5, FPCA_K - 0.5)
        b.set_ylabel("score (SD units)", fontsize=8, color=INK2)
        b.text(0, 1.02, f"left: plaque-free, right (darker): {W['group']}", transform=b.transAxes, fontsize=6.5,
               color=INK2, ha="left", va="bottom")
        if i == len(part3) - 1:
            a.set_xlabel("position along the segment, $t$", fontsize=8.5, color=INK2)
            b.set_xlabel("component", fontsize=8.5, color=INK2)
    fig.text(0.5, 0.01, "Mean score in the colour of its component: plaque-free in that colour, with plaque in a darker "
             "shade.\nOR per SD of each score, adjusted for the six risk factors and the average curvature.",
             fontsize=7, color=INK2, ha="center", va="bottom")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    files = save_pdf(fig, folder, f"baseline_fpca_scores_{artery}" + W["suffix"])
    plt.close(fig)
    return files


def plot(part2, folder):
    """One figure per artery: rows its three segments, columns the components, both groups' eigenfunctions."""
    return [f for a in ct.ARTERIES for f in plot_artery({s: part2[s] for s in ct.NAMES[a] if s in part2},
                                                        folder, ct.ARTERY_LABEL[a])]


def plot_artery(part2, folder, artery):
    import matplotlib.pyplot as plt
    from cgps_stats import count
    cc.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    cols = cc.group_colours(2)
    fig, axes = plt.subplots(len(part2), FPCA_K, figsize=(min(7.2, 1.8 + 1.8 * FPCA_K), 2.3 * len(part2)),
                             sharex=True, squeeze=False)
    t = np.linspace(0, 1, cc.GRID_N)
    for i, (seg, r) in enumerate(part2.items()):
        for k in range(FPCA_K):
            ax = axes[i, k]
            cc.style(ax)
            ax.axhline(0, color=INK2, lw=0.4, ls=":")
            ax.set_title(f"{cc.SEG_SHORT[seg]}, comp. {k + 1}", fontsize=8, color=INK, loc="left", pad=27)
            if "V" not in r:
                continue
            for gv in (0, 1):
                lo, hi = r["bands"][gv][0][k], r["bands"][gv][1][k]
                ax.fill_between(t, lo, hi, color=cols[gv], alpha=0.25, lw=0)
                ax.plot(t, r["V"][gv][k], color=cols[gv], lw=1.4, label=("plaque-free", W["group"])[gv])
            ax.text(0, 1.02, f"$n$ = {count(r['n'][0])} / {count(r['n'][1])}\n"
                    f"FVE {100 * r['fve'][0][k]:.0f}% / {100 * r['fve'][1][k]:.0f}%\n"
                    f"$|\\cos|$ = {r['cos'][k]:.2f}, $p$ {fmt_p_tex(r['p'][k])}", transform=ax.transAxes,
                    fontsize=5.5, color=INK2, ha="left", va="bottom")
            ax.tick_params(labelsize=6.5)
            if i == len(part2) - 1:
                ax.set_xlabel("$t$", fontsize=8, color=INK2)
            if k == 0:
                ax.set_ylabel("eigenfunction", fontsize=8, color=INK2)
    handles, labels = next((ax.get_legend_handles_labels() for ax in axes.flat if ax.lines[1:]), ([], []))
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    files = save_pdf(fig, folder, f"baseline_fpca_shapes_{artery}" + W["suffix"])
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
        F = pd.concat([F, ct.features(todo, workers)], ignore_index=True)
    return F


def merged(D, F):
    F = F.assign(id=F["id"].astype(str)).drop_duplicates("id").set_index("id")
    cols = [c for c in [*FEATURES, *(f"T_{s}" for s in ct.SEGS)] if c in F]
    cols = list(dict.fromkeys(cols))
    return D.join(F[cols], how="inner")


def synthetic(seed=0, n=800, shape_shift=False, score_shift=0.0):
    """(D, grids) with a planted angle effect and either shared or different curvature components per group."""
    rng = np.random.default_rng(seed)
    D = pd.DataFrame({"age": rng.normal(57, 9, n), "sbp": rng.normal(135, 18, n), "tc": rng.normal(5.6, 1, n),
                      "hdl": rng.normal(1.6, 0.4, n), "male": rng.integers(0, 2, n).astype(float),
                      "smoking": (rng.random(n) < 0.15).astype(float)}, index=[str(i) for i in range(n)])
    D["angle"] = rng.normal(80, 20, n)
    D["asym"] = rng.normal(0, 0.2, n)
    for s in ct.SEGS:
        D[f"T_{s}"] = np.abs(rng.normal(0.004, 0.001, n))
    eta = -1.5 + 0.08 * (D["age"] - 57) + 0.5 * D["male"] + np.log(2.0) * (D["angle"] - 80) / 20
    D["group"] = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
    D["clean"] = 1 - D["group"]
    for s in ct.SEGS:
        D[f"obs_{s}"] = D["group"]
    t = np.linspace(0, 1, cc.GRID_N)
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


def check():
    from scipy.stats import kstest

    # groups: plaque-free, obstructive per segment, left out; tracer and risk-factor rules
    from cgps_stats import SEGMENTS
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
    flow, D = groups(bl, {"1", "2", "3", "5", "6", "7"})
    assert list(D.index) == ["1", "2", "7"], D
    assert group_of(D, ct.BIF_SEGS).tolist()[:2] == [0.0, 1.0] and np.isnan(group_of(D, ct.BIF_SEGS)["7"])
    assert group_of(D, ("mlad",))["7"] == 1.0 and np.isnan(group_of(D, ("mlad",))["2"])
    assert flow["plaque, none moderate or worse in the nine segments (in no comparison)"] == 2
    assert flow["plaque-free: no tracer files"] == 1 and flow["obstructive in any of the nine: missing risk factor"] == 1
    flow_any, D_any = groups(bl, {"1", "2", "3", "5", "6", "7"}, 1, "plaque")
    assert list(D_any.index) == ["1", "2", "3", "7"] and group_of(D_any, ("mcx",))["3"] == 1.0, D_any
    assert flow_any["plaque, none minimal or worse in the nine segments (in no comparison)"] == 1

    # part 1: planted OR 2 per SD of the angle recovered; null p values uniform
    D, grids = synthetic()
    r = adjusted_test(D, "angle")
    lo, hi = np.exp(r["b"] - 1.96 * r["se"]), np.exp(r["b"] + 1.96 * r["se"])
    assert lo < 2.0 < hi and r["p"] < 0.001, (lo, hi, r["p"])
    ps = []
    for s in range(200):
        Dn = synthetic(seed=100 + s, n=300)[0]
        ps.append(adjusted_test(Dn, "T_plad")["p"])
    assert kstest(ps, "uniform").pvalue > 0.01, np.mean(np.array(ps) < 0.05)

    # angle x signed a: a planted interaction is recovered; none planted in synthetic(): p not small
    rng = np.random.default_rng(7)
    Di = synthetic(seed=7, n=3000)[0]
    z, az = (Di["angle"] - 80) / 20, Di["asym"] / 0.2
    eta = -1.0 + 0.08 * (Di["age"] - 57) + np.log(1.8) * z * az
    Di["group"] = (rng.random(len(Di)) < 1 / (1 + np.exp(-eta))).astype(float)
    Di["clean"] = 1 - Di["group"]
    for s in ct.SEGS:
        Di[f"obs_{s}"] = Di["group"]
    ri = interaction_test(Di)
    b, se = ri["terms"]["angle x signed a"]
    assert np.exp(b - 1.96 * se) < 1.8 < np.exp(b + 1.96 * se) and ri["p"] < 0.001, (np.exp(b), ri["p"])
    assert interaction_test(synthetic(seed=8)[0])["p"] > 0.01
    ors = [e for _, e, _, _ in ri["angle_at"]]
    assert ors[0] < ors[1] < ors[2] and abs(ors[2] / ors[1] - np.exp(b)) < 1e-9, ors

    # part 3: a planted shift along component 2 is found; none planted: p not small
    Dp, gp = synthetic(seed=3, score_shift=0.6)
    Xp, dp, g_p = seg_rows(Dp, gp, "plad")
    sp = score_test(Xp, g_p, dp)
    assert sp["p"] < 0.001, sp["p"]  # which component carries it depends on the order the FPCA gives
    Xn, dn, g_n = seg_rows(*synthetic(seed=4), "plad")
    assert score_test(Xn, g_n, dn)["p"] > 0.01

    # part 4: opposite curvature slopes in the LAD and RCA are found; one common slope is not rejected
    def seg_sim(slopes, seed, n=1500):
        rng = np.random.default_rng(seed)
        Dh = synthetic(seed=seed, n=n)[0]
        b = rng.normal(0, 0.8, n)  # person effect
        for s in ct.SEGS:
            zt = (Dh[f"T_{s}"] - Dh[f"T_{s}"].mean()) / Dh[f"T_{s}"].std()
            Dh[f"obs_{s}"] = (rng.random(n) < expit(-2.5 + b + slopes[s] * zt)).astype(float)
        Dh["clean"] = (Dh[[f"obs_{s}" for s in ct.SEGS]].sum(axis=1) == 0).astype(float)
        return Dh
    het = curvature_by_segment(seg_sim({s: (0.7 if s in ct.NAMES["LAD"] else -0.7 if s in ct.NAMES["RCA"] else 0.0)
                                         for s in ct.SEGS}, 21))
    assert het["p"] < 0.001 and np.exp(het["by_seg"]["plad"][0]) > 1 > np.exp(het["by_seg"]["prca"][0]), het["p"]
    hom = curvature_by_segment(seg_sim({s: 0.5 for s in ct.SEGS}, 22))
    assert hom["p"] > 0.01 and np.exp(hom["common"][0]) > 1.3, (hom["p"], np.exp(hom["common"][0]))

    # residualising removes a planted risk-factor effect on the curves, keeps the group effect
    X, ids = grids[("LAD", 0)]
    g = D["group"].to_numpy(float)
    R = risk_matrix(D)
    Xg = X + 0.05 * g[:, None]
    Xr = residualise(Xg, g, R)
    coef = np.linalg.lstsq(np.column_stack([np.ones(len(g)), g, R]), Xr, rcond=None)[0]
    assert np.abs(coef[2:]).max() < 1e-10 and np.allclose(coef[1], 0.05, atol=0.01)

    # sign alignment
    V = np.eye(3, cc.GRID_N)
    assert np.allclose(align(-V, V), V)

    # shared shapes: |cos| near 1, p not small; component 1 replaced in the obstructive group: |cos| low, p small
    same = perm_test(X, g, R, 199)
    assert same["cos"][0] > 0.9 and same["p"][0] > 0.01, (same["cos"], same["p"])
    Ds, gs = synthetic(shape_shift=True)
    Xs = gs[("LAD", 0)][0]
    diff = perm_test(Xs, Ds["group"].to_numpy(float), risk_matrix(Ds), 199)
    assert diff["cos"][0] < 0.5 and diff["p"][0] < 0.05, (diff["cos"], diff["p"])

    # end to end on the synthetic rows for both definitions, figures in a temporary folder
    flow = Counter({"BL participants": len(Ds)})
    part1, part2, part3 = analyse(Ds, gs, 99, 50)
    with tempfile.TemporaryDirectory() as tmp:
        for kind in KINDS:
            use(kind)
            text = report(flow, Ds, part1, part2, part3, 99, 50)
            files = plot(part2, tmp) + plot_features(part1, tmp) + plot_scores(part3, tmp) + plot_segments(part1, tmp)
            assert all(f.exists() for f in files) and all(f.stem.endswith(W["suffix"]) for f in files)
        assert len(list(Path(tmp).glob("*.pdf"))) == 2 * (2 + 2 * len(ct.ARTERIES))
        use("obstructive")
    print(text)
    print("\nall checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--perm", type=int, default=2000, help="permutations of the group labels")
    ap.add_argument("--boot", type=int, default=500, help="bootstrap samples for the bands")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "baseline_plaque_geometry.md"))
    ap.add_argument("--rows", default=None, help="folder for the feature rows, profiles and figure")
    ap.add_argument("--ct-rows", default=None, help="folder of the saved cohort_tables feature rows")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants (1: no pool)")
    ap.add_argument("--from-rows", action="store_true", help="reuse the feature rows and profiles of an earlier run")
    args = ap.parse_args()
    if args.check:
        check()
        return
    import tracer_io
    from cgps_stats import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "baseline_plaque_geometry")
    bl, _ = ct.load_sheets()
    have = tracer_io.tracer_ids()
    runs = {kind: groups(bl, have, k["min_rank"], k["sick"]) for kind, k in KINDS.items()}
    D = pd.concat([d for _, d in runs.values()])
    D = D[~D.index.duplicated()]  # everyone in either run; their features are computed once
    if args.from_rows:
        F = pd.read_csv(rows / "baseline_features.csv", dtype={"id": str})
        prof = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
        meta = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    else:
        F = feature_rows(D, args.ct_rows or Path(OUT_DIR) / "cohort_tables", args.workers, args.limit)
        prof, meta = fo.collect(sorted(F["id"].astype(str), key=int), args.workers)
        rows.mkdir(parents=True, exist_ok=True)
        F.to_csv(rows / "baseline_features.csv", index=False)
        prof.to_csv(rows / "profiles.csv", index=False)
        meta.to_csv(rows / "boundaries.csv", index=False)
    grids = fo.seg_grids(fo.by_artery(prof, meta), 0.0)
    for kind, (flow, Dk) in runs.items():
        use(kind)
        Dk = merged(Dk, F)
        part1, part2, part3 = analyse(Dk, grids, args.perm, args.boot)
        text = report(flow, Dk, part1, part2, part3, args.perm, args.boot)
        out = Path(args.out)
        out = out.with_name(out.stem + W["suffix"] + out.suffix)
        out.write_text(text, encoding="utf-8")
        files = plot(part2, rows) + plot_features(part1, rows) + plot_scores(part3, rows) + plot_segments(part1, rows)
        print(text)
        print(f"written to {out}; rows and figures in {rows} ({', '.join(f.name for f in files)})")


if __name__ == "__main__":
    main()
