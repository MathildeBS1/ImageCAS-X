"""Association with Incident Obstructive Coronary Plaque (sec:method-test), Added Predictive Value (sec:method-added-value) and Appendix app:secondary.

    python CGPS_data/thesis_final/s06_association_prediction.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/s06_association_prediction.py --check               # every check of this section, no data

Commands (each was a script of its own until 2026-12-06; its docstring is DOC_<COMMAND> below):
  models                 The two association models of Methods §Statistical Analysis (04_statistical_model.tex), with their

Shared functions are in helpers.py.
"""


import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import check_grad, minimize
from scipy.special import expit, logsumexp
from scipy.stats import chi2, norm

import helpers


# ====================================================================================================
# models: was CGPS_data/thesis_final/association_models.py
# ====================================================================================================

DOC_MODELS = """The two association models of Methods §Statistical Analysis (04_statistical_model.tex), with their
likelihood ratio tests, odds ratios and the secondary analyses (sec:method-sensitivity).

    python CGPS_data/thesis_final/s06_association_prediction.py models [--rows DIR] [--out MD] [--nodes 30] [--by artery|segment]
                                                        [--folds 10] [--repeats 50] [--profiles DIR]
                                                        [--rows-plaque DIR] [--profiles-plaque DIR]
    python CGPS_data/thesis_final/s06_association_prediction.py models --check   # simulated data, needs no data

Written 2026-11-30 (user, plan tidy-questing-pelican) to the decided design of the root CLAUDE.md. Running it on the
real rows relates the features to the outcome; the models, tests and significance level must be fixed first.

Rows: helpers.cohort and helpers.models on the saved feature rows (cohort_tables --rows), so the
participants are exactly those of Results §Study Cohort: complete cases in both models. A follow-up time of zero or
less is left out (log follow-up), counted in the report.

Outcome: incident obstructive plaque, moderate or worse in the FU visual read (user, 2026-12-04; was minimal or
worse), as built by helpers.cohort. The mild-or-worse sensitivity analysis was removed the same day.

Shared covariates: age, systolic blood pressure, total and HDL cholesterol (each divided by its SD after centring,
over the participants of the model), sex and current smoking (0/1), and log follow-up years with an estimated
coefficient (the exposure). Logit link in both models.

  Bifurcation model (GLM, one row per participant, outcome bif_y: proximal LAD or LCx moderate or worse)
    base      intercept + 6 risk factors + log follow-up                                     8 coefficients
    extended  + angle (centred, per SD) + |a| / SD(|a|) (not centred, zero = equal diameters)  10    LR test q = 2
  Bifurcation interaction model (main model since 2026-12-07, user: "include the signed angle times asymmetry as a
  second main bifurcation model"; was the secondary angle x signed a of Appendix app:secondary)
    signed    the extended bifurcation model + a / SD(a) (not centred) + angle x that term   12    LR test q = 2
              against the extended bifurcation model; added predictive value against the base model
  LM length model (exploratory, 2026-12-07, user; added after the corrected outcome arrived, not prespecified; code
  only, thesis placement open). GLM, one row per participant, outcome lm_y: LM segment moderate or worse at FU
    base      as the bifurcation base                                                        8 coefficients
    extended  + LM length per SD (helpers.lm_length: arc length from the left ostium to O)   9     LR test q = 1
              OR per SD with 95% CI; no added predictive value. Needs feature rows with L_LM (rerun s04 cohort).
  Bifurcation GLMM (secondary, 2026-12-07, user: "make a secondary bifurcation model where D1 bifurcation is in as
  well", a GLMM with one row per bifurcation; added after the corrected outcome arrived, not prespecified). Two rows
  per participant, the LM and the D1 bifurcation (helpers.d1_features: the first d1-labelled branch of the LAD, its
  angle and ln(D_D1 / D_LAD beyond D1) by the LM functions), person random intercept. Outcome of a row: a daughter of
  that bifurcation moderate or worse (LM: bif_y, pLAD or pLCx; D1: d1_y, mLAD or D1). A row is kept when its angle,
  |a| and outcome are known; risk factors complete and follow-up > 0.
    base      2 bifurcation intercepts + 6 risk factors + log follow-up                     9 coefficients
    extended  + angle (centred, per SD within bifurcation) + |a| / SD(|a|) within bifurcation   11   LR test q = 2
              ORs per SD with Wald 95% CI and Wald p; no added predictive value.
  Curvature model (GLMM, nine segment rows per participant, person random intercept b ~ N(0, s^2))
    base      9 segment intercepts + 6 risk factors + log follow-up                          16 coefficients
    extended  + curvature T (centred and divided by its SD within each segment)              17    LR test q = 1
Fitted by maximum likelihood: the GLM by Newton steps, the GLMM by Gauss-Hermite quadrature over b (30 nodes) with an
analytic gradient (L-BFGS-B); the extended curvature model is refitted with twice the nodes as a check. Odds ratios
with Wald 95% intervals (standard errors from the Hessian). The angle and |a| also get a Wald p each, secondary to the
joint LR test and not prespecified tests, as the profile scores do (user, 2026-12-07); so do signed a and angle x
signed a in the interaction model. No segment length term (user, 2026-12-04: the landmark
segment boundaries may not match those of the visual read, so the length would carry that mismatch).

Further analyses, in the order of the Appendix table (tab:app-secondary). A main model with fewer than MIN_CELL
events or non-events is not fitted, and neither are its further analyses.
  curvature x artery  the extended curvature model with one curvature slope per artery (19 coefficients; three ORs,
                      no test). --by segment gives one slope per segment instead (25 coefficients; supervisor
                      question of 2026-11-30, root CLAUDE.md).
  Mundlak split       the person's mean of the within-segment standardised curvatures (over the segments in the
                      model) and each segment's deviation from it replace the single curvature term (18; two ORs,
                      between and within person, no test).

Curvature profile models (Methods sec:method-fpca; added 2026-12-06, user: "make code that both test the components
together and for each individual"; plan elegant-napping-eich). With --profiles (profile_grids.csv of s05 profiles),
one logistic GLM each for the pLAD, mLAD, dLAD, pRCA, mRCA and dRCA (dLAD and RCA added 2026-12-07, user), on the curvature-model rows of that segment with a curve:
    FPCA      helpers.fpca: each curve shifted down by its own mean, mean curve mu(t), K = helpers.K = 3 components
              (user, 2026-12-06), eigenvectors positive at t = 0, scores divided by sqrt(lambda) (per SD)
    base      intercept + 6 risk factors + log follow-up + the segment's average curvature T (per SD)   9 coefficients
    extended  + the K scores                                                                    9 + K   LR test q = K
  Per score the OR per SD with Wald 95% CI and Wald p (secondary to the joint LR test, not a prespecified test).
  beta(t) = sum_k psi_k phi_k(t) / sqrt(lambda_k) on the grid, scaled so that sum_j (x - mu)(t_j) beta(t_j) dt equals
  the score terms (dt = 1/50); its SE from the covariance of the psi_k with the eigenfunctions held fixed, and a band
  beta +- sqrt(chi2_{K,0.95}) SE that holds at all t together (app:fpca-model). Figure profile_beta_<seg>.pdf: the K
  modes mu(t) +- 2 sqrt(lambda_k) phi_k(t) and beta(t) with its band. Stability of each component
  (helpers.fpca_stability, app:fpca-model): FPCA repeated on 200 bootstrap samples of the curves, median over the
  samples of the largest |cos| between the component and the first 2K components of the sample; stable when >= 0.9.
  Reported only; no rule changes K (the Methods \\clarify on an unstable component is open). Cross-validation
  (profile_cv, 2026-12-07, user): per participant as for the bifurcation model, same folds, repeats and measures; the
  standardisation and the FPCA (mean curve, K components, score SDs) refitted in each training fold with K fixed, the
  held-out curves scored on the training components (helpers.fpca_score).

Model checks of the extended main models and the interaction model (added 2026-11-30, user: assumptions of the
covariates), reported, never used to change a model:
  linearity           each continuous covariate in turn gets the nonlinear term of a restricted cubic spline with
                      three knots at its 10th, 50th and 90th percentiles over the model's rows; LR test against the
                      extended model, q = 1. Covariates: the four continuous risk factors, log follow-up, and the
                      angle and |a| (bifurcation; the interaction model also signed a) or curvature (curvature).
  collinearity        variance inflation factor of every non-intercept column of the extended design, 1 / (1 - R^2)
                      of its least-squares fit on all other columns (segment intercepts included).

Added predictive value (Methods sec:method-added-value; added 2026-11-30, user: "update the code"), estimates only:
  10-fold cross-validation split by participant (--folds), stratified on the participant outcome (bif_y, or obstructive
  plaque in any of the nine segments), repeated 50 times with seeds 0..49 (--repeats; 0 skips it). Standardisation and
  fits on the training folds only; the same folds for base and extended, and the interaction model compared with
  the same base model as the bifurcation model (2026-12-07, user). Held-out risk: bifurcation expit(eta);
  curvature expit(eta + b) averaged over b ~ N(0, s^2) (40 nodes). Measures on the held-out risks of all folds
  together: C (bifurcation: all pairs of participants; curvature: pooled over the pairs of the same segment in two
  participants), calibration slope (logistic regression of y on logit risk) and intercept (logit risk as offset),
  Brier score (curvature: over all segment rows). Reported as the mean over repeats, for base, extended and
  extended - base. Dropped 2026-12-01 (user, for simplicity): the C of each of the nine segments, the 2.5th and
  97.5th percentiles over repeats (fold-split variation, readable as a CI) and back-to-back risk histograms.

Secondary cohort (sec:method-secondary; added 2026-12-07, user: "make run_all so that it also gives the models
association and cross-validation. for both the plaque free cohort and the secondary"). With --rows-plaque (the rows of
s04 cohort --cohort plaque) and --profiles-plaque (s05 profiles --cohort plaque), everything above is run a second
time, unchanged, in the participants with plaque at baseline and no segment moderate or worse (helpers.cohort
which="plaque"): same outcome, covariates, tests and cross-validation. Standardisation and FPCA on the secondary
cohort's own rows (user, 2026-12-07); the study-cohort reference proposed in Methods 07 is not used. The report then
opens with a table of the geometry ORs per SD (extended models) and the LR tests in both cohorts side by side,
followed by the full report of each cohort; the profile figures of the secondary cohort end in _plaque. Written as a
skeleton while the FU outcome is mislabelled (2026-12-06): the numbers are not results.

Per profile model the report also gives (2026-12-07, user: every number the thesis still had as a placeholder) the
segment rows left out for want of a curve, by reason, with the share who developed obstructive plaque among kept and
left out (profile_missing, tab:results-missing), and where the band of beta(t) excludes zero (band_line). Brier
scores with four decimals.

Exploratory variants (2026-12-07, user: "try one with using the best possible prevent score instead of the 6 risk
factors while keeping the outcome obstructive plaque and try one where we keep the 6 risk scores but have the outcome
be mild or worse"; not prespecified, run after the corrected outcome arrived):
  --adjust prevent    the six risk factors are replaced by one term, the logit of the 10-year PREVENT ASCVD risk
                      (helpers.PREVENT; per SD); log follow-up stays. Complete cases on PREVENT and follow-up, so the
                      rows differ from the main run. PREVENT ASCVD rather than total CVD: it leaves out heart failure.
  --outcome mild      every outcome (bif_y, y_<seg>, lm_y) is mild or worse at FU instead of moderate or worse.
  --outcome any       every outcome is minimal or worse at FU (2026-12-09, user: "try all curvature and beta for the
                      curvature model with the any and mild or worse"). In the plaque-free cohort this is any plaque
                      at follow-up; in the plaque cohort a segment with plaque at baseline already counts, so read its
                      any-plaque results with care.
Each variant writes its own report and figures (association_models_<variant>.md, profile_beta_<seg>_<variant>.pdf).

Writes association_models.md in results/: aggregates only, counts 1-4 shown as <5 (cgps_stats).
"""


CONTINUOUS = ("age", "sbp", "tc", "hdl")


RISK_NAMES = ("age", "systolic blood pressure", "total cholesterol", "HDL cholesterol", "male", "current smoking")


ARTERY_OF = {s: helpers.ARTERY_LABEL[a] for a in helpers.ARTERIES for s in helpers.NAMES[a]}


LOG_SIGMA_BOUNDS = (-8.0, 3.0)


ADJUST = "risk"  # --adjust: "risk" (the six risk factors) or "prevent" (logit PREVENT ASCVD 10 y)


OUTCOMES = {"obstructive": (helpers.MODERATE, "moderate or worse"), "mild": (helpers.MILD, "mild or worse"),
            "any": (1, "minimal or worse")}


OUTCOME = "obstructive"  # --outcome


PREVENT_NAME = "PREVENT ASCVD 10 y, logit (per SD)"


def prevent_logit(r):
    """Logit of the PREVENT risk; read as a percentage when any value exceeds 1."""
    r = r.astype(float)
    r = r / 100 if r.max() > 1 else r
    r = r.clip(1e-4, 1 - 1e-4)
    return np.log(r / (1 - r))


# ---------------------------------------------------------------- design

def risk_columns(P, ref=None):
    """The six risk factors and log follow-up for the participants P (one row each), standardised over the
    participants ref (default P; the training folds in cross-validation)."""
    ref = P if ref is None else ref
    if ADJUST == "prevent":
        z, zr = prevent_logit(P["prevent"]), prevent_logit(ref["prevent"])
        return pd.DataFrame({PREVENT_NAME: (z - zr.mean()) / zr.std(), "log follow-up": np.log(P["years"])},
                            index=P.index)
    cols = {f"{nm} (per SD)": (P[c] - ref[c].mean()) / ref[c].std() for c, nm in zip(CONTINUOUS, RISK_NAMES)}
    cols["male"], cols["current smoking"] = P["male"].astype(float), P["smoking"].astype(float)
    cols["log follow-up"] = np.log(P["years"])
    return pd.DataFrame(cols, index=P.index)


def bif_design(B, model, ref=None):
    """(X, names) of the bifurcation model: 'base', 'extended' or 'signed' (angle x signed a). Standardised over
    the participants ref (default B)."""
    ref = B if ref is None else ref
    R = risk_columns(B, ref)
    X = pd.concat([pd.Series(1.0, index=B.index, name="intercept"), R], axis=1)
    if model in ("extended", "signed"):
        angle = (B["angle"] - ref["angle"].mean()) / ref["angle"].std()
        X["angle (per SD)"] = angle
        X["|a| (per SD)"] = B["asym"].abs() / ref["asym"].abs().std()
    if model == "signed":
        a = B["asym"] / ref["asym"].std()
        X["signed a (per SD)"] = a
        X["angle x signed a"] = angle * a
    return X.to_numpy(float), list(X.columns)


def lm_design(L, model, ref=None):
    """(X, names) of the LM length model (exploratory, 2026-12-07, user; not prespecified): 'base' as the bifurcation
    base, 'extended' adds the LM length per SD."""
    ref = L if ref is None else ref
    X = pd.concat([pd.Series(1.0, index=L.index, name="intercept"), risk_columns(L, ref)], axis=1)
    if model == "extended":
        X["LM length (per SD)"] = (L["L_LM"] - ref["L_LM"].mean()) / ref["L_LM"].std()
    return X.to_numpy(float), list(X.columns)


def lm_rows(P):
    """Participants of the LM length model: analysed, LM length and LM outcome known, risk factors complete,
    follow-up > 0."""
    A = P[P["status"] == "analysed"]
    return A[A["L_LM"].notna() & A["lm_y"].notna() & A["risk_ok"].astype(bool) & (A["years"] > 0)]


BIFS = {"LM": ("angle", "asym", "bif_y"), "D1": ("angle_d1", "asym_d1", "d1_y")}  # bifurcation GLMM rows


def bif2_rows(P):
    """Rows of the bifurcation GLMM, sorted by participant: id, bif (LM or D1), angle, a (signed ln diameter ratio),
    y; a row where its angle, a or outcome is missing is left out. Analysed, risk factors complete, follow-up > 0."""
    A = P[(P["status"] == "analysed") & P["risk_ok"].astype(bool) & (P["years"] > 0)]
    parts = []
    for b, (ang, asym, y) in BIFS.items():
        if ang not in A or asym not in A:
            continue
        R = pd.DataFrame({"id": A.index.astype(str), "bif": b, "angle": A[ang].to_numpy(float),
                          "a": A[asym].to_numpy(float), "y": A[y].to_numpy(float)})
        parts.append(R[R[["angle", "a", "y"]].notna().all(axis=1)])
    R = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["id", "bif", "angle", "a", "y"])
    R["order"] = R["bif"].map({b: i for i, b in enumerate(BIFS)})
    return R.sort_values(["id", "order"], kind="stable").drop(columns="order").reset_index(drop=True)


def bif2_design(R, P, model, ref=None):
    """(X, names) of the bifurcation GLMM: 'base' (bifurcation intercepts, risk factors, log follow-up) or 'extended'
    (+ angle, centred and divided by its SD within each bifurcation, + |a| divided by its SD within each bifurcation,
    not centred)."""
    ref = R if ref is None else ref
    bifs = [b for b in BIFS if b in set(ref["bif"])]
    X = pd.DataFrame({f"intercept {b}": (R["bif"] == b).astype(float) for b in bifs}, index=R.index)
    Rk = risk_columns(P.loc[R["id"].unique()], P.loc[ref["id"].unique()]).loc[R["id"]]
    Rk.index = R.index
    X = pd.concat([X, Rk], axis=1)
    if model == "extended":
        g = ref.groupby("bif")
        X["angle (per SD)"] = (R["angle"] - R["bif"].map(g["angle"].mean())) / R["bif"].map(g["angle"].std())
        X["|a| (per SD)"] = R["a"].abs() / R["bif"].map(ref["a"].abs().groupby(ref["bif"]).std())
    return X.to_numpy(float), list(X.columns)


def curv_design(C, P, model, ref=None):
    """(X, names) of the curvature model on the segment rows C (sorted by participant): 'base', 'extended',
    'artery', 'segment' or 'mundlak'. Standardised over the segment rows ref (default C) and their participants."""
    ref = C if ref is None else ref
    segs = [s for s in helpers.SEGS if s in set(ref["seg"])]
    X = pd.DataFrame({f"intercept {s}": (C["seg"] == s).astype(float) for s in segs}, index=C.index)
    people = P.loc[C["id"].unique()]
    R = risk_columns(people, P.loc[ref["id"].unique()]).loc[C["id"]]
    R.index = C.index
    X = pd.concat([X, R], axis=1)
    if model == "base":
        return X.to_numpy(float), list(X.columns)
    g = ref.groupby("seg")["T"]
    z = (C["T"] - C["seg"].map(g.mean())) / C["seg"].map(g.std())
    if model == "extended":
        X["curvature (per SD)"] = z
    elif model == "artery":
        for a in ("LAD", "LCx", "RCA"):
            X[f"curvature {a} (per SD)"] = z * (C["seg"].map(ARTERY_OF) == a)
    elif model == "segment":
        for s in segs:
            X[f"curvature {s} (per SD)"] = z * (C["seg"] == s)
    elif model == "mundlak":
        m = z.groupby(C["id"]).transform("mean")
        X["curvature, person mean (per SD)"] = m
        X["curvature, deviation from person mean (per SD)"] = z - m
    else:
        raise ValueError(model)
    return X.to_numpy(float), list(X.columns)


def starts_of(ids):
    """First row of each participant in rows sorted by participant (for np.add.reduceat)."""
    ids = np.asarray(ids)
    return np.r_[0, np.flatnonzero(ids[1:] != ids[:-1]) + 1]


def _nll(theta, X, y, starts, row_person, x, logw):
    """Negative marginal log-likelihood of the logit GLMM and its gradient in (beta, log s)."""
    beta, ls = theta[:-1], theta[-1]
    u = np.sqrt(2.0) * np.exp(ls) * x                          # (K,) values of b at the nodes
    eta = (X @ beta)[:, None] + u[None]                         # (n, K)
    lij = y[:, None] * eta - np.logaddexp(0, eta)               # log P(y | b)
    a = np.add.reduceat(lij, starts, axis=0) + logw[None]       # (m, K) participant log-lik per node
    lse = logsumexp(a, axis=1)
    r = np.exp(a - lse[:, None])[row_person]                    # posterior node weights, per row
    rg = r * (y[:, None] - expit(eta))                          # times d log P(y | b) / d eta
    grad = np.r_[X.T @ rg.sum(1), (rg * u[None]).sum()]
    return -lse.sum(), -grad


def fit_glmm(X, y, ids, nodes=30, theta0=None, se=True):
    starts = starts_of(ids)
    row_person = np.repeat(np.arange(len(starts)), np.diff(np.r_[starts, len(ids)]))
    x, w = np.polynomial.hermite.hermgauss(nodes)
    args = (X, y, starts, row_person, x, np.log(w / np.sqrt(np.pi)))
    if theta0 is None:  # start from the model without the random intercept
        theta0 = np.r_[helpers.fit_glm(X, y, tol=1e-6)["beta"], np.log(0.5)]
    bounds = [(None, None)] * X.shape[1] + [LOG_SIGMA_BOUNDS]
    r = minimize(_nll, theta0, args=args, jac=True, method="L-BFGS-B", bounds=bounds,
                 options={"maxiter": 10000, "maxfun": 20000, "ftol": 1e-13, "gtol": 1e-7})
    fit = {"theta": r.x, "beta": r.x[:-1], "sigma": float(np.exp(r.x[-1])), "ll": -float(r.fun),
           "ok": bool(r.success), "msg": str(r.message), "args": args}
    if se:
        fit["se_theta"] = wald_se(fit)
        fit["se"] = fit["se_theta"][:-1]
    return fit


def wald_se(fit, h=1e-5):
    """Standard errors of (beta, log s) from a central-difference Hessian of the analytic gradient."""
    th, k = fit["theta"], len(fit["theta"])
    H = np.zeros((k, k))
    for i in range(k):
        e = np.zeros(k)
        e[i] = h
        H[:, i] = (_nll(th + e, *fit["args"])[1] - _nll(th - e, *fit["args"])[1]) / (2 * h)
    H = (H + H.T) / 2
    return np.sqrt(np.clip(np.diag(np.linalg.pinv(H)), 0, None))


# ---------------------------------------------------------------- model checks

LINEARITY = {"bifurcation": ("age (per SD)", "systolic blood pressure (per SD)", "total cholesterol (per SD)",
                             "HDL cholesterol (per SD)", "log follow-up", "angle (per SD)", "|a| (per SD)"),
             "signed": ("age (per SD)", "systolic blood pressure (per SD)", "total cholesterol (per SD)",
                        "HDL cholesterol (per SD)", "log follow-up", "angle (per SD)", "|a| (per SD)",
                        "signed a (per SD)"),
             "curvature": ("age (per SD)", "systolic blood pressure (per SD)", "total cholesterol (per SD)",
                           "HDL cholesterol (per SD)", "log follow-up", "curvature (per SD)")}


def rcs_term(x, q=(10, 50, 90)):
    """Nonlinear term of a restricted cubic spline with three knots at the percentiles q of x (Harrell's form,
    divided by (t3 - t1)^2 so it is on the scale of x). None when two knots coincide."""
    t1, t2, t3 = np.percentile(x, q)
    if not t1 < t2 < t3:
        return None
    p = lambda u: np.clip(u, 0, None) ** 3
    return (p(x - t1) - p(x - t2) * (t3 - t1) / (t3 - t2) + p(x - t3) * (t2 - t1) / (t3 - t2)) / (t3 - t1) ** 2


def vif(X, names):
    """Variance inflation factor of every non-intercept column: 1 / (1 - R^2) of its fit on the other columns."""
    out = {}
    for k, nm in enumerate(names):
        if nm.startswith("intercept"):
            continue
        others = np.delete(X, k, axis=1)
        r = X[:, k] - others @ np.linalg.lstsq(others, X[:, k], rcond=None)[0]
        out[nm] = float(np.sum((X[:, k] - X[:, k].mean()) ** 2) / np.sum(r ** 2))
    return out


def model_checks(fit, y, ids=None, nodes=30, kind=None):
    """Spline LR test (q = 1) per continuous covariate and the VIFs of the extended main model `fit` (kind: the key of
    LINEARITY; default curvature with ids, else bifurcation)."""
    X, names = fit["X"], fit["names"]
    kind = kind or ("curvature" if ids is not None else "bifurcation")
    lin = {}
    for nm in [n for n in LINEARITY[kind] if n in names] + [n for n in names if n == PREVENT_NAME]:
        h = rcs_term(X[:, names.index(nm)])
        if h is None:
            lin[nm] = None
            continue
        Xs = np.column_stack([X, h])
        f1 = fit_glmm(Xs, y, ids, nodes, theta0=np.r_[fit["beta"], 0.0, fit["theta"][-1]]) if ids is not None \
            else helpers.fit_glm(Xs, y)
        lin[nm] = (*helpers.lr_test(fit, f1, 1), f1["ok"])
    return {"linearity": lin, "vif": vif(X, names)}


# ---------------------------------------------------------------- analysis

def enough(y):
    from helpers import MIN_CELL
    return min(y.sum(), len(y) - y.sum()) >= MIN_CELL


def analysis_rows(P, S):
    """(curvature rows sorted by participant, bifurcation participants, follow-up <= 0 left out per model)."""
    curv, bif = helpers.models(P, S)
    yrs = P["years"]
    bad_c, bad_b = curv["id"].map(yrs) <= 0, bif["years"] <= 0
    left = {"curvature": int(curv.loc[bad_c, "id"].nunique()), "bifurcation": int(bad_b.sum())}
    curv = curv[~bad_c].sort_values(["id", "seg"], key=lambda c: c.map({s: i for i, s in enumerate(helpers.SEGS)})
                                    if c.name == "seg" else c, kind="stable").reset_index(drop=True)
    return curv, bif[~bad_b], left


def fit_bif(B, outcome, model):
    X, names = bif_design(B, model)
    return helpers.fit_glm(X, B[outcome].to_numpy(float)) | {"names": names, "X": X}


def fit_lm(L, model):
    X, names = lm_design(L, model)
    return helpers.fit_glm(X, L["lm_y"].to_numpy(float)) | {"names": names, "X": X}


def fit_curv(C, P, outcome, model, nodes):
    X, names = curv_design(C, P, model)
    return fit_glmm(X, C[outcome].to_numpy(float), C["id"].to_numpy(), nodes) | {"names": names, "X": X}


def run_models(P, S, nodes=30, by="artery", G=None):
    """Every fit of the Methods, as a dict of results (no text). G: the curves of s05 profiles (None skips the
    curvature profile models)."""
    C, B, left = analysis_rows(P, S)
    out = {"left": left, "n": {}, "fits": {}, "tests": {}, "checks": {}}
    for tag, yc, yb in (("main", "y", "bif_y"),):
        out["n"][tag] = {"bifurcation": (len(B), int(B[yb].sum())),
                         "curvature": (int(C["id"].nunique()), len(C), int(C[yc].sum()),
                                       int(C.groupby("id")[yc].max().sum()))}
        if enough(B[yb].to_numpy()):
            f = {m: fit_bif(B, yb, m) for m in ("base", "extended")}
            out["fits"][f"{tag} bifurcation"] = f
            out["tests"][f"{tag} bifurcation"] = (*helpers.lr_test(f["base"], f["extended"], 2), 2)
        if enough(C[yc].to_numpy()):
            f = {m: fit_curv(C, P, yc, m, nodes) for m in ("base", "extended")}
            out["fits"][f"{tag} curvature"] = f
            out["tests"][f"{tag} curvature"] = (*helpers.lr_test(f["base"], f["extended"], 1), 1)
    if "main curvature" in out["fits"]:
        ext = out["fits"]["main curvature"]["extended"]
        f2 = fit_glmm(ext["X"], C["y"].to_numpy(float), C["id"].to_numpy(), 2 * nodes, theta0=ext["theta"])
        out["checks"]["nodes"] = (nodes, 2 * nodes, float(np.abs(f2["beta"] - ext["beta"]).max()),
                                  abs(f2["sigma"] - ext["sigma"]), abs(f2["ll"] - ext["ll"]))
        out["fits"]["curvature x artery"] = {by: fit_curv(C, P, "y", by, nodes)}
        out["fits"]["Mundlak split"] = {"mundlak": fit_curv(C, P, "y", "mundlak", nodes)}
    if "main curvature" in out["fits"]:
        out["checks"]["curvature"] = model_checks(out["fits"]["main curvature"]["extended"], C["y"].to_numpy(float),
                                                  C["id"].to_numpy(), nodes)
    if "main bifurcation" in out["fits"]:
        f = out["fits"]["main bifurcation"]
        out["checks"]["bifurcation"] = model_checks(f["extended"], B["bif_y"].to_numpy(float))
        f["signed"] = fit_bif(B, "bif_y", "signed")
        out["tests"]["main bifurcation interaction"] = (*helpers.lr_test(f["extended"], f["signed"], 2), 2)
        out["checks"]["signed"] = model_checks(f["signed"], B["bif_y"].to_numpy(float), kind="signed")
    R2 = bif2_rows(P)
    out["n"]["bifurcation GLMM"] = {b: (int((R2["bif"] == b).sum()), int(R2.loc[R2["bif"] == b, "y"].sum()))
                                    for b in BIFS} | {"participants": int(R2["id"].nunique())}
    if enough(R2["y"].to_numpy()) and R2["bif"].nunique() == len(BIFS):
        y2, ids2 = R2["y"].to_numpy(float), R2["id"].to_numpy()
        f = {}
        for m in ("base", "extended"):
            X, names = bif2_design(R2, P, m)
            f[m] = fit_glmm(X, y2, ids2, nodes) | {"names": names, "X": X}
        out["fits"]["bifurcation GLMM"] = f
        out["tests"]["bifurcation GLMM (LM + D1)"] = (*helpers.lr_test(f["base"], f["extended"], 2), 2)
    L = lm_rows(P)
    out["n"]["LM length"] = (len(L), int(L["lm_y"].sum()))
    if enough(L["lm_y"].to_numpy()):
        f = {m: fit_lm(L, m) for m in ("base", "extended")}
        out["fits"]["LM length"] = f
        out["tests"]["LM length (exploratory)"] = (*helpers.lr_test(f["base"], f["extended"], 1), 1)
    if G is not None:
        out["profile"] = {}
        for seg in PROFILE_SEGS:
            R, X = profile_rows(C, G, seg)
            out["profile"][seg] = res = profile_fit(P, R, X) if len(R) else {"n": (0, 0)}
            res["missing"] = profile_missing(S, P, G, seg)
            if "test" in res:
                out["tests"][f"profile {seg}"] = res["test"]
    return out


# ---------------------------------------------------------------- curvature profile models (sec:method-fpca)

PROFILE_SEGS = ("plad", "mlad", "dlad", "prca", "mrca", "drca")  # dLAD and RCA added 2026-12-07 (user: "make fpca
# also be on the dLAD", "add fpca on all RCA as well")


def profile_rows(C, G, seg):
    """(rows, grid matrix) of one profile model: the curvature-model rows C of segment seg (graded outcome, curvature,
    risk factors, follow-up > 0) that have a curve in G (profile_grids.csv of s05 profiles), in the same order."""
    g = G[G["seg"] == seg].drop_duplicates("id").set_index("id")
    R = C[(C["seg"] == seg) & C["id"].isin(g.index)].reset_index(drop=True)
    return R, g.loc[R["id"], [f"g{j}" for j in range(helpers.GRID_N)]].to_numpy(float)


def profile_missing(S, P, G, seg):
    """The profile rows of tab:results-missing for segment seg: of the segment rows with a graded outcome, the risk
    factors and follow-up > 0, those kept (curvature and a curve in G, as profile_rows) and those left out, by reason.
    {"left out": n, "kept": share, "left out share": share, "reasons": {reason: n}}, shares as s04 share."""
    from s04_statistical_model import share
    base = S[(S["seg"] == seg) & S["y"].notna() & S["risk_ok"].astype(bool)]
    base = base[base["id"].map(P["years"]) > 0]
    kept = base["T"].notna() & base["id"].isin(set(G.loc[G["seg"] == seg, "id"]))
    left = base[~kept]
    why = pd.Series(np.where(left["T"].isna(), "no curvature in the segment",
                             f"under {helpers.MIN_LENGTH:.0f} mm or fewer than {helpers.MIN_POINTS} profile points"))
    return {"left out": len(left), "kept": share(base.loc[kept, "y"]), "left out share": share(left["y"]),
            "reasons": why.value_counts().to_dict()}


def band_regions(beta, lo, hi):
    """[(above or below zero, t from, t to)]: the stretches of the grid where the band of beta(t) excludes zero."""
    t = np.linspace(0, 1, len(beta))
    side = np.where(lo > 0, 1, np.where(hi < 0, -1, 0))
    out, j = [], 0
    while j < len(t):
        k = j
        while k + 1 < len(t) and side[k + 1] == side[j]:
            k += 1
        if side[j]:
            out.append(("above zero" if side[j] > 0 else "below zero", t[j], t[k]))
        j = k + 1
    return out


def band_line(r):
    regions = band_regions(r["beta"], *r["band"])
    if not regions:
        return "beta(t): the band contains zero along the whole segment."
    return ("beta(t): the band lies " + "; ".join(f"{s} for t {a:.2f} to {b:.2f}" for s, a, b in regions)
            + ", and contains zero elsewhere.")


def profile_beta(V, lam, psi, cov):
    """beta(t) on the grid with its SE and 95% band holding at all t together (app:fpca-model): weights
    W[j, k] = phi_k(t_j) / (sqrt(lambda_k) dt), so sum_j (x - mu)(t_j) beta(t_j) dt = sum_k psi_k z_k; eigenfunctions
    held fixed; multiplier sqrt of the 95th percentile of chi-squared with K degrees of freedom."""
    W = (V / np.sqrt(lam)[:, None]).T * helpers.GRID_N
    beta = W @ psi
    se = np.sqrt(np.clip(np.einsum("jk,kl,jl->j", W, cov, W), 0, None))
    h = np.sqrt(chi2.ppf(0.95, len(psi))) * se
    return beta, se, beta - h, beta + h


def profile_base(P, R, ref=None):
    """Base design of a profile model: intercept, six risk factors, log follow-up and the segment's average curvature
    T, standardised over the rows ref (default R; the training folds in cross-validation)."""
    ref = R if ref is None else ref
    Rc = risk_columns(P.loc[R["id"]], P.loc[ref["id"]]).to_numpy(float)
    T, Tr = R["T"].to_numpy(float), ref["T"].to_numpy(float)
    return np.column_stack([np.ones(len(R)), Rc, (T - Tr.mean()) / Tr.std(ddof=1)])


def profile_fit(P, R, X, k=None, boot=helpers.BOOT):
    """One curvature profile model: FPCA of the curves X (helpers.fpca: each shifted by its own mean, scores divided
    by sqrt(lambda)); base = intercept + six risk factors + log follow-up + the segment's average curvature T (per SD),
    extended = base + the K scores. Joint LR test (q = K), per score the OR per SD with Wald 95% CI and Wald p,
    beta(t) with its band, and the bootstrap stability of each component (boot samples; 0 skips it)."""
    k = helpers.K if k is None else k
    y = R["y"].to_numpy(float)
    res = {"n": (len(R), int(y.sum()))}
    if not enough(y) or len(R) <= k:
        return res
    mu, V, lam, fve, Z = helpers.fpca(X, k)
    X0 = profile_base(P, R)
    f0, f1 = helpers.fit_glm(X0, y), helpers.fit_glm(np.column_stack([X0, Z]), y)
    psi, se, cov = f1["beta"][-k:], f1["se"][-k:], f1["cov"][-k:, -k:]
    beta, bse, lo, hi = profile_beta(V, lam, psi, cov)
    return res | {"mu": mu, "V": V, "lam": lam, "fve": fve, "Z": Z, "base": f0, "extended": f1,
                  "test": (*helpers.lr_test(f0, f1, k), k), "psi": psi, "se": se,
                  "wald_p": 2 * norm.sf(np.abs(psi / se)), "beta": beta, "beta_se": bse, "band": (lo, hi),
                  "stability": helpers.fpca_stability(X, k, boot) if boot else None}


def profile_report(prof):
    from helpers import count
    rep = ["## Curvature profile models\n",
           f"FPCA of the curves of each LAD and RCA segment (each shifted by its own mean; K = {helpers.K}); logistic GLM, base = "
           "intercept + six risk factors + log follow-up + the segment's average curvature (per SD), extended = base "
           "+ the K scores (per SD). The joint LR test (q = K) is the test of the model; the Wald p of each score are "
           "secondary. beta(t) with a 95% band that holds at all t together (eigenfunctions held fixed). Stability: median "
           f"over {helpers.BOOT} bootstrap samples of the largest |cos| with a component of the sample; stable when at "
           f"least {helpers.STABLE}.\n"]
    for seg, r in prof.items():
        n, ev = r["n"]
        rep.append(f"### {helpers.SEG_LABEL[seg]}\n\nParticipants {count(n)}, developed obstructive plaque in the "
                   f"segment {count(ev)}.\n")
        if "missing" in r:
            m = r["missing"]
            rep.append("Left out of the model (tab:results-missing): segment rows with a graded outcome, the risk "
                       "factors and follow-up > 0 but no curve; developed obstructive plaque in the segment, % (k/n).\n")
            rep += helpers.md_table(["", "n left out", "kept", "left out"],
                                    [("no curve", count(m["left out"]), m["kept"], m["left out share"])]
                                    + [(f"  {k}", count(v), "", "") for k, v in m["reasons"].items()])
        if "test" not in r:
            rep.append(f"Not fitted: fewer than {helpers.MIN_CELL} events or non-events.\n")
            continue
        rep.append(test_line(f"{helpers.SEG_LABEL[seg]} profile model, extended vs base", r["test"]) + "\n")
        st = r.get("stability")
        rep += helpers.md_table(["component", "FVE, %", "stability, median |cos|", "stable", "OR per SD (95% CI)",
                                 "Wald p"],
                                [(j + 1, f"{100 * r['fve'][j]:.1f}", "-" if st is None else f"{st[j]:.2f}",
                                  "-" if st is None else ("yes" if st[j] >= helpers.STABLE else "no"),
                                  helpers.or_ci(r["psi"][j], r["se"][j]), f"{r['wald_p'][j]:.3g}")
                                 for j in range(len(r["psi"]))])
        rep.append(band_line(r) + "\n")
    return rep


def plot_profiles(prof, folder, suffix=""):
    """Per segment: the K modes mu(t) +- 2 sqrt(lambda_k) phi_k(t) (top) and beta(t) with its band (bottom)."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    files = []
    t = np.linspace(0, 1, helpers.GRID_N)
    for seg, r in prof.items():
        if "test" not in r:
            continue
        k = len(r["psi"])
        fig = plt.figure(figsize=(6.3, 4.6), constrained_layout=True)
        gs = fig.add_gridspec(2, k)
        for j in range(k):
            ax = fig.add_subplot(gs[0, j])
            d = 2 * np.sqrt(r["lam"][j]) * r["V"][j]
            ax.plot(t, r["mu"], color=helpers.INK2, lw=1.0)
            ax.plot(t, r["mu"] + d, color=helpers.SERIES[2], lw=1.2, label="+2 SD")
            ax.plot(t, r["mu"] - d, color=helpers.SERIES[2], lw=1.2, ls="--", label="-2 SD")
            ax.axhline(0, color=helpers.GRID, lw=0.6)
            ax.set_title(f"Component {j + 1} ({100 * r['fve'][j]:.0f}%)", fontsize=8.5, color=helpers.INK)
            ax.set_xlabel("$t$", fontsize=8, color=helpers.INK2)
            if j == 0:
                ax.set_ylabel(r"Shifted curvature ($^\circ$/mm)", fontsize=8, color=helpers.INK2)
                ax.legend(fontsize=7, frameon=False)
            helpers.style(ax)
        ax = fig.add_subplot(gs[1, :])
        ax.fill_between(t, *r["band"], color=helpers.tint(helpers.SERIES[2], 0.7), lw=0)
        ax.plot(t, r["beta"], color=helpers.SERIES[2], lw=1.4)
        ax.axhline(0, color=helpers.INK2, lw=0.7)
        ax.set_xlabel("$t$ along the segment", fontsize=8, color=helpers.INK2)
        ax.set_ylabel(r"$\beta(t)$", fontsize=8, color=helpers.INK2)
        helpers.style(ax)
        out = Path(folder) / f"profile_beta_{seg}{suffix}.pdf"
        fig.savefig(out)
        plt.close(fig)
        files.append(out)
    return files


def _simulated_profiles(rng, n=1500, effect=1.0):
    """Curves on the grid with a bump whose position varies; the outcome depends on the bump position, not on the
    average curvature."""
    t = np.linspace(0, 1, helpers.GRID_N)
    c = rng.uniform(0.2, 0.8, n)
    X = 3 + rng.normal(0, 0.5, n)[:, None] + 2 * np.exp(-((t[None] - c[:, None]) / 0.12) ** 2) \
        + rng.normal(0, 0.1, (n, helpers.GRID_N))
    y = (rng.random(n) < expit(-1.5 + effect * (0.5 - c) * 4)).astype(float)
    return X, y


# ---------------------------------------------------------------- added predictive value (cross-validation)

def auc(y, p):
    """C-statistic: share of event/non-event pairs in which the event has the higher risk (ties count half)."""
    from scipy.stats import rankdata
    n1 = int(y.sum())
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan, 0
    return (rankdata(p)[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0), n1 * n0


def calibration(y, p):
    """(slope, intercept): slope of the logistic regression of y on logit(p), and the intercept with logit(p) as
    an offset (calibration-in-the-large, 0 when the risks are neither too low nor too high on average)."""
    lp = np.log(np.clip(p, 1e-9, 1 - 1e-9) / np.clip(1 - p, 1e-9, 1))
    slope = helpers.fit_glm(np.column_stack([np.ones(len(y)), lp]), y)["beta"][1]
    a = 0.0
    for _ in range(100):
        q = expit(a + lp)
        step = (y - q).sum() / max((q * (1 - q)).sum(), 1e-12)
        a += step
        if abs(step) < 1e-12:
            break
    return slope, a


def measures(y, p, seg=None):
    """C, calibration slope and intercept and Brier score of the held-out risks p. With seg (curvature model), C
    is pooled over the within-segment pairs of all segments."""
    slope, icpt = calibration(y, p)
    out = {"calibration slope": slope, "calibration intercept": icpt, "Brier score": float(np.mean((p - y) ** 2))}
    if seg is None:
        out["C"] = auc(y, p)[0]
        return out
    num = den = 0.0
    for s in helpers.SEGS:
        m = seg == s
        c, pairs = auc(y[m], p[m]) if m.any() else (np.nan, 0)
        if pairs:
            num, den = num + c * pairs, den + pairs
    out["C"] = num / den if den else np.nan
    return out


def marginal_risk(X, beta, sigma, nodes=40):
    """Risk of a segment of a new participant: expit(eta + b) averaged over b ~ N(0, s^2)."""
    x, w = np.polynomial.hermite.hermgauss(nodes)
    return (w[None] / np.sqrt(np.pi) * expit((X @ beta)[:, None] + np.sqrt(2.0) * sigma * x[None])).sum(1)


def person_folds(y_person, k, rng):
    """Fold of each participant (Series indexed by id), stratified on the participant outcome."""
    out = {}
    for _, ids in y_person.groupby(y_person):
        out.update(zip(rng.permutation(ids.index.to_numpy()), np.arange(len(ids)) % k))
    return pd.Series(out)


def cross_validate(C, P, B, folds=10, repeats=50, nodes=30, start=None):
    """Held-out risks of the base and the extended model of both models by `folds`-fold cross-validation split by
    participant (stratified on the model's participant outcome: bif_y, or obstructive plaque in any of the nine segments),
    repeated with seeds 0..repeats-1. Everything is standardised and fitted on the training folds; the same folds
    serve base and extended. The bifurcation interaction model is the extended model of "bifurcation interaction",
    with the bifurcation base model (same folds) as its base. Returns the measures per repeat."""
    start = start or {}
    res = {nm: {m: [] for m in ("base", "extended")} for nm in ("bifurcation", "curvature")}
    res["bifurcation interaction"] = {"base": res["bifurcation"]["base"], "extended": []}
    yb = B["bif_y"].to_numpy(float)
    yc, seg = C["y"].to_numpy(float), C["seg"].to_numpy()
    yp = C.groupby("id")["y"].max()
    for r in range(repeats):
        rng = np.random.default_rng(r)
        fb = person_folds(B["bif_y"], folds, rng).reindex(B.index).to_numpy()
        fc = C["id"].map(person_folds(yp, folds, rng)).to_numpy()
        for m in ("base", "extended", "signed"):
            pb, pc = np.empty(len(B)), np.empty(len(C))
            for k in range(folds):
                tr, te = fb != k, fb == k
                Xtr, _ = bif_design(B[tr], m)
                Xte, _ = bif_design(B[te], m, ref=B[tr])
                pb[te] = expit(Xte @ helpers.fit_glm(Xtr, yb[tr])["beta"])
                if m == "signed":
                    continue
                tr, te = fc != k, fc == k
                Xtr, _ = curv_design(C[tr], P, m)
                Xte, _ = curv_design(C[te], P, m, ref=C[tr])
                f = fit_glmm(Xtr, yc[tr], C["id"].to_numpy()[tr], nodes, theta0=start.get(m), se=False)
                pc[te] = marginal_risk(Xte, f["beta"], f["sigma"])
            if m == "signed":
                res["bifurcation interaction"]["extended"].append(measures(yb, pb))
                continue
            res["bifurcation"][m].append(measures(yb, pb))
            res["curvature"][m].append(measures(yc, pc, seg))
    return res


def profile_cv(P, R, X, folds=10, repeats=50, k=None):
    """Held-out risks of the base and the extended profile model of one segment by `folds`-fold cross-validation
    split by participant (one row each; stratified on the outcome), repeated with seeds 0..repeats-1. In each training
    fold the standardisation and the FPCA (mean curve, K components, score SDs; K fixed) are refitted, and the held-out
    curves are scored on the training components (helpers.fpca_score). Same folds for base and extended. Returns the
    measures per repeat (sec:method-added-value: over the participants, as for the bifurcation model)."""
    k = helpers.K if k is None else k
    y = R["y"].to_numpy(float)
    yp = pd.Series(y, index=R["id"].to_numpy())
    res = {m: [] for m in ("base", "extended")}
    for r in range(repeats):
        f = R["id"].map(person_folds(yp, folds, np.random.default_rng(r))).to_numpy()
        for m in ("base", "extended"):
            p = np.empty(len(R))
            for j in range(folds):
                tr, te = f != j, f == j
                Xtr, Xte = profile_base(P, R[tr], R[tr]), profile_base(P, R[te], R[tr])
                if m == "extended":
                    mu, V, lam, _, Ztr = helpers.fpca(X[tr], k)
                    Xtr = np.column_stack([Xtr, Ztr])
                    Xte = np.column_stack([Xte, helpers.fpca_score(X[te], mu, V, lam)])
                p[te] = expit(Xte @ helpers.fit_glm(Xtr, y[tr])["beta"])
            res[m].append(measures(y, p))
    return res


def cv_table(res):
    """Markdown rows: each measure for base, extended and extended minus base (means over repeats)."""
    rows = ["| measure | base | extended | extended - base |", "|---|---|---|---|"]
    for key in res["base"][0]:
        b = np.array([d[key] for d in res["base"]])
        e = np.array([d[key] for d in res["extended"]])
        if np.isnan(b).all():
            rows.append(f"| {key} | not scored (no event or no non-event) | | |")
            continue
        d = e - b
        nd = 4 if key == "Brier score" else 3  # the Brier score differs between base and extended in the 4th decimal
        rows.append(f"| {key} | {np.nanmean(b):.{nd}f} | {np.nanmean(e):.{nd}f} | {np.nanmean(d):+.4f} |")
    return rows


def coef_table(fits, skip=("intercept",)):
    """Markdown table: one column per fit, one row per term (segment intercepts and the intercept left out)."""
    labels = list(fits)
    terms = list(dict.fromkeys(nm for f in fits.values() for nm in f["names"] if not nm.startswith(skip)))
    rows = ["| term | " + " | ".join(f"{m} OR (95% CI)" for m in labels) + " |", "|---" * (len(labels) + 1) + "|"]
    for nm in terms:
        cells = [helpers.or_ci(f["beta"][f["names"].index(nm)], f["se"][f["names"].index(nm)]) if nm in f["names"] else ""
                 for f in fits.values()]
        rows.append(f"| {nm} | " + " | ".join(cells) + " |")
    if all("sigma" in f for f in fits.values()):
        rows.append("| SD of the random intercept s | " + " | ".join(
            f"{f['sigma']:.2f} ({np.exp(f['theta'][-1] - 1.96 * f['se_theta'][-1]):.2f} to "
            f"{np.exp(f['theta'][-1] + 1.96 * f['se_theta'][-1]):.2f})" for f in fits.values()) + " |")
    rows.append("| coefficients | " + " | ".join(str(len(f["names"])) for f in fits.values()) + " |")
    rows.append("| log-likelihood (converged) | " + " | ".join(
        f"{f['ll']:.2f} ({f['ok']})" for f in fits.values()) + " |")
    return rows


def wald_line(f, terms):
    """Wald p of each named term, secondary to the joint LR test of the model."""
    ps = [f"{nm} p = {2 * norm.sf(abs(f['beta'][f['names'].index(nm)] / f['se'][f['names'].index(nm)])):.3g}"
          for nm in terms]
    return "Wald p per feature (secondary to the joint LR test, not prespecified tests): " + ", ".join(ps) + "."


def test_line(name, t):
    lr, p, q = t
    return f"**{name}: LR = {lr:.2f}, q = {q}, p = {p:.3g}.**"


def report(out, S, script=None, title="Association models (Methods §Statistical Analysis)"):
    from helpers import MIN_CELL, count
    code = hashlib.sha256(Path(script).read_bytes()).hexdigest()[:12] if script else "-"
    fits, tests = out["fits"], out["tests"]
    rep = [f"# {title}\n",
           f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Logit link. Script sha256 {code}.\n",
           f"Outcome: {OUTCOMES[OUTCOME][1]} at follow-up. Adjusted for: "
           f"{'logit PREVENT ASCVD 10 y risk' if ADJUST == 'prevent' else 'the six risk factors'} and log follow-up."
           f"{'' if (ADJUST, OUTCOME) == ('risk', 'obstructive') else ' Exploratory variant (2026-12-07), not prespecified.'}\n",
           "## Participants and events\n",
           "| model | outcome | participants | rows | events (rows) | participants who developed obstructive plaque |",
           "|---|---|---|---|---|---|"]
    for tag, lab in (("main", OUTCOMES[OUTCOME][1]),):
        nb, ne = out["n"][tag]["bifurcation"]
        rep.append(f"| bifurcation | {lab} | {count(nb)} | {count(nb)} | {count(ne)} | {count(ne)} |")
        npp, nr, nev, npev = out["n"][tag]["curvature"]
        rep.append(f"| curvature | {lab} | {count(npp)} | {count(nr)} | {count(nev)} | {count(npev)} |")
    rep.append(f"\nFollow-up of zero or less left out: bifurcation {count(out['left']['bifurcation'])}, curvature "
               f"{count(out['left']['curvature'])} participants.\n")
    C = S[S["seg"].isin(helpers.SEGS)]
    rep += ["Segment rows of the curvature model with obstructive plaque, per segment (for the per-artery or "
            "per-segment question; a segment without events has no estimable intercept):\n",
            f"| segment | rows | {OUTCOMES[OUTCOME][1]} |", "|---|---|---|"]
    for s in helpers.SEGS:
        c = C[C["seg"] == s]
        rep.append(f"| {helpers.SEG_LABEL[s]} | {count(len(c))} | {count(int(c['y'].sum()))} |")

    rep.append("\n## Main models\n")
    for nm in ("bifurcation", "curvature"):
        key = f"main {nm}"
        rep.append(f"### {nm.capitalize()} model\n")
        if key not in fits:
            rep.append(f"Not fitted: fewer than {MIN_CELL} events or non-events.\n")
            continue
        rep += coef_table({m: f for m, f in fits[key].items() if m != "signed"})
        rep.append("\n" + test_line(f"{nm.capitalize()} model, extended vs base", tests[key]) + "\n")
        if nm == "bifurcation":
            rep.append(wald_line(fits[key]["extended"], ("angle (per SD)", "|a| (per SD)")) + "\n")
            rep.append("### Bifurcation interaction model (angle x signed a)\n")
            f = fits[key]
            rep += coef_table({"extended": f["extended"], "interaction": f["signed"]})
            rep.append("\n" + test_line("Bifurcation interaction model, against the extended bifurcation model",
                                        tests["main bifurcation interaction"]) + "\n")
            rep.append(wald_line(f["signed"], ("angle (per SD)", "|a| (per SD)", "signed a (per SD)",
                                               "angle x signed a")) + "\n")
    if "nodes" in out["checks"]:
        k1, k2, db, ds, dl = out["checks"]["nodes"]
        rep.append(f"Quadrature check, extended curvature model, {k1} vs {k2} nodes: max |Δβ| {db:.1e}, |Δs| {ds:.1e}, "
                   f"|Δ log-lik| {dl:.1e}.\n")

    rep += ["## Model checks of the extended main models and the interaction model\n",
            "Linearity: nonlinear term of a restricted cubic spline (knots at the 10th, 50th and 90th percentiles) "
            "added to one continuous covariate at a time, LR test against the extended model (q = 1). "
            "Collinearity: variance inflation factor (VIF).\n"]
    for nm, lab in (("bifurcation", "Bifurcation model"), ("signed", "Bifurcation interaction model"),
                    ("curvature", "Curvature model")):
        if nm not in out["checks"]:
            continue
        chk = out["checks"][nm]
        rep += [f"### {lab}\n", "| covariate | spline LR (q = 1) | p | converged | VIF |",
                "|---|---|---|---|---|"]
        for term, v in chk["vif"].items():
            lin = chk["linearity"].get(term, "-")
            cells = (" | | " if lin == "-" else "two knots coincide | | " if lin is None
                     else f"{lin[0]:.2f} | {lin[1]:.3g} | {lin[2]}")
            rep.append(f"| {term} | {cells} | {v:.2f} |")
        rep.append("")

    rep.append("## Secondary: bifurcation GLMM (LM and D1 bifurcation)\n")
    n2 = out["n"].get("bifurcation GLMM", {})
    rep.append("Added on 2026-12-07 after the corrected outcome arrived (not prespecified). One row per bifurcation "
               "(LM, D1) and participant, person random intercept; outcome of a row: a daughter of that bifurcation "
               f"{OUTCOMES[OUTCOME][1]} (LM: pLAD or pLCx; D1: mLAD or D1). Participants "
               f"{count(n2.get('participants', 0))}; "
               + "; ".join(f"{b} rows {count(n2[b][0])}, events {count(n2[b][1])}" for b in BIFS if b in n2) + ".\n")
    if "bifurcation GLMM" in fits:
        rep += coef_table(fits["bifurcation GLMM"])
        rep.append("\n" + test_line("Bifurcation GLMM, extended vs base", tests["bifurcation GLMM (LM + D1)"]) + "\n")
        rep.append(wald_line(fits["bifurcation GLMM"]["extended"], ("angle (per SD)", "|a| (per SD)")) + "\n")
    else:
        rep.append(f"Not fitted: fewer than {MIN_CELL} events or non-events, or a bifurcation without rows.\n")
    rep.append("## Exploratory: LM length model\n")
    nl, el = out["n"]["LM length"]
    rep.append("Added on 2026-12-07 after the corrected outcome arrived (not prespecified). Outcome: obstructive "
               "plaque in the LM segment at follow-up (moderate or worse); base as the bifurcation base, extended + LM "
               f"length per SD (arc length from the left ostium to O). Participants {count(nl)}, LM events "
               f"{count(el)}.\n")
    if "LM length" in fits:
        rep += coef_table(fits["LM length"])
        rep.append("\n" + test_line("LM length model, extended vs base (exploratory)",
                                     tests["LM length (exploratory)"]) + "\n")
    else:
        rep.append(f"Not fitted: fewer than {MIN_CELL} events or non-events.\n")
    rep.append("## Secondary: curvature by artery\n")
    rep += (coef_table(fits["curvature x artery"]) + ["\nEstimates only, no test.\n"] if "curvature x artery" in fits
            else ["Not fitted (no main curvature model).\n"])
    rep.append("## Secondary: Mundlak split of curvature\n")
    rep += (coef_table(fits["Mundlak split"]) + ["\nBetween- and within-participant odds ratios; estimates only, no "
                                                 "test.\n"] if "Mundlak split" in fits
            else ["Not fitted (no main curvature model).\n"])
    rep += profile_report(out["profile"]) if "profile" in out else \
        ["## Curvature profile models\n", "Not fitted: no curves given (--profiles).\n"]
    if "cv" in out:
        folds, repeats = out["cv folds"]
        rep += ["## Added predictive value (cross-validation)\n",
                f"{folds}-fold cross-validation split by participant, stratified on the participant outcome, "
                f"repeated {repeats} times (seeds 0..{repeats - 1}); standardisation and fits on the training folds "
                "only; the same folds for base and extended. Measures on the held-out risks of all folds together; "
                "means over the repeats, the difference extended - base an estimate, not a test. Calibration "
                "intercept: logit(risk) as an offset.\n",
                ]
        if "bifurcation" in out["cv"]:
            rep += ["### Bifurcation model\n", "Risk per participant; C over all pairs of participants.\n"]
            rep += cv_table(out["cv"]["bifurcation"])
        if "bifurcation interaction" in out["cv"]:
            rep += ["\n### Bifurcation interaction model\n", "Against the base model of the bifurcation model (same "
                    "folds); risk per participant; C over all pairs of participants.\n"]
            rep += cv_table(out["cv"]["bifurcation interaction"])
        if "curvature" in out["cv"]:
            rep += ["\n### Curvature model\n",
                    "Risk per segment, averaged over the random intercept (the held-out participant's is unknown). C "
                    "pooled over the pairs of the same segment in two participants. Calibration and Brier score over "
                    "all segment rows.\n"]
            rep += cv_table(out["cv"]["curvature"])
        for seg in PROFILE_SEGS:
            if f"profile {seg}" in out["cv"]:
                rep += [f"\n### {helpers.SEG_LABEL[seg]} curvature profile model\n",
                        "Risk per participant; C over all pairs of participants. The FPCA (mean curve, K components, "
                        "score SDs) refitted in each training fold with K fixed; held-out curves scored on the training "
                        "components.\n"]
                rep += cv_table(out["cv"][f"profile {seg}"])
    return "\n".join(rep)


COHORT_TITLE = {"plaque_free": "Study cohort (plaque-free at baseline)",
                "plaque": "Secondary cohort (plaque at baseline, no segment moderate or worse)"}


def geometry_estimates(out):
    """{(model, term): (log OR, SE)} of the geometry terms of the extended main models and the profile scores."""
    est = {}
    for nm, terms in (("bifurcation", ("angle (per SD)", "|a| (per SD)")), ("curvature", ("curvature (per SD)",))):
        f = out["fits"].get(f"main {nm}", {}).get("extended")
        for term in terms:
            if f is not None:
                j = f["names"].index(term)
                est[(nm, term)] = (f["beta"][j], f["se"][j])
        f = out["fits"].get(f"main {nm}", {}).get("signed")
        for term in ("angle (per SD)", "|a| (per SD)", "signed a (per SD)", "angle x signed a") if f else ():
            j = f["names"].index(term)
            est[("bifurcation interaction", term)] = (f["beta"][j], f["se"][j])
    f = out["fits"].get("bifurcation GLMM", {}).get("extended")
    for term in ("angle (per SD)", "|a| (per SD)") if f else ():
        j = f["names"].index(term)
        est[("bifurcation GLMM (LM + D1)", term)] = (f["beta"][j], f["se"][j])
    f = out["fits"].get("LM length", {}).get("extended")
    if f is not None:
        j = f["names"].index("LM length (per SD)")
        est[("LM length (exploratory)", "LM length (per SD)")] = (f["beta"][j], f["se"][j])
    for seg, r in out.get("profile", {}).items():
        for j in range(len(r.get("psi", ()))):
            est[(f"{helpers.SEG_LABEL[seg]} profile", f"score {j + 1} (per SD)")] = (r["psi"][j], r["se"][j])
    return est


def geometry_ors(out):
    """{(model, term): OR (95% CI)} of geometry_estimates."""
    return {k: helpers.or_ci(b, se) for k, (b, se) in geometry_estimates(out).items()}


def plot_forest(outs, folder, suffix=""):
    """Forest plot of the geometry ORs per SD with Wald 95% CI (geometry_estimates), one row per term grouped by model,
    one marker per cohort (outs: {which: run_models output}). Log OR axis. forest<suffix>.pdf and .png in folder."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    est = {w: geometry_estimates(o) for w, o in outs.items()}
    keys = list(dict.fromkeys(k for e in est.values() for k in e))
    if not keys:
        return []
    rows, labels, y = [], [], 0.0
    for model in dict.fromkeys(m for m, _ in keys):
        labels.append((y, model, True))
        y += 1
        for k in (k for k in keys if k[0] == model):
            rows.append((y, k))
            labels.append((y, k[1].replace("|a|", "$|a|$").replace(" x ", r" $\times$ "), False))
            y += 1
        y += 0.4
    fig, ax = plt.subplots(figsize=(6.3, 0.26 * y + 1.0), constrained_layout=True)
    off = {w: (i - (len(est) - 1) / 2) * 0.28 for i, w in enumerate(est)}
    for i, (w, e) in enumerate(est.items()):
        pts = [(yy, *e[k]) for yy, k in rows if k in e and np.isfinite(e[k][1])]
        if not pts:
            continue
        yy, b, se = map(np.array, zip(*pts))
        lo, hi = np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)
        ax.errorbar(np.exp(b), yy + off[w], xerr=[np.exp(b) - lo, hi - np.exp(b)], fmt="o", ms=4, lw=1.1, capsize=0,
                    color=helpers.SERIES[i], label=COHORT_TITLE[w])
    ax.axvline(1, color=helpers.INK2, lw=0.8)
    ax.set_xscale("log")
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    lo_x, hi_x = ax.get_xlim()
    ticks = [v for v in (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7, 10, 20) if lo_x <= v <= hi_x]
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    ax.tick_params(axis="x", labelsize=8)
    ax.tick_params(axis="y", length=0)
    ax.set_yticks([l[0] for l in labels])
    ax.set_yticklabels([l[1] for l in labels], fontsize=8)
    for tick, l in zip(ax.get_yticklabels(), labels):
        tick.set_fontweight("bold" if l[2] else "normal")
    ax.set_ylim(y - 0.4, -0.6)
    ax.set_xlabel("Odds ratio per SD (95% CI)", fontsize=8.5, color=helpers.INK2)
    ax.set_title(f"Outcome {OUTCOMES[OUTCOME][1]}; adjusted for "
                 f"{'logit PREVENT ASCVD 10 y' if ADJUST == 'prevent' else 'the six risk factors'} and log follow-up",
                 fontsize=8.5, color=helpers.INK)
    if len(est) > 1:
        try:
            fig.legend(*ax.get_legend_handles_labels(), fontsize=7.5, frameon=False, loc="outside lower center")
        except ValueError:  # matplotlib < 3.7
            ax.legend(fontsize=7, frameon=False, loc="best")
    helpers.style(ax)
    files = [Path(folder) / f"forest{suffix}.{ext}" for ext in ("pdf", "png")]
    for f in files:
        fig.savefig(f, dpi=200)
    plt.close(fig)
    return files


def comparison(outs):
    """Markdown: the geometry ORs and the LR tests of each cohort side by side (outs: {which: run_models output})."""
    cols = list(outs)
    head = ["model", "term", *(COHORT_TITLE[w] for w in cols)]
    ors = {w: geometry_ors(o) for w, o in outs.items()}
    keys = list(dict.fromkeys(k for w in cols for k in ors[w]))
    rows = [(m, term, *(ors[w].get((m, term), "not fitted") for w in cols)) for m, term in keys]
    tests = list(dict.fromkeys(k for o in outs.values() for k in o["tests"]))
    trow = []
    for k in tests:
        cells = []
        for w in cols:
            t_ = outs[w]["tests"].get(k)
            cells.append("not fitted" if t_ is None else f"LR {t_[0]:.2f}, q = {t_[2]}, p = {t_[1]:.3g}")
        trow.append((k, "LR test", *cells))
    return (["## Both cohorts side by side\n",
             "Odds ratio per SD (Wald 95% CI) of the geometry terms of the extended models, and the LR tests. Each "
             "cohort standardised and its FPCA fitted on its own rows, so a profile score of one cohort is not the "
             "same shape as the score of the same number in the other.\n"]
            + helpers.md_table(head, rows) + helpers.md_table(["test", "", *head[2:]], trow))


def combined_report(parts, script=None):
    """One markdown report of both cohorts: the side-by-side table, then each cohort's full report one level down.
    parts: {which: (run_models output with its cv, curvature rows)}."""
    rep = ["# Association models and added predictive value, both cohorts\n",
           "On Kit's corrected sheets of 2026-12-07 (helpers.BL_PATH, FU_PATH).\n"]
    rep += comparison({w: o for w, (o, _) in parts.items()})
    for w, (o, curv) in parts.items():
        text = report(o, curv, script, COHORT_TITLE[w])
        rep += [("#" + ln if ln.startswith("#") else ln) for ln in text.split("\n")] + [""]
    return "\n".join(rep)


# ---------------------------------------------------------------- checks

def _simulated_glmm(rng, m=1500, J=9, sigma=1.0):
    ids = np.repeat(np.arange(m), J)
    X = np.column_stack([np.ones(m * J), np.repeat(rng.normal(size=m), J), rng.normal(size=m * J),
                         np.tile(np.arange(J) == 0, m).astype(float)])
    beta = np.array([-1.8, 0.4, 0.3, 0.6])
    y = (rng.random(m * J) < expit(X @ beta + np.repeat(rng.normal(0, sigma, m), J))).astype(float)
    return X, y, ids, beta, sigma


def check_models():
    rng = np.random.default_rng(1)
    X, y, ids, beta, sigma = _simulated_glmm(rng)
    f = fit_glmm(X, y, ids, 30)
    err = check_grad(lambda t: _nll(t, *f["args"])[0], lambda t: _nll(t, *f["args"])[1], f["theta"] + 0.05)
    assert f["ok"] and err < 1e-2 * np.abs(_nll(f["theta"] + 0.05, *f["args"])[1]).max() + 1e-3, err
    z = np.abs(np.r_[f["beta"] - beta, f["theta"][-1] - np.log(sigma)]) / f["se_theta"]
    assert (z < 4).all(), z
    print(f"GLMM recovered: beta {np.round(f['beta'], 3)} (true {beta}), s {f['sigma']:.3f} (true {sigma}); "
          f"gradient check {err:.1e}")

    n = 4000
    Xg = np.column_stack([np.ones(n), rng.normal(size=(n, 2))])
    bg = np.array([-1.0, 0.5, -0.3])
    yg = (rng.random(n) < expit(Xg @ bg)).astype(float)
    g = helpers.fit_glm(Xg, yg)
    assert (np.abs(g["beta"] - bg) / g["se"] < 4).all(), g["beta"]
    print(f"GLM recovered: beta {np.round(g['beta'], 3)} (true {bg})")

    bl, fu, have, F = helpers.synthetic(n=200)
    _, P, S = helpers.cohort(bl, fu, have, F)
    P["years"] = 10 + np.random.default_rng(2).normal(0, 1, len(P))  # the synthetic sheets have one date pair
    P.loc["30", "years"] = 0.0  # left out (log follow-up)
    C, B, left = analysis_rows(P, S)
    assert left["bifurcation"] + left["curvature"] >= 1 and "30" not in set(C["id"]) and "30" not in B.index
    assert len(starts_of(C["id"].to_numpy())) == C["id"].nunique(), "rows of a participant together"
    counts = {m: len(curv_design(C, P, m)[1]) for m in ("base", "extended", "artery", "segment", "mundlak")}
    assert counts == {"base": 16, "extended": 17, "artery": 19, "segment": 25, "mundlak": 18}, counts
    counts = {m: len(bif_design(B, m)[1]) for m in ("base", "extended", "signed")}
    assert counts == {"base": 8, "extended": 10, "signed": 12}, counts
    R2 = bif2_rows(P)
    assert set(R2["bif"]) == {"LM", "D1"} and not (R2.loc[R2["id"] == "25", "bif"] == "D1").any()
    assert [len(bif2_design(R2, P, m)[1]) for m in ("base", "extended")] == [9, 11]
    assert (R2.groupby("id").size() <= 2).all()
    X2, n2 = bif2_design(R2, P, "extended")
    assert (X2[:, n2.index("|a| (per SD)")] >= 0).all(), "|a| is not centred"
    L = lm_rows(P)
    assert [len(lm_design(L, m)[1]) for m in ("base", "extended")] == [8, 9]
    assert L["lm_y"].sum() >= 5 and set(L.index[L["lm_y"] == 1]) <= {str(i) for i in range(14, 201, 14)}
    Xb, nb = bif_design(B, "extended")
    assert (Xb[:, nb.index("|a| (per SD)")] >= 0).all(), "|a| is not centred"
    Xm, nm = curv_design(C, P, "mundlak")
    Xe, _ = curv_design(C, P, "extended")
    assert np.allclose(Xm[:, -2] + Xm[:, -1], Xe[:, -1]), "mean + deviation = curvature"
    Xa, na = curv_design(C, P, "artery")
    assert np.allclose(Xa[:, -3:].sum(1), Xe[:, -1]), "one artery slope per row"
    x = np.linspace(-3, 3, 201)
    h = rcs_term(x)
    assert np.allclose(h[x <= np.percentile(x, 10)], 0), "zero below the first knot"
    tail = x > np.percentile(x, 90) + 0.01
    assert np.allclose(np.diff(h[tail], 2), 0, atol=1e-9), "linear beyond the last knot"
    Xv = np.column_stack([np.ones(n), Xg[:, 1], Xg[:, 1] + 0.1 * rng.normal(size=n), Xg[:, 2]])
    v = vif(Xv, ["intercept", "a", "b", "c"])
    assert v["a"] > 50 and v["b"] > 50 and v["c"] < 1.1, v
    assert np.allclose(curv_design(C, P, "extended", ref=C)[0], Xe), "ref = own rows gives the plain design"
    yy, pp = rng.random(300) < 0.4, rng.random(300)
    brute = np.mean([(a > b) + 0.5 * (a == b) for a in pp[yy] for b in pp[~yy]])
    assert np.isclose(auc(yy.astype(float), pp)[0], brute), "C = share of concordant pairs"
    s_, i_ = calibration(yg, expit(Xg @ g["beta"]))
    assert abs(s_ - 1) < 0.05 and abs(i_) < 0.01, (s_, i_)  # in-sample risks of a logistic fit are calibrated
    pt = C["seg"].map(C.groupby("seg")["y"].mean()).to_numpy()  # risk = segment event rate
    assert measures(C["y"].to_numpy(float), pt, C["seg"].to_numpy())["C"] == 0.5, "C only within segments"
    out = run_models(P, S, nodes=10)
    assert set(out["checks"]["bifurcation"]["linearity"]) == set(LINEARITY["bifurcation"])
    assert set(out["checks"]["curvature"]["linearity"]) == set(LINEARITY["curvature"])
    assert set(out["checks"]["signed"]["linearity"]) == set(LINEARITY["signed"])
    assert "angle x signed a" in out["checks"]["signed"]["vif"]
    assert out["tests"]["main bifurcation interaction"][2] == 2
    assert "bifurcation GLMM" in out["fits"] and out["tests"]["bifurcation GLMM (LM + D1)"][2] == 2
    assert ("bifurcation GLMM (LM + D1)", "|a| (per SD)") in geometry_estimates(out)
    with np.errstate(over="ignore"):  # separated segments in the tiny synthetic cohort
        out["cv"] = cross_validate(C, P, B, folds=3, repeats=2, nodes=10)
        out["cv folds"] = (3, 2)
        assert all(len(v) == 2 for d in out["cv"].values() for v in d.values())
        assert out["cv"]["bifurcation interaction"]["base"] is out["cv"]["bifurcation"]["base"], "same base"
        text = report(out, C)
    for sec in ("## Main models", "## Secondary: curvature by artery",
                "## Secondary: Mundlak split", "### Bifurcation interaction model (angle x signed a)",
                "Bifurcation model, extended", "### Bifurcation interaction model\n",
                "## Model checks of the extended main models", "## Added predictive value (cross-validation)",
                "Wald p per feature", "## Exploratory: LM length model", "LM length model, extended vs base"):
        assert sec in text, sec
    out2 = run_models(P, S, nodes=10)
    both = combined_report({"plaque_free": (out, C), "plaque": (out2, C)})
    for sec in ("## Both cohorts side by side", "### Main models", "| bifurcation | angle (per SD) |",
                "| curvature | curvature (per SD) |", "| main curvature | LR test |", COHORT_TITLE["plaque"],
                "| bifurcation interaction | angle x signed a |", "| main bifurcation interaction | LR test |"):
        assert sec in both, sec
    assert "\n# " not in both.split("\n", 1)[1], "only the report title at level one"
    check_profile_models(rng, P, C)
    print("association_models: all checks passed")


def check_profile_models(rng, P, C):
    X, y = _simulated_profiles(rng)
    mu, V, lam, fve, Z = helpers.fpca(X, helpers.K)
    psi, cov = rng.normal(size=helpers.K), np.diag(rng.uniform(0.01, 0.1, helpers.K))
    beta, se, lo, hi = profile_beta(V, lam, psi, cov)
    Cx = X - X.mean(axis=1, keepdims=True) - mu
    assert np.allclose(Cx @ beta / helpers.GRID_N, Z @ psi, atol=1e-8), "sum (x - mu) beta dt = sum psi z"
    flip = np.where(np.arange(helpers.K) == 0, -1.0, 1.0)
    b2 = profile_beta(V * flip[:, None], lam, psi * flip, cov)[0]
    assert np.allclose(b2, beta), "beta(t) does not depend on the sign of an eigenfunction"
    assert (hi - beta >= 1.959 * se - 1e-12).all(), "band at least as wide as the pointwise interval"
    assert np.allclose(Z.std(axis=0, ddof=1), 1), "scores per SD"

    ids = [str(i) for i in range(len(y))]
    Pp = pd.DataFrame({c: rng.normal(size=len(y)) for c in CONTINUOUS}, index=ids)
    Pp["male"], Pp["smoking"], Pp["years"] = rng.random(len(y)) < 0.5, rng.random(len(y)) < 0.2, 10.0 + rng.random(len(y))
    R = pd.DataFrame({"id": ids, "seg": "plad", "y": y, "T": X.mean(axis=1)})
    r = profile_fit(Pp, R, X, boot=50)
    assert r["stability"][0] >= helpers.STABLE, r["stability"]  # the bump-position shape is well defined
    assert r["test"][1] < 0.001 and r["test"][2] == helpers.K, r["test"]
    assert len(r["extended"]["beta"]) == 9 + helpers.K and len(r["base"]["beta"]) == 9, "9 and 9 + K coefficients"
    ps = []
    for i in range(20):  # no shape effect: the joint test should reject about 5% of the time
        X0, y0 = _simulated_profiles(np.random.default_rng(100 + i), n=600, effect=0.0)
        ps.append(profile_fit(Pp.iloc[:600], R.iloc[:600].assign(y=y0, T=X0.mean(axis=1)), X0, boot=0)["test"][1])
    assert np.mean(np.array(ps) < 0.05) <= 0.2, ps
    print(f"profile model: shape effect LR p = {r['test'][1]:.1e}; null rejections {np.mean(np.array(ps) < 0.05):.2f} "
          f"of 20; ORs {np.round(np.exp(r['psi']), 2)}, Wald p {np.round(r['wald_p'], 4)}")

    G = pd.DataFrame([{"id": i, "seg": s, **{f"g{j}": v for j, v in enumerate(x)}}
                      for s in PROFILE_SEGS for i, x in zip(C["id"].unique(), X)])
    Rr, Xr = profile_rows(C, G, "plad")
    assert len(Rr) == len(Xr) and set(Rr["seg"]) <= {"plad"}
    assert np.allclose(Xr, G[G["seg"] == "plad"].set_index("id").loc[Rr["id"]].iloc[:, 1:].to_numpy(float))
    Z2 = helpers.fpca_score(X, r["mu"], r["V"], r["lam"])
    assert np.allclose(Z2, r["Z"]), "fpca_score on the fitted curves gives the fitted scores"
    cv = profile_cv(Pp, R, X, folds=3, repeats=2)
    Cb, Ce = (np.mean([d["C"] for d in cv[m]]) for m in ("base", "extended"))
    assert len(cv["base"]) == 2 and Ce > Cb + 0.05, (Cb, Ce)  # the outcome depends on the shape only
    print(f"profile cross-validation: C base {Cb:.3f}, extended {Ce:.3f}")
    b = np.zeros(10)
    assert band_regions(b, b - 1, b + 1) == [], "band around zero everywhere"
    lo = np.r_[np.full(3, 0.5), np.full(4, -1.0), np.full(3, -2.0)]
    hi = np.r_[np.full(3, 1.0), np.full(4, 1.0), np.full(3, -0.5)]
    reg = band_regions(b, lo, hi)
    assert [s for s, _, _ in reg] == ["above zero", "below zero"], reg
    assert np.allclose([(a, c) for _, a, c in reg], [(0.0, 2 / 9), (7 / 9, 1.0)]), reg
    assert "contains zero along the whole segment" in band_line({"beta": b, "band": (b - 1, b + 1)})

    Sm = pd.DataFrame({"id": [str(i) for i in range(8)], "seg": "plad", "risk_ok": True,
                       "T": [1.0, 1, 1, 1, np.nan, np.nan, 1, 1], "y": [1.0, 0, 0, 0, 1, 0, 1, np.nan]})
    Pm = pd.DataFrame({"years": 10.0}, index=Sm["id"])
    Gm = pd.DataFrame({"id": ["0", "1", "2", "3", "7"], "seg": "plad"})
    m = profile_missing(Sm, Pm, Gm, "plad")  # 4 and 5 without curvature, 6 without a curve, 7 without an outcome
    assert m["left out"] == 3 and m["reasons"] == {"no curvature in the segment": 2,
        f"under {helpers.MIN_LENGTH:.0f} mm or fewer than {helpers.MIN_POINTS} profile points": 1}, m
    assert m["left out share"] == "" and m["kept"] == "", "fewer than MIN_CELL rows: no share"

    r["missing"] = m
    prof = {"plad": r, "mlad": {"n": (3, 1)}}
    text = "\n".join(profile_report(prof))
    assert "Wald p" in text and "Not fitted" in text and "stable" in text
    assert "beta(t): the band" in text and "no curvature in the segment" in text
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        assert len(plot_profiles(prof, d)) == 1


# ---------------------------------------------------------------- main

def main_models():
    ap = argparse.ArgumentParser(description=DOC_MODELS, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated recovery and plumbing checks, no data")
    ap.add_argument("--rows", default=None, help="folder of the saved feature rows (cohort_tables --rows)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "association_models.md"))
    ap.add_argument("--nodes", type=int, default=30)
    ap.add_argument("--folds", type=int, default=10, help="cross-validation folds (split by participant)")
    ap.add_argument("--repeats", type=int, default=50, help="cross-validation repeats; 0 skips it")
    ap.add_argument("--by", choices=("artery", "segment"), default="artery",
                    help="secondary curvature slopes per artery (Methods) or per segment (open question)")
    ap.add_argument("--profiles", default=None, help="folder of profile_grids.csv (s05 profiles); none skips the "
                                                     "curvature profile models")
    ap.add_argument("--rows-plaque", default=None, help="rows of s04 cohort --cohort plaque: also fit the secondary "
                                                        "cohort and write one report of both")
    ap.add_argument("--profiles-plaque", default=None, help="folder of profile_grids.csv of s05 profiles --cohort plaque")
    ap.add_argument("--adjust", choices=("risk", "prevent"), default="risk",
                    help="the six risk factors (main) or logit PREVENT ASCVD 10 y in their place (exploratory)")
    ap.add_argument("--outcome", choices=tuple(OUTCOMES), default="obstructive",
                    help="moderate or worse (main), mild or worse or minimal or worse (exploratory)")
    args = ap.parse_args()
    global ADJUST, OUTCOME
    ADJUST, OUTCOME = args.adjust, args.outcome
    variant = "_".join(v for v in (("prevent" if ADJUST == "prevent" else ""),
                                   (OUTCOME if OUTCOME != "obstructive" else "")) if v)
    if variant and args.out == ap.get_default("out"):
        args.out = str(Path(args.out).with_name(f"association_models_{variant}.md"))
    if args.check:
        check_models()
        return
    from helpers import OUT_DIR
    bl, fu = helpers.cohort_sheets()
    cohorts = {"plaque_free": (args.rows or Path(OUT_DIR) / "cohort_tables", args.profiles)}
    if args.rows_plaque:
        cohorts["plaque"] = (args.rows_plaque, args.profiles_plaque)
    parts = {w: fit_cohort(bl, fu, w, rows, prof, args) for w, (rows, prof) in cohorts.items()}
    text = (report(*parts["plaque_free"], __file__) if len(parts) == 1 else combined_report(parts, __file__))
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    forest_suffix = f"_{variant}" if variant else ""
    print("figures:", ", ".join(str(f) for f in plot_forest({w: o for w, (o, _) in parts.items()},
                                                            Path(args.out).parent, forest_suffix)))
    for w, (out, _) in parts.items():
        if "profile" in out:
            suffix = ("" if w == "plaque_free" else f"_{w}") + (f"_{variant}" if variant else "")
            print("figures:", ", ".join(str(f) for f in plot_profiles(out["profile"], Path(args.out).parent, suffix)))


def fit_cohort(bl, fu, which, rows, profiles, args):
    """(run_models output with its cross-validation, curvature rows) of one cohort (helpers.cohort which)."""
    have, F = helpers.load_rows(Path(rows))
    _, P, S = helpers.cohort(bl, fu, have, F, which, min_rank=OUTCOMES[OUTCOME][0])
    if ADJUST == "prevent":  # complete cases on PREVENT and follow-up instead of the six risk factors
        P["risk_ok"] = P[["prevent", "years"]].notna().all(axis=1)
        S["risk_ok"] = S["id"].map(P["risk_ok"]).astype(bool)
    G = (pd.read_csv(Path(profiles) / "profile_grids.csv", dtype={"id": str}) if profiles else None)
    out = run_models(P, S, args.nodes, args.by, G)
    curv, bif, _ = analysis_rows(P, S)
    if args.repeats > 0 and "main curvature" in out["fits"] and "main bifurcation" in out["fits"]:
        start = {m: out["fits"]["main curvature"][m]["theta"] for m in ("base", "extended")}
        out["cv"] = cross_validate(curv, P, bif, args.folds, args.repeats, args.nodes, start)
        out["cv folds"] = (args.folds, args.repeats)
    if args.repeats > 0 and "profile" in out:
        for seg in PROFILE_SEGS:
            if "test" in out["profile"][seg]:
                R, X = profile_rows(curv, G, seg)
                out.setdefault("cv", {})[f"profile {seg}"] = profile_cv(P, R, X, args.folds, args.repeats)
                out["cv folds"] = (args.folds, args.repeats)
    return out, curv


# ====================================================================================================
# command line
# ====================================================================================================

COMMANDS = {
    "models": main_models,
}
CHECKS = ("models",)  # the commands with a --check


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
