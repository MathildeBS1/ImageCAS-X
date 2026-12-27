"""Association with Incident Coronary Plaque (sec:method-test), Added Predictive Value (sec:method-added-value) and Appendix app:secondary.

    python CGPS_data/thesis_final/s06_association_prediction.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/s06_association_prediction.py --check               # every check of this section, no data

Only the figures again (e.g. profile_beta recoloured), without the cross-validation (--repeats 0), on the rows of the
run of 2026-12-10, one line to copy and run from ImageCAS-X; the figures land in results/figures_only/:
    mkdir -p CGPS_data/thesis_final/results/figures_only && python CGPS_data/thesis_final/s06_association_prediction.py models --rows /home/s254124/thesis/data_exploration/results/2026-12-10/cohort_tables --profiles /home/s254124/thesis/data_exploration/results/2026-12-10/profile_grids --repeats 0 --out CGPS_data/thesis_final/results/figures_only/association_models.md

Commands (each was a script of its own until 2026-12-06; its docstring is DOC_<COMMAND> below):
  models                 The two association models of Methods §Statistical Analysis (04_statistical_model.tex), with their

Shared functions are in helpers.py.
"""


import argparse
import hashlib
import sys
import tempfile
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

    python CGPS_data/thesis_final/s06_association_prediction.py models [--rows DIR] [--out MD] [--nodes 30]
                                                        [--folds 10] [--repeats 50] [--profiles DIR]
    python CGPS_data/thesis_final/s06_association_prediction.py models --check   # simulated data, needs no data

Written 2026-11-30 (user, plan tidy-questing-pelican) to the decided design of the root CLAUDE.md. Running it on the
real rows relates the features to the outcome; the models, tests and significance level must be fixed first.

Rows: helpers.cohort and helpers.models on the saved feature rows (cohort_tables --rows), so the
participants are exactly those of Results §Study Cohort: complete cases in both models. A follow-up time of zero or
less is left out (log follow-up), counted in the report.

Outcome: any plaque, a segment graded minimal or worse in the FU visual read (2026-12-09, user, on the second
supervisor's advice to focus on plaque development), as built by helpers.cohort. From 2026-12-04 to 2026-12-09 the
outcome was obstructive plaque (moderate or worse), before that any plaque; the change back came after both had been
run. Since 2026-12-10 (user: "remove all types of outcome from the main analysis that is not any plaque") this
script fits only the main analysis: the outcome variants (--outcome obstructive, mild), the PREVENT adjustment
(--adjust prevent) and the refit in the plaque-at-baseline cohort (--rows-plaque, --profiles-plaque) were removed
(in git history). Severity and the cross-sectional comparison (sec:method-secondary) are s07_secondary_plaque.py
severity and cross.

Shared covariates: age, systolic blood pressure, total and HDL cholesterol (each divided by its SD after centring,
over the participants of the model), sex and current smoking (0/1), and log follow-up years with an estimated
coefficient (the exposure). Logit link in both models.

  Bifurcation model (GLM, one row per participant, outcome bif_y: proximal LAD or LCx minimal or worse)
    base      intercept + 6 risk factors + log follow-up                                     8 coefficients
    extended  + angle (centred, per SD) + |a| / SD(|a|) (not centred, zero = equal diameters)  10    LR test q = 2
  Removed 2026-12-10 (user: "remove the bifurcation [interaction] model entirely"; run_all.sh "only computes what is
  needed for the thesis"; in git history): the bifurcation interaction model (angle x signed a; bif_design keeps
  'signed' for bifurcation_questions.py).
  Curvature model (GLMM, nine segment rows per participant, person random intercept b ~ N(0, s^2))
    base      9 segment intercepts + 6 risk factors + log follow-up                          16 coefficients
    extended  + curvature T (centred and divided by its SD within each segment)              17    LR test q = 1
Fitted by maximum likelihood: the GLM by Newton steps, the GLMM by Gauss-Hermite quadrature over b (30 nodes) with an
analytic gradient (L-BFGS-B); the extended curvature model is refitted with twice the nodes as a check. Odds ratios
with Wald 95% intervals (standard errors from the Hessian). The angle and |a| also get a Wald p each, secondary to the
joint LR test and not prespecified tests, as the profile scores do (user, 2026-12-07). No segment length term (user, 2026-12-04: the landmark
segment boundaries may not match those of the visual read, so the length would carry that mismatch).

Further analyses, in the order of the Appendix table (tab:app-secondary). A main model with fewer than MIN_CELL
events or non-events is not fitted, and neither are its further analyses.
  curvature x artery  the extended curvature model with one curvature slope per artery (19 coefficients; three ORs,
                      no test).
  curvature x segment the extended curvature model with one curvature slope per segment (25 coefficients; nine ORs,
                      no test). Fitted beside the per-artery model since 2026-12-12 (user: "make a curvature per
                      segment further analysis"; the supervisor question of 2026-11-30, root CLAUDE.md); before, --by
                      segment replaced the per-artery fit. The per-segment event counts are in the report.
  Mundlak split       the person's mean of the within-segment standardised curvatures (over the segments in the
                      model) and each segment's deviation from it replace the single curvature term (18; two ORs,
                      between and within person, no test).

Curvature profile models (Methods sec:method-fpca; added 2026-12-06, user: "make code that both test the components
together and for each individual"; plan elegant-napping-eich). With --profiles (profile_grids.csv of s05 profiles),
one logistic GLM each for the pLAD and the mLAD (PROFILE_SEGS), on the curvature-model rows of that segment with a curve:
    FPCA      helpers.fpca: each curve shifted down by its own mean, mean curve mu(t), K = helpers.K = 3 components
              (user, 2026-12-06), eigenvectors positive at t = 0, scores divided by sqrt(lambda) (per SD)
    base      intercept + 6 risk factors + log follow-up + the segment's average curvature T (per SD)   9 coefficients
    extended  + the K scores                                                                    9 + K   LR test q = K
  Per score the OR per SD with Wald 95% CI and Wald p (secondary to the joint LR test, not a prespecified test).
  beta(t) = sum_k psi_k phi_k(t) / sqrt(lambda_k) on the grid, scaled so that sum_j (x - mu)(t_j) beta(t_j) dt equals
  the score terms (dt = 1/50); its SE from the covariance of the psi_k with the eigenfunctions held fixed, and a band
  beta +- sqrt(chi2_{K,0.95}) SE that holds at all t together (sec:method-fpca). Figures (2026-12-10, user: results figures
  restyled): profile_beta.pdf, beta(t) of the segments side by side (Results), and profile_modes.pdf (Results, as the modes figure of
  the Technical Background); before: per segment the K
  modes mu(t) +- 2 sqrt(lambda_k) phi_k(t) and beta(t) with its band. Stability of each component
  (helpers.fpca_stability, sec:method-fpca): FPCA repeated on 200 bootstrap samples of the curves, median over the
  samples of the largest |cos| between the component and the first 2K components of the sample; stable when >= 0.9.
  Reported only; no rule changes K (the Methods \\clarify on an unstable component is open). Cross-validation
  (profile_cv, 2026-12-07, user): per participant as for the bifurcation model, same folds, repeats and measures; the
  standardisation and the FPCA (mean curve, K components, score SDs) refitted in each training fold with K fixed, the
  held-out curves scored on the training components (helpers.fpca_score).
  Other segments (2026-12-16, user: "compute all beta for the nine segments", "make it just one beta file"; chosen
  after the main results were known): the same model in the other seven segments (OTHER_PROFILE_SEGS: dLAD, the
  three LCx and the three RCA segments), each with its own FPCA; beta(t) with its band only, no test, no
  cross-validation, no stability. profile_beta.pdf then holds beta(t) of all nine segments, one row per artery.

Model checks of the extended main models (added 2026-11-30, user: assumptions of the
covariates), reported, never used to change a model:
  linearity           each continuous covariate in turn gets the nonlinear term of a restricted cubic spline with
                      three knots at its 10th, 50th and 90th percentiles over the model's rows; LR test against the
                      extended model, q = 1. Covariates: the four continuous risk factors, log follow-up, and the
                      angle and |a| (bifurcation) or curvature (curvature).
  collinearity        variance inflation factor of every non-intercept column of the extended design, 1 / (1 - R^2)
                      of its least-squares fit on all other columns (segment intercepts included).

Added predictive value (Methods sec:method-added-value; added 2026-11-30, user: "update the code"), estimates only:
  10-fold cross-validation split by participant (--folds), stratified on the participant outcome (bif_y, or plaque in
  any of the nine segments), repeated 50 times with seeds 0..49 (--repeats; 0 skips it). Standardisation and
  fits on the training folds only; the same folds for base and extended. Held-out risk: bifurcation expit(eta);
  curvature expit(eta + b) averaged over b ~ N(0, s^2) (40 nodes). Measures on the held-out risks of all folds
  together: C (bifurcation: all pairs of participants; curvature: pooled over the pairs of the same segment in two
  participants), calibration slope (logistic regression of y on logit risk) and intercept (logit risk as offset),
  Brier score (curvature: over all segment rows). Reported as the mean over repeats, for base, extended and
  extended - base. Dropped 2026-12-01 (user, for simplicity): the C of each of the nine segments, the 2.5th and
  97.5th percentiles over repeats (fold-split variation, readable as a CI) and back-to-back risk histograms.

Per profile model the report also gives (2026-12-07, user: every number the thesis still had as a placeholder) the
segment rows left out for want of a curve, by reason, with the share who developed plaque among kept and
left out (profile_missing, tab:results-missing), and where the band of beta(t) excludes zero (band_line). Brier
scores with four decimals.

Writes association_models.md in results/: aggregates only, counts 1-4 shown as <5 (cgps_stats).
"""


CONTINUOUS = ("age", "sbp", "tc", "hdl")


RISK_NAMES = ("age", "systolic blood pressure", "total cholesterol", "HDL cholesterol", "male", "current smoking")


ARTERY_OF = {s: helpers.ARTERY_LABEL[a] for a in helpers.ARTERIES for s in helpers.NAMES[a]}


LOG_SIGMA_BOUNDS = (-8.0, 3.0)


OUTCOME_LABEL = "minimal or worse"  # any plaque, the only outcome since 2026-12-10 (user)


# ---------------------------------------------------------------- design

def risk_columns(P, ref=None):
    """The six risk factors and log follow-up for the participants P (one row each), standardised over the
    participants ref (default P; the training folds in cross-validation)."""
    ref = P if ref is None else ref
    cols = {f"{nm} (per SD)": (P[c] - ref[c].mean()) / ref[c].std() for c, nm in zip(CONTINUOUS, RISK_NAMES)}
    cols["male"], cols["current smoking"] = P["male"].astype(float), P["smoking"].astype(float)
    cols["log follow-up"] = np.log(P["years"])
    return pd.DataFrame(cols, index=P.index)


def bif_design(B, model, ref=None):
    """(X, names) of the bifurcation model: 'base' or 'extended'; 'signed' (+ signed a and angle x signed a) is used
    only by bifurcation_questions.py (exploratory). Standardised over the participants ref (default B)."""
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
    for nm in [n for n in LINEARITY[kind] if n in names]:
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


def fit_curv(C, P, outcome, model, nodes):
    X, names = curv_design(C, P, model)
    return fit_glmm(X, C[outcome].to_numpy(float), C["id"].to_numpy(), nodes) | {"names": names, "X": X}


def run_models(P, S, nodes=30, G=None):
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
        out["fits"]["curvature x artery"] = {"artery": fit_curv(C, P, "y", "artery", nodes)}
        out["fits"]["curvature x segment"] = {"segment": fit_curv(C, P, "y", "segment", nodes)}
        out["fits"]["Mundlak split"] = {"mundlak": fit_curv(C, P, "y", "mundlak", nodes)}
    if "main curvature" in out["fits"]:
        out["checks"]["curvature"] = model_checks(out["fits"]["main curvature"]["extended"], C["y"].to_numpy(float),
                                                  C["id"].to_numpy(), nodes)
    if "main bifurcation" in out["fits"]:
        f = out["fits"]["main bifurcation"]
        out["checks"]["bifurcation"] = model_checks(f["extended"], B["bif_y"].to_numpy(float))
    if G is not None:
        out["profile"] = {}
        for seg in PROFILE_SEGS:
            R, X = profile_rows(C, G, seg)
            out["profile"][seg] = res = profile_fit(P, R, X) if len(R) else {"n": (0, 0)}
            res["missing"] = profile_missing(S, P, G, seg)
            if "test" in res:
                out["tests"][f"profile {seg}"] = res["test"]
        out["profile other"] = {}
        for seg in OTHER_PROFILE_SEGS:
            R, X = profile_rows(C, G, seg)
            out["profile other"][seg] = res = profile_fit(P, R, X, boot=0) if len(R) else {"n": (0, 0)}
            res["missing"] = profile_missing(S, P, G, seg)
    return out


# ---------------------------------------------------------------- curvature profile models (sec:method-fpca)

PROFILE_SEGS = ("plad", "mlad")  # as prespecified (user, 2026-12-09: "make the profile model only pLAD and mLAD with any
# plaque"); the dLAD and RCA added on 2026-12-07 are dropped again (exploratory fits in profile_questions.py)
OTHER_PROFILE_SEGS = tuple(s for s in helpers.SEGS if s not in PROFILE_SEGS)  # beta(t) only, no test (2026-12-16, user)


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
    """beta(t) on the grid with its SE and 95% band holding at all t together (sec:method-fpca): weights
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
        rep.append(f"### {helpers.SEG_LABEL[seg]}\n\nParticipants {count(n)}, with the outcome ({OUTCOME_LABEL}) in the "
                   f"segment {count(ev)}.\n")
        if "missing" in r:
            m = r["missing"]
            rep.append("Left out of the model (tab:results-missing): segment rows with a graded outcome, the risk "
                       "factors and follow-up > 0 but no curve; with the outcome in the segment, % (k/n).\n")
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


def profile_other_report(prof):
    """The other seven segments: per segment the participants and events, the rows left out, the FVE per component and
    where the band of beta(t) excludes zero; no test."""
    from helpers import count
    rep = ["## Secondary: curvature profile in the other segments\n",
           f"The curvature profile model of each of the other seven segments (own FPCA, K = {helpers.K}); beta(t) with "
           "its 95% band, an estimate only, no test.\n"]
    for seg, r in prof.items():
        n, ev = r["n"]
        rep.append(f"### {helpers.SEG_LABEL[seg]}\n\nParticipants {count(n)}, with the outcome ({OUTCOME_LABEL}) in the "
                   f"segment {count(ev)}.\n")
        if "missing" in r:
            m = r["missing"]
            rep += helpers.md_table(["", "n left out", "kept", "left out"],
                                    [("no curve", count(m["left out"]), m["kept"], m["left out share"])]
                                    + [(f"  {k}", count(v), "", "") for k, v in m["reasons"].items()])
        if "beta" not in r:
            rep.append(f"Not fitted: fewer than {helpers.MIN_CELL} events or non-events.\n")
            continue
        rep.append("FVE, %: " + ", ".join(f"{100 * v:.1f}" for v in r["fve"]) + "\n")
        rep.append(band_line(r) + "\n")
    return rep


def profile_plot_rows(prof):
    """{segment label: tidy dict} of the fitted profile models, the input of draw_beta, draw_modes and
    draw_components."""
    return {helpers.SEG_LABEL[seg]: {k: r[k] for k in ("mu", "V", "lam", "fve", "beta", "band", "psi", "se", "wald_p",
                                                        "test")}
            for seg, r in prof.items() if "test" in r}


def plot_profiles(prof, folder, suffix="", other=None):
    """profile_beta<suffix> (Results fig:results-beta; with other, the fits of the other segments, beta(t) of all nine
    segments in helpers.SEGS order), profile_components<suffix> (Results fig:results-fpca-components) and
    profile_modes<suffix> (the modes, kept to choose from), the last two of prof only."""
    rows = profile_plot_rows(prof)
    if not rows:
        return []
    every = {**prof, **(other or {})}
    betas = profile_plot_rows({s: every[s] for s in helpers.SEGS if s in every})
    return draw_beta(betas, Path(folder) / f"profile_beta{suffix}") + \
        draw_components(rows, Path(folder) / f"profile_components{suffix}") + \
        draw_modes(rows, Path(folder) / f"profile_modes{suffix}")


T_LABEL = "Position $t$, proximal (0) to distal (1)"  # which end is which (2026-12-10, user: clearer figures)


def draw_beta(rows, stem):
    """beta(t) with its simultaneous 95% band, one panel per segment side by side, shared y (2026-12-10, user: one
    beta(t) figure, the modes to the appendix). rows: {segment label: {"beta", "band"}}. Each segment in its colour of
    the extremes figure (s05, SERIES by part: proximal yellow, mid pink, distal purple; 2026-12-10, user), the line
    deepened so a thin line shows on white. More than three segments: three per row (2026-12-16, all nine segments,
    one row per artery); x label on the bottom row, y label on the first column."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    ncol = min(3, len(rows))
    nrow = -(-len(rows) // ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(helpers.FIG_W, 2.3 * nrow), sharey=True, constrained_layout=True,
                             squeeze=False)
    for ax in axes.flat[len(rows):]:
        ax.set_visible(False)
    for i, (ax, (lab, r)) in enumerate(zip(axes.flat, rows.items())):
        t = np.linspace(0, 1, len(r["beta"]))
        c = helpers.SERIES[next((i for i, p in enumerate(helpers.PARTS) if lab.lower().startswith(p.lower())), 0)]
        ax.fill_between(t, *r["band"], color=helpers.tint(c, 0.6), lw=0)
        ax.plot(t, r["beta"], color=helpers.darken(c, 0.12), lw=1.2)
        ax.axhline(0, color=helpers.INK2, lw=0.7)
        ax.text(0.03, 0.97, lab, transform=ax.transAxes, ha="left", va="top", fontsize=8.5, color=helpers.INK)
        if i + ncol >= len(rows):
            ax.set_xlabel(T_LABEL, fontsize=8.5, color=helpers.INK2)
        ax.set_xlim(0, 1)
        helpers.style(ax)
    for row in axes:
        row[0].set_ylabel(r"$\beta(t)$ (log odds scale)", fontsize=8.5, color=helpers.INK2)
    return helpers.save(fig, stem)


def draw_modes(rows, stem):
    """The K modes mu(t) +- 2 sqrt(lambda_k) phi_k(t) of each segment (rows) and component (columns), Results
    fig:results-fpca-modes (2026-12-10, user: the modes in Results as in the Technical Background, then "optimise for
    easy understanding ... so it matches the rest of the result section"). One y-scale for every panel, so the width of
    each band shows how much the curves vary along its component; the band between the modes tinted, mu(t) a thin grey
    reference line, + solid, - dashed, explained once in a key under the figure. Colours: each component in its colour
    of draw_components (component_colours), in both rows (2026-12-10, user; until then shades of purple in the first
    row and of pink in the second, which gave the same component two colours across the two figures). Inside each panel, top left as in draw_beta, the
    share of the variation and, when the row holds "psi", "se" and "wald_p", the score's OR per SD with its Wald 95% CI
    and Wald p (user: "add the odds ratio, the CI and the p value in the plots of each component").
    rows: {segment label: {"mu", "V", "lam", "fve"[, "psi", "se", "wald_p"]}}."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MultipleLocator
    k = max(len(r["lam"]) for r in rows.values())
    fig, axes = plt.subplots(len(rows), k, figsize=(helpers.FIG_W, 1.8 * len(rows) + 0.6), sharex=True, sharey=True,
                             constrained_layout=True, squeeze=False)
    dash = (0, (3, 2.5))
    lo = min((r["mu"] - 2 * np.sqrt(r["lam"][j]) * np.abs(r["V"][j])).min() for r in rows.values()
             for j in range(len(r["lam"])))
    hi = max((r["mu"] + 2 * np.sqrt(r["lam"][j]) * np.abs(r["V"][j])).max() for r in rows.values()
             for j in range(len(r["lam"])))
    for i, (lab, r) in enumerate(rows.items()):
        t = np.linspace(0, 1, len(r["mu"]))
        for j in range(len(r["lam"])):
            ax = axes[i, j]
            c = component_colours()[j % 3]
            d = 2 * np.sqrt(r["lam"][j]) * r["V"][j]
            ax.fill_between(t, r["mu"] - d, r["mu"] + d, color=helpers.tint(c, 0.75), lw=0, zorder=1)
            ax.plot(t, r["mu"], color=helpers.INK2, lw=0.9, zorder=3)
            ax.plot(t, r["mu"] + d, color=c, lw=1.3, zorder=2)
            ax.plot(t, r["mu"] - d, color=c, lw=1.3, ls=dash, zorder=2)
            ax.text(0.03, 0.97, f"Component {j + 1}, {100 * r['fve'][j]:.0f}%", transform=ax.transAxes, ha="left",
                    va="top", fontsize=8.5, color=helpers.INK)
            if "psi" in r:
                b, se, pv = r["psi"][j], r["se"][j], r["wald_p"][j]
                ptxt = "$p < 0.001$" if pv < 0.001 else f"$p = {pv:.2f}$" if pv >= 0.01 else f"$p = {pv:.3f}$"
                ax.text(0.03, 0.83, f"OR {np.exp(b):.2f} ({np.exp(b - 1.96 * se):.2f} to "
                        f"{np.exp(b + 1.96 * se):.2f}), " + ptxt, transform=ax.transAxes, ha="left", va="top",
                        fontsize=7.5, color=helpers.INK2)
            ax.set_xlim(0, 1)
            ax.xaxis.set_major_locator(MultipleLocator(0.5))
            helpers.style(ax)
        axes[i, 0].set_ylabel(f"{lab}\n" + r"shifted curvature ($^\circ$/mm)", fontsize=8, color=helpers.INK2)
    axes[0, 0].set_ylim(lo - 0.05 * (hi - lo), hi + 0.45 * (hi - lo))  # room for the text at the top
    axes[0, 0].set_yticks([v for v in axes[0, 0].get_yticks() if lo <= v <= hi])  # no ticks in the text room
    axes[-1, k // 2].set_xlabel(T_LABEL, fontsize=8.5, color=helpers.INK2)
    key = [Line2D([], [], color=helpers.INK2, lw=0.9), Line2D([], [], color=helpers.INK, lw=1.3),
           Line2D([], [], color=helpers.INK, lw=1.3, ls=dash)]
    fig.legend(key, [r"mean $\mu(t)$", "score $+2$ SD", "score $-2$ SD"], loc="outside lower center", ncol=3,
               frameon=False, fontsize=8, handlelength=2.4)
    return helpers.save(fig, stem)


def component_colours():
    """Yellow (deepened, so thin lines show on white), purple and green (2026-12-10, user, for
    fig:results-fpca-components): of the five thesis colours the three most apart, also under simulated red-green
    colour blindness (smallest pairwise CIELAB difference 57, against 26 for purple, green and blue, which they replaced
    the same day; before that a deepened yellow, pink and purple)."""
    return (helpers.darken(helpers.SERIES[0], 0.12), helpers.ONE, helpers.PALETTE[2])


def draw_components(rows, stem):
    """One row per segment (2026-12-10, user: as the older baseline_fpca_scores figure, components on the left on top
    of each other and the OR per SD and p on the right on top of each other): left, the K eigenfunctions phi_k(t)
    overlaid, each in its own colour (component_colours); right, the OR per SD of each score with its Wald 95% CI in
    the colour of its component, under each component its name and share of the variation (in its colour, the key of
    the left panel) and the OR, CI and Wald p, and the LR test of the K scores (q = K) above the panel when the row
    holds "test". Later on 2026-12-10 (user: "fix all of them"): the legend of the left panel moved to the coloured
    labels on the right, which no longer run together.
    rows: {segment label: {"V", "fve", "psi", "se", "wald_p"[, "test"]}}."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    cols = component_colours()
    fig, axes = plt.subplots(len(rows), 2, figsize=(helpers.FIG_W, 2.85 * len(rows) + 0.2), squeeze=False,
                             width_ratios=(1.2, 1), constrained_layout=True)
    lo = min(np.exp(r["psi"] - 1.96 * r["se"]).min() for r in rows.values())
    hi = max(np.exp(r["psi"] + 1.96 * r["se"]).max() for r in rows.values())
    for i, (lab, r) in enumerate(rows.items()):
        ax = axes[i, 0]
        t = np.linspace(0, 1, r["V"].shape[1])
        ax.axhline(0, color=helpers.INK2, lw=0.5, ls=":")
        for j in range(len(r["fve"])):
            ax.plot(t, r["V"][j], color=cols[j % 3], lw=1.6)
        ax.set_xlim(0, 1)
        ax.set_ylabel(r"Eigenfunction $\phi_k(t)$", fontsize=8.5, color=helpers.INK2)
        ax.set_title(lab, fontsize=9, color=helpers.INK, loc="left")
        helpers.style(ax)
        ax = axes[i, 1]
        x = np.arange(len(r["psi"]))
        for j in x:
            b, se = r["psi"][j], r["se"][j]
            ax.errorbar([j], [np.exp(b)], yerr=[[np.exp(b) - np.exp(b - 1.96 * se)], [np.exp(b + 1.96 * se) - np.exp(b)]],
                        fmt="o", ms=5, lw=1.6, capsize=0, color=cols[j % 3])
        ax.set_xlim(-0.55, len(x) - 0.45)
        ax.set_ylim(min(lo, 0.8) / 1.15, max(hi, 1.25) * 1.15)
        helpers.or_axis(ax, "y")
        ax.set_xticks(x, [""] * len(x))
        ax.tick_params(axis="x", length=0)
        for j in x:
            b, se = r["psi"][j], r["se"][j]
            ax.annotate(f"Component {j + 1}\n{100 * r['fve'][j]:.0f}%", (j, 0), xycoords=("data", "axes fraction"),
                        xytext=(0, -4), textcoords="offset points", ha="center", va="top", fontsize=7,
                        color=helpers.darken(cols[j % 3], 0.15), linespacing=1.1)
            ax.annotate(f"OR {np.exp(b):.2f}\n({np.exp(b - 1.96 * se):.2f} to {np.exp(b + 1.96 * se):.2f})\n"
                        f"{p_text(r['wald_p'][j])}", (j, 0), xycoords=("data", "axes fraction"), xytext=(0, -24),
                        textcoords="offset points", ha="center", va="top", fontsize=6.5, color=helpers.INK2,
                        linespacing=1.15)
        ax.set_ylabel("Odds ratio per SD (95% CI)", fontsize=8.5, color=helpers.INK2)
        if "test" in r:
            ax.set_title(f"LR test of the {len(x)} scores: {p_text(r['test'][1])}", fontsize=8, color=helpers.INK2,
                         loc="left")
        helpers.style(ax)
    axes[-1, 0].set_xlabel(T_LABEL, fontsize=8.5, color=helpers.INK2)
    return helpers.save(fig, stem)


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
    participant (stratified on the model's participant outcome: bif_y, or plaque in any of the nine segments),
    repeated with seeds 0..repeats-1. Everything is standardised and fitted on the training folds; the same folds
    serve base and extended. Returns the measures per repeat."""
    start = start or {}
    res = {nm: {m: [] for m in ("base", "extended")} for nm in ("bifurcation", "curvature")}
    yb = B["bif_y"].to_numpy(float)
    yc, seg = C["y"].to_numpy(float), C["seg"].to_numpy()
    yp = C.groupby("id")["y"].max()
    for r in range(repeats):
        rng = np.random.default_rng(r)
        fb = person_folds(B["bif_y"], folds, rng).reindex(B.index).to_numpy()
        fc = C["id"].map(person_folds(yp, folds, rng)).to_numpy()
        for m in ("base", "extended"):
            pb, pc = np.empty(len(B)), np.empty(len(C))
            for k in range(folds):
                tr, te = fb != k, fb == k
                Xtr, _ = bif_design(B[tr], m)
                Xte, _ = bif_design(B[te], m, ref=B[tr])
                pb[te] = expit(Xte @ helpers.fit_glm(Xtr, yb[tr])["beta"])
                tr, te = fc != k, fc == k
                Xtr, _ = curv_design(C[tr], P, m)
                Xte, _ = curv_design(C[te], P, m, ref=C[tr])
                f = fit_glmm(Xtr, yc[tr], C["id"].to_numpy()[tr], nodes, theta0=start.get(m), se=False)
                pc[te] = marginal_risk(Xte, f["beta"], f["sigma"])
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
           f"Outcome: any plaque ({OUTCOME_LABEL}) at follow-up. Adjusted for: the six risk factors and log "
           "follow-up.\n",
           "## Participants and events\n",
           "| model | outcome | participants | rows | events (rows) | participants with the outcome |",
           "|---|---|---|---|---|---|"]
    for tag, lab in (("main", OUTCOME_LABEL),):
        nb, ne = out["n"][tag]["bifurcation"]
        rep.append(f"| bifurcation | {lab} | {count(nb)} | {count(nb)} | {count(ne)} | {count(ne)} |")
        npp, nr, nev, npev = out["n"][tag]["curvature"]
        rep.append(f"| curvature | {lab} | {count(npp)} | {count(nr)} | {count(nev)} | {count(npev)} |")
    rep.append(f"\nFollow-up of zero or less left out: bifurcation {count(out['left']['bifurcation'])}, curvature "
               f"{count(out['left']['curvature'])} participants.\n")
    C = S[S["seg"].isin(helpers.SEGS)]
    rep += ["Segment rows of the curvature model with the outcome, per segment (for the per-artery or "
            "per-segment question; a segment without events has no estimable intercept):\n",
            f"| segment | rows | {OUTCOME_LABEL} |", "|---|---|---|"]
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
        rep += coef_table(fits[key])
        rep.append("\n" + test_line(f"{nm.capitalize()} model, extended vs base", tests[key]) + "\n")
        if nm == "bifurcation":
            rep.append(wald_line(fits[key]["extended"], ("angle (per SD)", "|a| (per SD)")) + "\n")
    if "nodes" in out["checks"]:
        k1, k2, db, ds, dl = out["checks"]["nodes"]
        rep.append(f"Quadrature check, extended curvature model, {k1} vs {k2} nodes: max |Δβ| {db:.1e}, |Δs| {ds:.1e}, "
                   f"|Δ log-lik| {dl:.1e}.\n")

    rep += ["## Model checks of the extended main models\n",
            "Linearity: nonlinear term of a restricted cubic spline (knots at the 10th, 50th and 90th percentiles) "
            "added to one continuous covariate at a time, LR test against the extended model (q = 1). "
            "Collinearity: variance inflation factor (VIF).\n"]
    for nm, lab in (("bifurcation", "Bifurcation model"), ("curvature", "Curvature model")):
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

    rep.append("## Secondary: curvature by artery\n")
    rep += (coef_table(fits["curvature x artery"]) + ["\nEstimates only, no test.\n"] if "curvature x artery" in fits
            else ["Not fitted (no main curvature model).\n"])
    rep.append("## Secondary: curvature by segment\n")
    rep += (coef_table(fits["curvature x segment"]) + ["\nEstimates only, no test. Segment events in the table of the "
                                                       "study cohort above.\n"] if "curvature x segment" in fits
            else ["Not fitted (no main curvature model).\n"])
    rep.append("## Secondary: Mundlak split of curvature\n")
    rep += (coef_table(fits["Mundlak split"]) + ["\nBetween- and within-participant odds ratios; estimates only, no "
                                                 "test.\n"] if "Mundlak split" in fits
            else ["Not fitted (no main curvature model).\n"])
    if "profile other" in out:
        rep += profile_other_report(out["profile other"])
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


def geometry_estimates(out):
    """{(model, term): (log OR, SE)} of the geometry terms of the extended main models and the profile scores."""
    est = {}
    for nm, terms in (("bifurcation", ("angle (per SD)", "|a| (per SD)")), ("curvature", ("curvature (per SD)",))):
        f = out["fits"].get(f"main {nm}", {}).get("extended")
        for term in terms:
            if f is not None:
                j = f["names"].index(term)
                est[(nm, term)] = (f["beta"][j], f["se"][j])
    for seg, r in out.get("profile", {}).items():
        for j in range(len(r.get("psi", ()))):
            est[(f"{helpers.SEG_LABEL[seg]} profile", f"score {j + 1} (per SD)")] = (r["psi"][j], r["se"][j])
    return est


def geometry_ors(out):
    """{(model, term): OR (95% CI)} of geometry_estimates."""
    return {k: helpers.or_ci(b, se) for k, (b, se) in geometry_estimates(out).items()}


MODEL_LABEL = {"bifurcation": "Bifurcation model", "curvature": "Curvature model"}
TERM_LABEL = {"angle (per SD)": "Bifurcation angle", "|a| (per SD)": "LAD/LCx asymmetry $|a|$",
              "curvature (per SD)": "Curvature"}


def forest_rows(outs):
    """Tidy rows of the forest plot from {series label: run_models output}: (rows, heads). rows: (model, term, series,
    log OR, SE); heads: {model: {series: (note, LR p)}}, the note giving the participants or segments and how many
    developed plaque. The profile models get a heading only, no score rows (2026-12-10, user: the score ORs are in
    fig:results-fpca-components beside their eigenfunctions). 2026-12-10 (user: clearer figures): model and feature
    names written out, "with plaque" for "events", the counts and LR p of every series."""
    rows, heads = [], {}
    for w, out in outs.items():
        for (m, term), (b, se) in geometry_estimates(out).items():
            model = MODEL_LABEL.get(m) or "Profile model, " + m[0].lower() + m[1:].replace(" profile", "")
            if m in MODEL_LABEL:
                label = TERM_LABEL.get(term, term.replace(" (per SD)", "").capitalize())
                rows.append((model, label, w, b, se))
            if w in heads.get(model, {}):
                continue
            counts = out["n"].get("main", out["n"])  # s07 fit_design keeps the counts one level up
            if m == "bifurcation":
                n, e = counts["bifurcation"]
                note, test = f"{n:,} participants, {e:,} with plaque", out["tests"].get("main bifurcation")
            elif m == "curvature":
                n, e = counts["curvature"][1:3]
                note, test = f"{n:,} segments, {e:,} with plaque", out["tests"].get("main curvature")
            else:
                seg = next(s for s in out["profile"] if helpers.SEG_LABEL[s] in m)
                n, e = out["profile"][seg]["n"]
                note, test = f"{n:,} participants, {e:,} with plaque", out["tests"].get(f"profile {seg}")
            heads.setdefault(model, {})[w] = (note, test[1] if test else np.nan)
    return rows, heads


def plot_forest(outs, folder, name="association_forest"):
    """Forest plot of the geometry ORs per SD (forest_rows -> draw_forest): the main result (one series) or s07
    cross (two series)."""
    rows, heads = forest_rows(outs)
    if not rows:
        return []
    return draw_forest(rows, heads, Path(folder) / name)


def p_text(p):
    return "" if not np.isfinite(p) else ("$p < 0.001$" if p < 0.001 else f"$p$ = {p:.2g}" if p < 0.1 else
                                          f"$p$ = {p:.2f}")


OR_RANGE = (0.5, 2.0)  # the least OR axis of every forest plot, so the main and the cross-sectional ones share a scale


def draw_forest(rows, heads, stem):
    """ORs per SD with Wald 95% CI, one line per term under a bold model heading, with the participants or segments
    and how many developed plaque under it; beside the plot the OR (95% CI) of each row and the LR p of each model.
    A second series is drawn beside the first in TWO (its numbers too, in its colour), with a legend; each series
    then has its own count line and LR p. A model in heads with no rows (the profile models) is a block like the
    others, heading and counts only, with a grey pointer to its score ORs in the OR column (2026-12-10, user: the
    list under the axis looked "off and divided"; it replaced the empty rows that looked "weirdly empty"). Log OR
    axis, at least OR_RANGE. A term may be a tuple (feature, row label): the feature
    is then a sub-heading over its rows. heads: {model: {series: (note, LR p)}} (or {model: (note, LR p)} for one
    series). 2026-12-10 (user): one clean style, purple for one series, numbers beside the plot so the figure replaces
    tab:results-association; no title (the caption carries it). Later that day (user: "fix all of them"): every series
    gets its numbers, the models without rows get a line, one OR range."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.transforms import blended_transform_factory
    series = list(dict.fromkeys(r[2] for r in rows))
    colour = dict(zip(series, (helpers.ONE, helpers.darken(helpers.TWO, 0.25), helpers.darken(helpers.SERIES[0], 0.2))))
    heads = {m: (h if isinstance(h, dict) else {series[0]: h}) for m, h in heads.items()}
    many = len(series) > 1
    step, gap = (1.0, 0.0) if not many else (1.5, 0.6)  # two series: the rows further apart, the two lines 0.6 apart
    off = {w: (i - (len(series) - 1) / 2) * gap for i, w in enumerate(series)}
    lines, y = [], 0.0  # (y, text, kind, series): kind head, note, empty, sub, term, subterm
    ypos, pval = {}, []
    pointers = []  # (y, text): the OR column of a model without rows (profile models)
    for model in dict.fromkeys([r[0] for r in rows] + list(heads)):
        bare = not any(r[0] == model for r in rows)
        if bare and many:
            pointers.append((y, "Score odds ratios: beside their components"))
        lines.append((y, model, "head", None))
        if not many and model in heads and series[0] in heads[model]:
            pval.append((y, heads[model][series[0]][1], series[0]))
        y += 0.75
        for w in series:
            if w in heads.get(model, {}):
                note, p = heads[model][w]
                lines.append((y, f"{w}: {note}" if many else note, "note", w))
                if many:
                    pval.append((y, p, w))
                elif bare:
                    pointers.append((y, "Score odds ratios: beside their components"))
                y += 0.85
        sub = None
        terms = list(dict.fromkeys(r[1] for r in rows if r[0] == model))
        for term in terms:
            label, kind = term, "term"
            if isinstance(term, tuple):  # (feature, row label): the feature as a sub-heading, unless it names the model
                if term[0] != sub and term[0] != model:
                    lines.append((y, term[0], "sub", None))
                    y += 0.85
                sub, label, kind = term[0], term[1], "term" if term[0] == model else "subterm"
            y += (step - 1) / 2
            lines.append((y, label, kind, None))
            ypos[(model, term)] = y
            y += 1 + (step - 1) / 2
        y += 0.35
    below = 0.6 if many else 0.42  # inches
    height = 0.19 * y + 0.33 + below
    fig, ax = plt.subplots(figsize=(helpers.FIG_W, height))
    fig.subplots_adjust(left=0.31, right=0.64, top=1 - 0.2 / height, bottom=below / height)
    for w in series:
        pts = [(ypos[(m, t)] + off[w], b, se) for m, t, w_, b, se in rows if w_ == w and np.isfinite(se)]
        yy, b, se = map(np.array, zip(*pts))
        ax.errorbar(np.exp(b), yy, xerr=[np.exp(b) - np.exp(b - 1.96 * se), np.exp(b + 1.96 * se) - np.exp(b)],
                    fmt="o", ms=4, lw=1.0, capsize=0, color=colour[w], label=w)
    lo = min(np.exp(b - 1.96 * se) for *_, b, se in rows if np.isfinite(se))
    hi = max(np.exp(b + 1.96 * se) for *_, b, se in rows if np.isfinite(se))
    ax.set_xlim(min(lo * 0.95, OR_RANGE[0]), max(hi * 1.05, OR_RANGE[1]))
    helpers.or_axis(ax, "x")
    ax.set_ylim(y - 0.2, -0.6)
    ax.set_yticks([])
    helpers.style(ax)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Odds ratio per SD (95% CI)", fontsize=8.5, color=helpers.INK2)
    tr = blended_transform_factory(fig.transFigure, ax.transData)
    for yy, text, kind, w in lines:
        ax.text({"head": 0.02, "subterm": 0.06}.get(kind, 0.04), yy, text, transform=tr, ha="left", va="center",
                fontsize=8 if kind in ("head", "sub", "term", "subterm") else 7.5,
                fontweight="bold" if kind == "head" else "normal",
                color=colour[w] if kind == "note" and many else helpers.INK2 if kind in ("note", "empty") else helpers.INK)
    ax.text(0.67, -0.6, "Odds ratio (95% CI)", transform=tr, ha="left", va="bottom", fontsize=7.5, color=helpers.INK2)
    ax.text(0.985, -0.6, "LR test", transform=tr, ha="right", va="bottom", fontsize=7.5, color=helpers.INK2)
    for m, t, w, b, se in rows:
        if np.isfinite(se):
            ax.text(0.67, ypos[(m, t)] + off[w], f"{np.exp(b):.2f} ({np.exp(b - 1.96 * se):.2f} to "
                    f"{np.exp(b + 1.96 * se):.2f})", transform=tr, ha="left", va="center",
                    fontsize=7.5 if many else 8, color=colour[w] if many else helpers.INK)
    for yy, text in pointers:
        ax.text(0.67, yy, text, transform=tr, ha="left", va="center", fontsize=7.5, color=helpers.INK2,
                style="italic")
    for yy, p, w in pval:
        ax.text(0.985, yy, p_text(p), transform=tr, ha="right", va="center", fontsize=7.5 if many else 8,
                color=colour[w] if many else helpers.INK)
    if many:
        fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncol=len(series), fontsize=7.5,
                   frameon=False, bbox_to_anchor=(0.475, 0.0))
    return helpers.save(fig, stem)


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
    Xb, nb = bif_design(B, "extended")
    assert (Xb[:, nb.index("|a| (per SD)")] >= 0).all(), "|a| is not centred"
    Xm, nm = curv_design(C, P, "mundlak")
    Xe, _ = curv_design(C, P, "extended")
    assert np.allclose(Xm[:, -2] + Xm[:, -1], Xe[:, -1]), "mean + deviation = curvature"
    Xa, na = curv_design(C, P, "artery")
    assert np.allclose(Xa[:, -3:].sum(1), Xe[:, -1]), "one artery slope per row"
    Xs, _ = curv_design(C, P, "segment")
    assert np.allclose(Xs[:, -9:].sum(1), Xe[:, -1]), "one segment slope per row"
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
    assert set(out["tests"]) == {"main bifurcation", "main curvature"}, out["tests"]
    assert {m for m, _ in geometry_estimates(out)} == {"bifurcation", "curvature"}
    with np.errstate(over="ignore"):  # separated segments in the tiny synthetic cohort
        out["cv"] = cross_validate(C, P, B, folds=3, repeats=2, nodes=10)
        out["cv folds"] = (3, 2)
        assert all(len(v) == 2 for d in out["cv"].values() for v in d.values())
        assert set(out["cv"]) == {"bifurcation", "curvature"}, out["cv"].keys()
        text = report(out, C)
    for sec in ("## Main models", "## Secondary: curvature by artery", "## Secondary: curvature by segment",
                "## Secondary: Mundlak split", "Bifurcation model, extended",
                "## Model checks of the extended main models", "## Added predictive value (cross-validation)",
                "Wald p per feature"):
        assert sec in text, sec
    for sec in ("interaction",):
        assert sec not in text, sec
    with tempfile.TemporaryDirectory() as d:
        assert all(f.stat().st_size > 0 for f in plot_forest({"Longitudinal": out}, d))
    G = pd.DataFrame([{"id": i, "seg": s, **{f"g{j}": v for j, v in enumerate(rng.normal(size=helpers.GRID_N))}}
                      for s in helpers.SEGS for i in C["id"].unique()])
    with np.errstate(over="ignore"):
        og = run_models(P, S, nodes=10, G=G)
    assert set(og["profile"]) == set(PROFILE_SEGS) and set(og["profile other"]) == set(OTHER_PROFILE_SEGS)
    assert not any(t.startswith("profile") and t.split()[-1] in OTHER_PROFILE_SEGS for t in og["tests"]), og["tests"]
    assert "## Secondary: curvature profile in the other segments" in report(og, C)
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
        assert len(plot_profiles(prof, d)) == 6  # profile_beta, profile_components and profile_modes, pdf and png
        other = {s: r for s in OTHER_PROFILE_SEGS} | {"mcx": {"n": (3, 1), "missing": m}}
        files = plot_profiles(prof, d, other=other)
        assert len(files) == 6 and not list(Path(d).glob("profile_beta_*")), files  # still one beta(t) file
    text = "\n".join(profile_other_report(other))
    assert "FVE" in text and "beta(t): the band" in text and "Not fitted" in text and "LR" not in text, text
    assert len(OTHER_PROFILE_SEGS) == 7 and not set(OTHER_PROFILE_SEGS) & set(PROFILE_SEGS)


# ---------------------------------------------------------------- main

def main_models():
    ap = argparse.ArgumentParser(description=DOC_MODELS, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated recovery and plumbing checks, no data")
    ap.add_argument("--rows", default=None, help="folder of the saved feature rows (cohort_tables --rows)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "association_models.md"))
    ap.add_argument("--nodes", type=int, default=30)
    ap.add_argument("--folds", type=int, default=10, help="cross-validation folds (split by participant)")
    ap.add_argument("--repeats", type=int, default=50, help="cross-validation repeats; 0 skips it")
    ap.add_argument("--profiles", default=None, help="folder of profile_grids.csv (s05 profiles); none skips the "
                                                     "curvature profile models")
    args = ap.parse_args()
    if args.check:
        check_models()
        return
    from helpers import OUT_DIR
    bl, fu = helpers.cohort_sheets()
    out, curv = fit_cohort(bl, fu, args.rows or Path(OUT_DIR) / "cohort_tables", args.profiles, args)
    text = report(out, curv, __file__)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    print("figures:", ", ".join(str(f) for f in plot_forest({"Longitudinal": out}, Path(args.out).parent)))
    if "profile" in out:
        print("figures:", ", ".join(str(f) for f in plot_profiles(out["profile"], Path(args.out).parent,
                                                                    other=out.get("profile other"))))


def fit_cohort(bl, fu, rows, profiles, args):
    """(run_models output with its cross-validation, curvature rows) of the plaque-free cohort (helpers.cohort)."""
    have, F = helpers.load_rows(Path(rows))
    _, P, S = helpers.cohort(bl, fu, have, F)
    G = (pd.read_csv(Path(profiles) / "profile_grids.csv", dtype={"id": str}) if profiles else None)
    out = run_models(P, S, args.nodes, G)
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
