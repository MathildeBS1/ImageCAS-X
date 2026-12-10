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

Proportional odds (2026-12-09, user, after seeing |a| null for any plaque and significant for mild or worse; post hoc,
appendix at most): one cumulative logit model per setting on the worst grade of the pLAD and pLCx, none < minimal <
mild < moderate or worse, P(grade >= k) = expit(alpha_k + x'beta), k = 1, 2, 3, with the covariates of the
bifurcation model (no intercept column). One OR per SD for the angle and |a| over all cut points; LR test q = 2 against
the risk factors. Whether the geometry effect changes with severity: the partial proportional odds model gives the
angle and |a| their own slope at each cut point, an OR at minimal or worse, mild or worse and moderate or worse, and an
LR test of proportional odds for the geometry, q = 4 (the likelihood ratio version of Brant's test, for these two
terms only). Plaque cohort: participants with any plaque in the pLAD or pLCx at BL left out, so every grade is new.
Fitted when every grade holds at least MIN_CELL participants. Report section and plot bifurcation_questions_ordinal.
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
from helpers import BIF_SEGS, MODERATE
from scipy.optimize import minimize
from scipy.special import expit

MODELS = {"extended": ("Bifurcation model", ["angle (per SD)", "|a| (per SD)"]),
          "signed": ("Interaction model", ["angle (per SD)", "|a| (per SD)", "signed a (per SD)", "angle x signed a"])}

GEOMETRY = MODELS["extended"][1]

CUTS = {1: "minimal or worse", helpers.MILD: "mild or worse", MODERATE: "moderate or worse"}  # cut points k

LEVELS = ("none", "minimal", "mild", "moderate or worse")  # worst grade of the pLAD and pLCx, capped at moderate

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
    g = R.max(axis=1).clip(upper=MODERATE).where(R.notna().all(axis=1))
    g[D["clean"] == 1] = 0.0
    F = FA.assign(id=FA["id"].astype(str)).drop_duplicates("id").set_index("id")
    B = D.assign(bif_y=y, grade=g, years=np.nan).join(F[["angle", "asym"]], how="inner")
    return B.dropna(subset=["angle", "asym", "bif_y"])


def cohort_rows(bl, fu, have, F, which, rank, below=False):
    """The bifurcation rows of s06 in the cohort which, outcome graded rank or worse at FU; below leaves out the
    participants whose pLAD or pLCx is graded rank or worse at BL. grade: the worst FU grade of the two, capped at
    moderate (both graded, as bif_y)."""
    _, P, S = helpers.cohort(bl, fu, have, F, which, min_rank=rank)
    _, B, _ = s06.analysis_rows(P, S)
    B = B.assign(grade=helpers.ranks(fu.loc[B.index], BIF_SEGS).max(axis=1).clip(upper=MODERATE))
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


def _ordinal_eta(theta, X, Z, K):
    """n x K linear predictors of P(grade >= k): alpha_k + X beta, plus Z gamma_k at the cut points after the first."""
    p = X.shape[1]
    eta = theta[:K][None, :] + (X @ theta[K:K + p])[:, None]
    if Z.shape[1]:
        eta[:, 1:] += Z @ theta[K + p:].reshape(K - 1, Z.shape[1]).T
    return eta


def _ordinal_nll(theta, X, Z, g, K):
    """Negative log-likelihood of the cumulative logit model and its gradient."""
    S = expit(_ordinal_eta(theta, X, Z, K))
    Sx = np.hstack([np.ones((len(g), 1)), S, np.zeros((len(g), 1))])  # Sx[:, c] = P(grade >= c)
    i = np.arange(len(g))
    P = np.maximum(Sx[i, g] - Sx[i, g + 1], 1e-300)
    ks = np.arange(1, K + 1)
    W = ((g[:, None] == ks).astype(float) - (g[:, None] + 1 == ks)) * S * (1 - S) / P[:, None]
    grad = np.concatenate([W.sum(0), X.T @ W.sum(1), (W[:, 1:].T @ Z).ravel()])
    return -float(np.log(P).sum()), -grad


def fit_ordinal(X, g, free=()):
    """Cumulative logit model P(grade >= k) = expit(alpha_k + X beta), k = 1..K, for integer grades 0..K (an OR > 1
    means higher grades). free: column indices of X with their own slope at every cut point (partial proportional
    odds), stored as the change from the first cut point. Wald covariance from the Hessian (central differences of
    the gradient)."""
    g = np.asarray(g, int)
    K = int(g.max())
    Z = X[:, list(free)]
    cum = np.array([(g >= k).mean() for k in range(1, K + 1)])
    x0 = np.concatenate([np.log(cum / (1 - cum)), np.zeros(X.shape[1] + (K - 1) * Z.shape[1])])
    r = minimize(_ordinal_nll, x0, args=(X, Z, g, K), jac=True, method="BFGS", options={"gtol": 1e-8, "maxiter": 2000})
    h = 1e-5
    H = np.array([(_ordinal_nll(r.x + h * e, X, Z, g, K)[1] - _ordinal_nll(r.x - h * e, X, Z, g, K)[1]) / (2 * h)
                  for e in np.eye(len(r.x))])
    cov = np.linalg.pinv((H + H.T) / 2)
    S = expit(_ordinal_eta(r.x, X, Z, K))
    ok = bool(np.all(np.diff(S, axis=1) <= 1e-12))  # cumulative probabilities do not cross
    return {"theta": r.x, "cov": cov, "ll": -r.fun, "K": K, "p": X.shape[1], "free": list(free), "ok": ok}


def slope(f, j, k):
    """(beta, SE) of column j at cut point k (1..K) of an ordinal fit."""
    c = np.zeros(len(f["theta"]))
    c[f["K"] + j] = 1.0
    if j in f["free"] and k > 1:
        c[f["K"] + f["p"] + (k - 2) * len(f["free"]) + f["free"].index(j)] = 1.0
    return float(c @ f["theta"]), float(np.sqrt(max(c @ f["cov"] @ c, 0.0)))


def fit_grades(B, followup):
    """Proportional odds and partial proportional odds models of one setting: counts per grade, the geometry ORs
    and the two LR tests (q = 2 against the risk factors; q = 4 for proportional odds of the geometry)."""
    g = B["grade"].dropna()
    B = B.loc[g.index]
    out = {"counts": [int((g == v).sum()) for v in range(len(LEVELS))]}
    if min(out["counts"]) < helpers.MIN_CELL:
        return out
    fits = {}
    for m in ("base", "extended"):
        X, names = design(B, m, followup)
        X, names = X[:, 1:], names[1:]  # the cut points take the intercept
        fits[m] = fit_ordinal(X, g.to_numpy())
    cols = [names.index(t) for t in GEOMETRY]
    fits["partial"] = fit_ordinal(X, g.to_numpy(), free=cols)
    out["po"] = {t: slope(fits["extended"], j, 1) for t, j in zip(GEOMETRY, cols)}
    out["cuts"] = {t: {k: slope(fits["partial"], j, k) for k in CUTS} for t, j in zip(GEOMETRY, cols)}
    out["p po"] = helpers.lr_test(fits["base"], fits["extended"], 2)[1]
    out["p partial"] = helpers.lr_test(fits["extended"], fits["partial"], 2 * len(cols))[1]
    out["crossing"] = not fits["partial"]["ok"]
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


def plot_grades(res, path):
    """Angle (left) and |a| (right): per setting a header row (counts per grade, proportional odds p) and the OR
    per SD at each cut point (partial model) and over all of them (proportional odds), Wald 95% CI, log axis."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    from figure_colours import INK, INK2
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 4.4), constrained_layout=True)
    for ax, t in zip(axes, GEOMETRY):
        labels, bold, pts = [], [], []
        for q in QUESTIONS:
            r = res[q]
            head = f"{QUESTIONS[q]}\n" + " / ".join(str(c) for c in r["counts"])
            head += f", PO test p = {r['p partial']:.2g}" if "po" in r else ", too few"
            labels.append(head.replace("→", r"$\rightarrow$"))
            bold.append(True)
            for k, name in CUTS.items():
                labels.append(name)
                bold.append(False)
                if "po" in r:
                    pts.append((len(labels) - 1, *r["cuts"][t][k], "o"))
            labels.append("proportional odds")
            bold.append(False)
            if "po" in r:
                pts.append((len(labels) - 1, *r["po"][t], "D"))
        ok = [(y, b, se, mk) for y, b, se, mk in pts if np.isfinite(se) and se < 20]
        for y, b, se, mk in ok:
            ax.errorbar(np.exp(b), y, xerr=[[np.exp(b) - np.exp(b - 1.96 * se)], [np.exp(b + 1.96 * se) - np.exp(b)]],
                        fmt=mk, ms=3.5, lw=1.0, capsize=0, color=INK)
        ax.axvline(1, color=INK2, lw=0.8)
        ax.set_xscale("log")
        lo_x = min([np.exp(b - 1.96 * se) for _, b, se, _ in ok] + [0.5]) / 1.15
        hi_x = max([np.exp(b + 1.96 * se) for _, b, se, _ in ok] + [2.0]) * 1.15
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
        ax.set_title(TERM_LABEL[t], fontsize=8.5, color=INK)
        helpers.style(ax)
    fig.suptitle("Worst grade in the proximal LAD or LCx (none / minimal / mild / moderate or worse)",
                 fontsize=9, color=INK)
    files = [Path(f"{path}.pdf"), Path(f"{path}.png")]
    fig.savefig(files[0], bbox_inches="tight")
    fig.savefig(files[1], dpi=200, bbox_inches="tight")
    plt.close(fig)
    return files


def report_grades(res):
    L = ["## Proportional odds: worst grade in the pLAD or pLCx\n",
         "Post hoc (2026-12-09). Cumulative logit model on none < minimal < mild < moderate or worse, covariates of "
         "the bifurcation model. Proportional odds: one OR per SD over all cut points, LR test q = 2 against the risk "
         "factors. Partial proportional odds: the angle and |a| with their own OR at each cut point; LR test of "
         "proportional odds for the geometry, q = 4. Plaque cohort: participants with plaque in the pLAD or pLCx at "
         "baseline left out. Plot: bifurcation_questions_ordinal (.pdf, .png).\n"]
    rows = []
    for q, r in res.items():
        po = [helpers.or_ci(*r["po"][t]) if "po" in r else "" for t in GEOMETRY]
        rows.append((QUESTIONS[q], *r["counts"], *po,
                     f"{r['p po']:.3g}" if "po" in r else "too few in a grade",
                     f"{r['p partial']:.3g}" if "po" in r else ""))
    L += helpers.md_table(["setting", *LEVELS, *[f"{t}, proportional odds" for t in GEOMETRY], "LR p (q = 2)",
                           "proportional odds p (q = 4)"], rows)
    rows = [(QUESTIONS[q], t, *[helpers.or_ci(*r["cuts"][t][k]) for k in CUTS])
            for q, r in res.items() if "po" in r for t in GEOMETRY]
    L += ["Partial proportional odds, OR per SD at each cut point:\n"]
    L += helpers.md_table(["setting", "term", *CUTS.values()], rows)
    crossing = [QUESTIONS[q] for q, r in res.items() if r.get("crossing")]
    if crossing:
        L += [f"Cumulative probabilities cross in the partial model ({'; '.join(crossing)}): read its ORs with care.\n"]
    return L


def report(res, grades=None):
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
    if grades is not None:
        L += report_grades(grades)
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


def _simulated_grades(rng, slopes, n=3000):
    """_simulated rows with a grade 0..3 from a cumulative logit model; slopes: the |a| log OR at each cut point."""
    B = _simulated(rng, n=n)
    x = B["asym"].abs() / B["asym"].abs().std()
    U = rng.random(n)
    S = np.column_stack([expit(a + b * x) for a, b in zip((-0.5, -1.5, -2.5), slopes)])
    B["grade"] = (U[:, None] < S).sum(axis=1).astype(float)
    return B


def check():
    rng = np.random.default_rng(6)
    X = rng.normal(size=(800, 2))
    y = (rng.random(800) < expit(-0.3 + X @ [0.6, -0.4])).astype(float)
    o, b = fit_ordinal(X, y), helpers.fit_glm(np.column_stack([np.ones(800), X]), y)
    assert np.allclose(o["theta"], b["beta"], atol=1e-5) and abs(o["ll"] - b["ll"]) < 1e-6  # K = 1 is the logit
    assert np.allclose(np.sqrt(np.diag(o["cov"])), b["se"], rtol=1e-3)
    r = fit_grades(_simulated_grades(rng, (0.4, 0.4, 0.4)), True)
    b, se = r["po"]["|a| (per SD)"]
    assert abs(b - 0.4) < 4 * se and r["p po"] < 1e-3, (b, se)
    assert all(abs(r["cuts"]["|a| (per SD)"][k][0] - 0.4) < 4 * r["cuts"]["|a| (per SD)"][k][1] for k in CUTS)
    r = fit_grades(_simulated_grades(rng, (0.0, 0.4, 0.9)), True)
    assert r["p partial"] < 0.01, r["p partial"]  # the effect grows with severity
    assert r["cuts"]["|a| (per SD)"][MODERATE][0] > r["cuts"]["|a| (per SD)"][1][0]
    few = _simulated_grades(rng, (0.4, 0.4, 0.4), n=60)
    assert "po" not in fit_grades(few.assign(grade=few["grade"].clip(upper=2)), True)
    grades = {q: fit_grades(_simulated_grades(rng, (0.2, 0.4, 0.6)), q != "cross") for q in QUESTIONS}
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
    assert B["grade"].between(0, MODERATE).all()
    text = report(res, grades)
    assert text.count("## ") == 4 and "Interaction model" in text and "Partial proportional odds" in text
    with tempfile.TemporaryDirectory() as d:
        for o in OUTCOMES:
            assert all(f.stat().st_size > 0 for f in plot(res[o], o, Path(d) / f"bifurcation_questions_{o}"))
        assert all(f.stat().st_size > 0 for f in plot_grades(grades, Path(d) / "bifurcation_questions_ordinal"))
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
    grades = {"cross": fit_grades(cross_rows(bl, have_bl, FA, 1), False),
              "free": fit_grades(cohort_rows(bl, fu, have_free, F_free, "plaque_free", 1), True),
              "plaque": fit_grades(cohort_rows(bl, fu, have_pl, F_pl, "plaque", 1, below=True), True)}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    text = report(res, grades)
    out.write_text(text, encoding="utf-8")
    files = [f for o in OUTCOMES for f in plot(res[o], o, out.with_name(f"bifurcation_questions_{o}"))]
    files += plot_grades(grades, out.with_name("bifurcation_questions_ordinal"))
    print(text)
    print(f"written to {out}; figures: {', '.join(str(f) for f in files)}")


if __name__ == "__main__":
    sys.exit(main())
