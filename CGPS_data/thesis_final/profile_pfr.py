"""Penalised functional regression (PFR) of the pLAD and mLAD curvature profile: press play on the server.

    python CGPS_data/thesis_final/profile_pfr.py [--folds 10] [--repeats 50]
    python CGPS_data/thesis_final/profile_pfr.py --check    # simulated data, needs no data

Written 2026-12-16 (user: "make penalised functional regression for the two segments give me all plots and outcomes
needed. make it a file on its own to run"; plan zippy-herding-star). Exploratory, not prespecified (run after the
outcome was seen). In run_all.sh since 2026-12-16 (user: every number of the chapters and the appendix in run_all;
Appendix app:secondary-pfr).

The model of Goldsmith et al. 2011 (refund::pfr with lf()): logit P(y = 1) = base + int X(t) beta(t) dt, beta(t) a
cubic B-spline with N_BASIS functions and a second-order difference penalty lambda b'Sb (P-spline, Eilers and Marx
1996; unpenalised: beta(t) linear; in version A constrained to average zero over t, see version_basis), lambda chosen by the Laplace-approximate REML (Wood 2011). The integral uses the
weights 1/GRID_N of s06.profile_beta, so beta(t) is on the scale of the FPCA beta(t). Per segment of s06.PROFILE_SEGS,
on the rows and curves of the thesis profile model (s06.profile_rows, any plaque), two versions (user, 2026-12-16):
  A  shifted   each curve shifted by its own mean; base = s06.profile_base (six risk factors, log follow-up and the
               average curvature T per SD); compared with s06.profile_fit (FPCA, K = 3).
  B  raw       the raw curve; base = intercept + six risk factors + log follow-up (no T); compared with
               profile_noshift.noshift_fit.
Curves are centred on their mean over participants (the training folds in cross-validation). Per fit: lambda, the
effective df of beta(t), the Wood (2013) Wald test of beta(t) = 0 (rank r = round(edf), on the fitted values of the
term), beta(t) with its Bayesian pointwise SE and a simultaneous 95% band (95th percentile of max |beta - beta_hat| / se
over N_DRAW draws from the Bayesian posterior; Ruppert, Wand and Carroll 2003), the mean of beta(t) and the OR per SD of
the fitted functional term (descriptive; at least 1 by construction). Added predictive value per participant as
s06.profile_cv: the same folds (s06.person_folds, seeds 0..repeats-1), everything (standardisation, centring, lambda,
fit) refitted in each training fold; s06.measures; FPCA on the same folds beside it.

Inputs, found by themselves under helpers.OUT_DIR (as profile_beta_nine.py): the newest <date>/cohort_tables and the
newest <date>/profile_grids/profile_grids.csv holding the pLAD and mLAD. Writes (--out, default results/<today>) pfr.md, pfr_beta.pdf/png
(beta(t), rows A and B, columns pLAD and mLAD, the FPCA beta(t) dashed), pfr_smoothing.pdf/png (REML criterion against
log lambda, chosen lambda marked) and pfr_cv.pdf/png (difference in C and Brier score and the calibration slope of the
extended model, mean and 2.5-97.5 percentiles over repeats). Aggregates only (n and events as helpers.count).
"""

import argparse
import sys
import tempfile
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import BSpline
from scipy.optimize import minimize_scalar
from scipy.special import expit
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helpers  # noqa: E402
import profile_beta_nine  # noqa: E402
import profile_noshift  # noqa: E402
import s06_association_prediction as s06  # noqa: E402

N_BASIS, N_DRAW = 20, 10000
LOG_LAMBDA = np.linspace(-6, 14, 21)  # the grid of log lambda before the refinement
VERSIONS = {"A": "shifted curve, average curvature in the base", "B": "raw curve, no average curvature"}


# ---------------------------------------------------------------- the model

def basis(n=N_BASIS, grid=helpers.GRID_N):
    """(B, S): cubic B-splines on equally spaced knots over t in [0, 1] at the grid points (grid x n), and the
    second-order difference penalty S = D'D (n x n)."""
    h = 1 / (n - 3)
    knots = np.linspace(-3 * h, 1 + 3 * h, n + 4)
    x = np.clip(np.linspace(0, 1, grid), knots[3], knots[n])  # the ends inside the knots despite rounding
    B = BSpline.design_matrix(x, knots, 3).toarray()
    D = np.diff(np.eye(n), 2, axis=0)
    return B, D.T @ D


def version_basis(version):
    """(B, S) of the version. A: the shifted curves sum to zero, so a constant beta(t) has no effect; beta(t) is
    constrained to average zero over the grid (as the FPCA beta(t) of s06), by B Q with Q the complement of B'1."""
    B, S = basis()
    if version == "B":
        return B, S
    Q = np.linalg.qr(B.sum(axis=0)[:, None], mode="complete")[0][:, 1:]
    return B @ Q, Q.T @ S @ Q


def centred(X, version, ref=None):
    """The curves of version A (each shifted by its own mean) or B (raw), centred on the mean curve of ref (default X;
    the training folds in cross-validation)."""
    ref = X if ref is None else ref
    if version == "A":
        X, ref = X - X.mean(axis=1, keepdims=True), ref - ref.mean(axis=1, keepdims=True)
    return X - ref.mean(axis=0)


def base_design(P, R, version, ref=None):
    """Base design of version A (s06.profile_base) or B (intercept, six risk factors and log follow-up)."""
    if version == "A":
        return s06.profile_base(P, R, ref)
    ref = R if ref is None else ref
    return np.column_stack([np.ones(len(R)), s06.risk_columns(P.loc[R["id"]], P.loc[ref["id"]]).to_numpy(float)])


def penalised_fit(X, y, Sp, w=None, tol=1e-9):
    """Penalised logistic regression by Newton steps (penalty b'Sp b). Returns coefficients, H = X'WX and the
    log-likelihood."""
    w = np.zeros(X.shape[1]) if w is None else w.copy()
    for _ in range(100):
        p = expit(X @ w)
        H = X.T @ (X * (p * (1 - p))[:, None])
        step = np.linalg.solve(H + Sp, X.T @ (y - p) - Sp @ w)
        w += step
        if np.abs(step).max() < tol:
            break
    eta = X @ w
    p = expit(eta)
    return {"beta": w, "H": X.T @ (X * (p * (1 - p))[:, None]), "ll": float(np.sum(y * eta - np.logaddexp(0, eta)))}


def laml(f, Sp, rank, lam):
    """Laplace-approximate REML (Wood 2011, eq. 3, scale 1), up to a constant that does not depend on lambda."""
    b = f["beta"]
    return f["ll"] - 0.5 * b @ Sp @ b + 0.5 * rank * np.log(lam) - 0.5 * np.linalg.slogdet(f["H"] + Sp)[1]


def pfr_fit(X0, Z, y, S, full=True, seed=0):
    """The PFR: design [X0, Z] (Z: the curves times the basis and the weights), penalty lambda S on the Z block, lambda
    by the REML criterion over LOG_LAMBDA, refined. full=False stops after the fit (cross-validation)."""
    p0, nb = X0.shape[1], Z.shape[1]
    Xd = np.column_stack([X0, Z])
    rank = int(np.sum(np.linalg.eigvalsh(S) > 1e-8 * np.abs(S).max()))

    def Sp(lam):
        out = np.zeros((p0 + nb, p0 + nb))
        out[p0:, p0:] = lam * S
        return out

    def crit(ll, start=None):
        lam = np.exp(ll)
        f = penalised_fit(Xd, y, Sp(lam), start)
        return laml(f, Sp(lam), rank, lam), f

    path, start = [], None
    for ll in LOG_LAMBDA:
        v, f = crit(ll, start)
        path.append(v)
        start = f["beta"]
    j = int(np.argmax(path))
    lo, hi = LOG_LAMBDA[max(j - 1, 0)], LOG_LAMBDA[min(j + 1, len(LOG_LAMBDA) - 1)]
    opt = minimize_scalar(lambda ll: -crit(ll, start)[0], bounds=(lo, hi), method="bounded",
                          options={"xatol": 1e-3})
    lam = float(np.exp(opt.x))
    f = penalised_fit(Xd, y, Sp(lam), start)
    out = {"beta": f["beta"], "lambda": lam}
    if not full:
        return out
    Vb = np.linalg.inv(f["H"] + Sp(lam))
    F = Vb @ f["H"]
    edf = float(np.trace(F[p0:, p0:]))
    b, V = f["beta"][p0:], Vb[p0:, p0:]
    # Wood (2013) Wald test on the fitted values of the term: Z = QR, test R b with covariance R V R', rank-r
    # pseudo-inverse
    R = np.linalg.qr(Z, mode="r")
    Rb, RV = R @ b, R @ V @ R.T
    ev, U = np.linalg.eigh(RV)
    r = max(1, int(round(edf)))
    keep = np.argsort(ev)[::-1][:r]
    stat = float(np.sum((U[:, keep].T @ Rb) ** 2 / ev[keep]))
    eta_f = Z @ b
    return out | {"p0": p0, "Vb": V, "edf": edf, "test": (stat, float(chi2.sf(stat, r)), r), "ll": f["ll"],
                  "or_sd": float(np.exp(eta_f.std(ddof=1))), "path": (LOG_LAMBDA.copy(), np.array(path)),
                  "laml": -opt.fun, "seed": seed}


def beta_curve(fit, B, seed=0):
    """beta(t) on the grid, its pointwise SE and the simultaneous 95% band (simulated from the posterior)."""
    b, V = fit["beta"][fit["p0"]:], fit["Vb"]
    beta = B @ b
    se = np.sqrt(np.clip(np.einsum("jk,kl,jl->j", B, V, B), 1e-300, None))
    L = np.linalg.cholesky(V + 1e-12 * np.eye(len(V)) * np.trace(V))
    dev = B @ (L @ np.random.default_rng(seed).standard_normal((len(V), N_DRAW)))
    m = np.quantile(np.abs(dev / se[:, None]).max(axis=0), 0.95)
    return beta, se, (beta - m * se, beta + m * se), float(m)


def z_block(Xc, B):
    return Xc @ B / helpers.GRID_N


def fit_version(P, R, X, version, boot=helpers.BOOT):
    """One segment, one version: the PFR and its FPCA counterpart on the same rows."""
    y = R["y"].to_numpy(float)
    res = {"n": (len(R), int(y.sum()))}
    if not s06.enough(y) or len(R) <= helpers.K:
        return res
    B, S = version_basis(version)
    f = pfr_fit(base_design(P, R, version), z_block(centred(X, version), B), y, S)
    beta, se, band, m = beta_curve(f, B)
    fp = s06.profile_fit(P, R, X, boot=boot) if version == "A" else profile_noshift.noshift_fit(P, R, X, boot=boot)
    return res | f | {"beta": beta, "beta_se": se, "band": band, "band_mult": m, "fpca": fp}


# ---------------------------------------------------------------- added predictive value

def pfr_cv(P, R, X, version, folds=10, repeats=50):
    """Held-out risks of the base and the PFR extended model by folds-fold cross-validation split by participant,
    the folds of s06.profile_cv; standardisation, centring, lambda and fit from the training folds. Measures per
    repeat."""
    y = R["y"].to_numpy(float)
    yp = pd.Series(y, index=R["id"].to_numpy())
    B, S = version_basis(version)
    res = {m: [] for m in ("base", "extended")}
    for r in range(repeats):
        f = R["id"].map(s06.person_folds(yp, folds, np.random.default_rng(r))).to_numpy()
        p = {m: np.empty(len(R)) for m in res}
        for j in range(folds):
            tr, te = f != j, f == j
            Xtr, Xte = base_design(P, R[tr], version, R[tr]), base_design(P, R[te], version, R[tr])
            p["base"][te] = expit(Xte @ helpers.fit_glm(Xtr, y[tr])["beta"])
            Ztr, Zte = z_block(centred(X[tr], version), B), z_block(centred(X[te], version, X[tr]), B)
            b = pfr_fit(Xtr, Ztr, y[tr], S, full=False)["beta"]
            p["extended"][te] = expit(np.column_stack([Xte, Zte]) @ b)
        for m in res:
            res[m].append(s06.measures(y, p[m]))
    return res


def fpca_raw_cv(P, R, X, folds=10, repeats=50, k=None):
    """profile_noshift's FPCA model (version B) on the folds of s06.profile_cv: FPCA of the raw curves and the base
    refitted in each training fold, held-out curves scored on the training components."""
    k = helpers.K if k is None else k
    y = R["y"].to_numpy(float)
    yp = pd.Series(y, index=R["id"].to_numpy())
    res = {m: [] for m in ("base", "extended")}
    for r in range(repeats):
        f = R["id"].map(s06.person_folds(yp, folds, np.random.default_rng(r))).to_numpy()
        p = {m: np.empty(len(R)) for m in res}
        for j in range(folds):
            tr, te = f != j, f == j
            Xtr, Xte = base_design(P, R[tr], "B", R[tr]), base_design(P, R[te], "B", R[tr])
            p["base"][te] = expit(Xte @ helpers.fit_glm(Xtr, y[tr])["beta"])
            mu, V, lam, _, Ztr = profile_noshift.fpca_raw(X[tr], k)
            Zte = (X[te] - mu) @ V.T / np.sqrt(lam)
            b = helpers.fit_glm(np.column_stack([Xtr, Ztr]), y[tr])["beta"]
            p["extended"][te] = expit(np.column_stack([Xte, Zte]) @ b)
        for m in res:
            res[m].append(s06.measures(y, p[m]))
    return res


def run_cv(P, R, X, folds, repeats):
    """{version: {"PFR": measures, "FPCA": measures}} on the same folds."""
    return {"A": {"PFR": pfr_cv(P, R, X, "A", folds, repeats), "FPCA": s06.profile_cv(P, R, X, folds, repeats)},
            "B": {"PFR": pfr_cv(P, R, X, "B", folds, repeats), "FPCA": fpca_raw_cv(P, R, X, folds, repeats)}}


# ---------------------------------------------------------------- report and figures

def report(res, folds, repeats):
    L = ["# Penalised functional regression of the curvature profile (exploratory)", "",
         "Not prespecified; run after the outcome was seen. Outcome any plaque (minimal or worse) in the segment. "
         f"beta(t): cubic B-spline, {N_BASIS} functions, second-order difference penalty, lambda by Laplace REML. "
         "Test of beta(t) = 0: Wood (2013) Wald test, rank r = round(edf). Band: simultaneous 95%, Bayesian "
         f"posterior, {N_DRAW} draws. OR per SD of the functional term: exp(SD of int X(t) beta_hat(t) dt), "
         "descriptive and at least 1 by construction. FPCA: the same rows with K = "
         f"{helpers.K} (A: s06.profile_fit, B: profile_noshift.noshift_fit).", "",
         "Versions: " + "; ".join(f"{v}, {lab}" for v, lab in VERSIONS.items()) + ".", ""]
    for seg, r in res.items():
        L += [f"## {helpers.SEG_LABEL[seg]}", ""]
        n, e = r["fits"]["A"]["n"]
        L += [f"{helpers.count(n)} participants, {helpers.count(e)} with the outcome in the segment.", ""]
        rows = []
        for v in VERSIONS:
            f = r["fits"][v]
            if "test" not in f:
                L += [f"Version {v} not fitted: fewer than {helpers.MIN_CELL} events or non-events.", ""]
                continue
            stat, p, rk = f["test"]
            fp = f["fpca"]
            rows.append((v, f"{np.log(f['lambda']):.2f}", f"{f['edf']:.2f}", f"{stat:.2f} (r = {rk})", f"{p:.3g}",
                         f"{f['or_sd']:.2f}", f"{f['beta'].mean():.3f}",
                         f"{fp['test'][1]:.3g}" if "test" in fp else "-"))
        L += helpers.md_table(["version", "log lambda", "edf", "Wald statistic", "Wood p", "OR per SD of the term",
                               "mean beta(t)", f"FPCA LR p (q = {helpers.K})"], rows)
        for v in VERSIONS:
            f = r["fits"][v]
            if "path" in f and np.log(f["lambda"]) > LOG_LAMBDA[-2]:
                L += [f"Version {v}: lambda at the upper end of the grid, beta(t) is (nearly) linear in t.", ""]
            if "beta" in f:
                L += [f"Version {v}, PFR {s06.band_line(f)}",
                      f"Version {v}, FPCA {s06.band_line(f['fpca'])}" if "beta" in f["fpca"] else "", ""]
        if r.get("cv"):
            L += [f"### Added predictive value ({folds}-fold cross-validation by participant, means over {repeats} "
                  "repeats, the same folds for every model)", ""]
            for v in VERSIONS:
                for m, cv in r["cv"][v].items():
                    L += [f"Version {v}, {m}:", ""] + s06.cv_table(cv) + [""]
    return "\n".join(L)


def seg_colour(seg):
    lab = helpers.SEG_LABEL[seg]
    return helpers.SERIES[next((i for i, p in enumerate(helpers.PARTS) if lab.lower().startswith(p.lower())), 0)]


def plot_beta(res, stem):
    """beta(t) of the PFR with its simultaneous band, rows A and B (own y-scale), columns the segments; the FPCA
    beta(t) of the same version dashed."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    segs = list(res)
    fig, axes = plt.subplots(2, len(segs), figsize=(helpers.FIG_W, 4.8), sharex=True, sharey="row",
                             constrained_layout=True, squeeze=False)
    for j, seg in enumerate(segs):
        c = seg_colour(seg)
        for i, v in enumerate(VERSIONS):
            ax, f = axes[i, j], res[seg]["fits"][v]
            if "beta" not in f:
                ax.axis("off")
                continue
            t = np.linspace(0, 1, len(f["beta"]))
            ax.fill_between(t, *f["band"], color=helpers.tint(c, 0.6), lw=0)
            ax.plot(t, f["beta"], color=helpers.darken(c, 0.12), lw=1.2)
            if "beta" in f["fpca"]:
                ax.plot(t, f["fpca"]["beta"], color=helpers.INK2, lw=0.9, ls=(0, (3, 2.5)))
            ax.axhline(0, color=helpers.INK2, lw=0.7)
            ax.text(0.03, 0.97, f"{helpers.SEG_LABEL[seg]}, {v}\nWood $p$ {helpers.fmt_p_tex(f['test'][1])}, edf {f['edf']:.1f}",
                    transform=ax.transAxes, ha="left", va="top", fontsize=7.5, color=helpers.INK)
            ax.set_xlim(0, 1)
            helpers.style(ax)
            if i == 1:
                ax.set_xlabel(s06.T_LABEL, fontsize=8, color=helpers.INK2)
    for i, v in enumerate(VERSIONS):
        axes[i, 0].set_ylabel(("A, shifted" if v == "A" else "B, raw") + "\n" + r"$\beta(t)$ (log odds scale)",
                              fontsize=8, color=helpers.INK2)
    key = [Line2D([], [], color=helpers.INK, lw=1.2), Line2D([], [], color=helpers.INK2, lw=0.9, ls=(0, (3, 2.5)))]
    fig.legend(key, ["penalised functional regression (simultaneous 95% band)", f"FPCA, K = {helpers.K}"],
               loc="outside lower center", ncol=2, frameon=False, fontsize=8)
    return helpers.save(fig, stem)


def plot_smoothing(res, stem):
    """The REML criterion against log lambda per segment (columns) and version (rows), the chosen lambda marked."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    segs = list(res)
    fig, axes = plt.subplots(2, len(segs), figsize=(helpers.FIG_W, 4.0), sharex=True, constrained_layout=True,
                             squeeze=False)
    for j, seg in enumerate(segs):
        c = seg_colour(seg)
        for i, v in enumerate(VERSIONS):
            ax, f = axes[i, j], res[seg]["fits"][v]
            if "path" not in f:
                ax.axis("off")
                continue
            x, crit = f["path"]
            ax.plot(x, crit, color=helpers.darken(c, 0.12), lw=1.2, marker="o", ms=2.5)
            ax.plot([np.log(f["lambda"])], [f["laml"]], "o", ms=6, mfc="none", color=helpers.INK)
            ax.text(0.03, 0.05, f"{helpers.SEG_LABEL[seg]}, {v}: log lambda {np.log(f['lambda']):.1f}",
                    transform=ax.transAxes, ha="left", va="bottom", fontsize=7.5, color=helpers.INK)
            helpers.style(ax)
            if i == 1:
                ax.set_xlabel(r"$\log \lambda$", fontsize=8.5, color=helpers.INK2)
        axes[0, 0].set_ylabel("REML criterion", fontsize=8.5, color=helpers.INK2)
        axes[1, 0].set_ylabel("REML criterion", fontsize=8.5, color=helpers.INK2)
    return helpers.save(fig, stem)


CV_MEASURES = (("C", "Difference in C"), ("Brier score", "Difference in Brier score"),
               ("calibration slope", "Calibration slope, extended"))


def plot_cv(res, stem):
    """Per measure (columns) the PFR and FPCA estimate of every segment and version: mean over repeats and the
    2.5-97.5 percentiles. C and Brier as extended minus base."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    rows = []
    for seg, r in res.items():
        for v in VERSIONS:
            for m in ("PFR", "FPCA"):
                if r.get("cv") and r["cv"][v][m]["base"]:
                    rows.append((f"{helpers.SEG_SHORT[seg]} {v} {m}", seg, m, r["cv"][v][m]))
    fig, axes = plt.subplots(1, len(CV_MEASURES), figsize=(helpers.FIG_W, 0.32 * len(rows) + 1.0), sharey=True,
                             constrained_layout=True, squeeze=False)
    y = np.arange(len(rows))[::-1]
    for ax, (key, lab) in zip(axes[0], CV_MEASURES):
        for yy, (_, seg, m, cv) in zip(y, rows):
            e = np.array([d[key] for d in cv["extended"]])
            v = e if key == "calibration slope" else e - np.array([d[key] for d in cv["base"]])
            c = helpers.darken(seg_colour(seg), 0.12) if m == "PFR" else helpers.INK2
            lo, hi = np.nanpercentile(v, [2.5, 97.5])
            ax.plot([lo, hi], [yy, yy], color=c, lw=1.4)
            ax.plot([np.nanmean(v)], [yy], "o", ms=4.5, color=c, mfc=c if m == "PFR" else "white")
        ax.axvline(1 if key == "calibration slope" else 0, color=helpers.INK2, lw=0.7)
        ax.set_xlabel(lab, fontsize=8, color=helpers.INK2)
        helpers.style(ax)
    axes[0, 0].set_yticks(y, [lab for lab, *_ in rows], fontsize=7.5)
    return helpers.save(fig, stem)


def write(res, folder, folds, repeats):
    folder.mkdir(parents=True, exist_ok=True)
    text = report(res, folds, repeats)
    (folder / "pfr.md").write_text(text, encoding="utf-8")
    files = plot_beta(res, folder / "pfr_beta") + plot_smoothing(res, folder / "pfr_smoothing")
    if repeats:
        files += plot_cv(res, folder / "pfr_cv")
    return text, files


def run(P, segs, folds, repeats, boot=helpers.BOOT):
    """{seg: {"fits": {version: fit}, "cv": {version: {"PFR", "FPCA"}}}}."""
    res = {}
    for seg, (R, X) in segs.items():
        fits = {v: fit_version(P, R, X, v, boot) for v in VERSIONS}
        ok = all("test" in f for f in fits.values())
        res[seg] = {"fits": fits, "cv": run_cv(P, R, X, folds, repeats) if repeats and ok else None}
    return res


# ---------------------------------------------------------------- check and main

def check():
    rng = np.random.default_rng(3)
    n = 1500
    ids = [str(i) for i in range(n)]
    P = pd.DataFrame({c: rng.normal(size=n) for c in s06.CONTINUOUS}, index=ids)
    P["male"], P["smoking"], P["years"] = rng.random(n) < 0.5, rng.random(n) < 0.2, 10 + rng.random(n)
    t = np.linspace(0, 1, helpers.GRID_N)

    def rows(X, y, seg):
        return pd.DataFrame({"id": ids, "seg": seg, "y": y, "T": X.mean(axis=1)}), X

    # 1. outcome by bump position (s06): found by version A
    X1, y1 = s06._simulated_profiles(rng, n=n)
    fA = fit_version(P, *rows(X1, y1, "plad"), "A", boot=20)
    assert fA["test"][1] < 1e-6, fA["test"]
    # 2. a known smooth beta(t): recovered
    X2 = 3 + rng.normal(0, 0.5, (n, 1)) + np.cumsum(rng.normal(0, 0.15, (n, helpers.GRID_N)), axis=1)
    true = 2.0 * np.sin(2 * np.pi * t)
    eta = (X2 - X2.mean(axis=0)) @ true / helpers.GRID_N
    y2 = (rng.random(n) < expit(-0.5 + 3 * eta / eta.std())).astype(float)
    f2 = fit_version(P, *rows(X2, y2, "mlad"), "B", boot=0)
    scale = 3 / eta.std()
    assert np.corrcoef(f2["beta"], scale * true)[0, 1] > 0.9, np.corrcoef(f2["beta"], true)
    # 3. the null: no effect of the curve
    y3 = (rng.random(n) < 0.3).astype(float)
    f3 = fit_version(P, *rows(X2, y3, "mlad"), "B", boot=0)
    assert f3["test"][1] > 0.01, f3["test"]
    # 4. outcome by the level of the curve (profile_noshift.check): B finds it, beta(t) of A averages about zero
    level = rng.normal(0, 0.5, n)
    X4 = 3 + level[:, None] + 0.8 * np.sin(2 * np.pi * (t[None] + rng.uniform(0, 1, n)[:, None])) \
        + rng.normal(0, 0.1, (n, helpers.GRID_N))
    y4 = (rng.random(n) < expit(-1 + 2 * level)).astype(float)
    R4, _ = rows(X4, y4, "plad")
    f4 = {v: fit_version(P, R4, X4, v, boot=0) for v in VERSIONS}
    assert f4["B"]["test"][1] < 1e-6 and f4["B"]["beta"].mean() > 0, f4["B"]["test"]
    assert abs(f4["A"]["beta"].mean()) < 0.1 * np.abs(f4["B"]["beta"]).max(), f4["A"]["beta"].mean()
    # the whole run with the cross-validation, report and figures
    segs = {"plad": rows(X1, y1, "plad"), "mlad": rows(X2, y2, "mlad")}
    res = run(P, segs, folds=5, repeats=2, boot=20)
    with tempfile.TemporaryDirectory() as d:
        text, files = write(res, Path(d), 5, 2)
        assert len(files) == 6 and all(Path(f).stat().st_size > 0 for f in files), files
    assert all(helpers.SEG_LABEL[s] in text for s in segs)
    print(text)
    print("profile_pfr: all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated data, no data")
    ap.add_argument("--folds", type=int, default=10)
    ap.add_argument("--repeats", type=int, default=50, help="0 skips the cross-validation")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / date.today().isoformat()),
                    help="folder of pfr.md and the figures")
    args = ap.parse_args()
    if args.check:
        check()
        return
    root = Path(helpers.OUT_DIR)
    ct = profile_beta_nine.newest(root, "20*/cohort_tables", lambda p: any(p.iterdir())) or root / "cohort_tables"
    csv = profile_beta_nine.newest(root, "20*/profile_grids/profile_grids.csv",
                                   lambda p: set(s06.PROFILE_SEGS) <= set(pd.read_csv(p, usecols=["seg"])["seg"]))
    if csv is None:
        sys.exit(f"no profile_grids.csv with the pLAD and mLAD under {root}: run s05_curvature_profile.py profiles")
    print(f"cohort rows: {ct}\ncurves: {csv}")
    bl, fu = helpers.cohort_sheets()
    have, F = helpers.load_rows(ct)
    _, P, S = helpers.cohort(bl, fu, have, F)
    C, _, _ = s06.analysis_rows(P, S)
    G = pd.read_csv(csv, dtype={"id": str})
    segs = {seg: s06.profile_rows(C, G, seg) for seg in s06.PROFILE_SEGS}
    res = run(P, segs, args.folds, args.repeats)
    text, files = write(res, Path(args.out), args.folds, args.repeats)
    print(text)
    print("\n".join(str(f) for f in files))


if __name__ == "__main__":
    main()
