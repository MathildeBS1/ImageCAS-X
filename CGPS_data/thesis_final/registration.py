"""Registration of the coronary centerlines following Sangalli et al. (2009, JASA, Section 3), then FPCA of the
registered curvature profiles and their relation to plaque at baseline.

    python CGPS_data/thesis_final/registration.py                                          # = collect (if not done) +
                                                                                           #   diagnose (with rotation)
    python CGPS_data/thesis_final/registration.py --collect [--workers 8] [--limit N]      # server: read the trees
    python CGPS_data/thesis_final/registration.py --diagnose [--no-rotate]                 # no group data read
    python CGPS_data/thesis_final/registration.py --analyse --window a,b [--k 3]            # the LAD window
    python CGPS_data/thesis_final/registration.py --check                                  # synthetic, needs no data

Written 2026-12-05 (user: the ten steps "Following Sangalli et al. (2009) Section 3"; plan hashed-toasting-wren).
Source read: papers/A Case Study in Exploratory Functional Data Analysis- Geometrical Features of the Internal
Carotid Artery.pdf, Sections 2-4. A baseline exploration: the groups are plaque at the BL visual read; no FU outcome
is read. The choices (bandwidth, window, rotation) are made from --diagnose, which reads no group or plaque data, and
must be recorded (root CLAUDE.md, dated; Methods 05 when written) before any follow-up outcome is linked.

Changed 2026-12-05 after the first server run (diagnostics only, no plaque data seen): the warps ran away (m 0.14 to
6.1, p down to -212 mm; the per-step bounds compound over 30 iterations), curves shrank onto 10 mm of overlap, the
every-curve stop was never met, and the windows collapsed (LCx 1.8 mm at 95%). Now: the LAD only, its first LENGTH
mm (the pLAD and mLAD, user: where the obstructive events are), the whole warp bounded (M_RANGE, P_MAX), the overlap at
least MIN_SHARE of the curve. Second run (same day, diagnostics only): the median-gain stop ended after 1-2 rounds
with 22-47% of the curves still gaining, and shifts up to 10 mm pushed the window start to 14 mm; rotation raised
the similarity to 0.956 (SD 0.040), Sangalli's level. Now: rotation by default (the curvature analysed does not
depend on the heart's orientation in the scanner), a fixed ITERATIONS rounds (Sangalli's five), |p| <= 5 mm overall,
and windows that keep about the stated share (half the excess cut at each end). Third run: the windows ended at
40-48 mm because the profiles were cut at LENGTH before warping (a curve with m = 0.8 then reaches 52 mm); now the
profile is kept to PROFILE_LENGTH, so every allowed warp reaches LENGTH, and the window ends at LENGTH at most (the
affine warp is used a little beyond the stretch it was fitted on). Step 9 is one model each for the pLAD and the mLAD part
of the window, split at the mean registered pLAD/mLAD boundary.

Recorded 2026-12-05 (step 10), from the fourth diagnostics run alone, before any follow-up outcome is linked: rotation
yes, window 11-53 registered mm (90% of 1,653 LADs, 1,488 kept), split at the mean pLAD/mLAD boundary 24.5 mm;
similarity 0.908 -> 0.957 (SD 0.097 -> 0.040). Run: --analyse --window 11,53.

Steps (the user's numbering), for the LAD (collect still reads the LAD, LCx and RCA):
  1  --collect: every participant of baseline_plaque_geometry.groups for either definition (plaque-free, or plaque
     of any grade in the nine segments; tracer files and the six risk factors), the artery from split_trunks.split on
     the tracer tree (points Y, arc length s from the ostium, boundaries pm, md) and the cohort's curvature profile
     (curvature_feature.curvature_profile, Methods 02c). Saved in --rows (individual data, server only).
  2  position: s in mm from the ostium (Sangalli: mm from a common landmark, the ICA terminal bifurcation). Each curve
     keeps its own length; no stretch to [0, 1].
  3  smoothing: x, y, z on s by Gaussian-kernel local polynomial regression, degree 4, bandwidth 3 mm (Sangalli:
     degree 4, bandwidth 3), evaluated on a STEP mm grid: the first derivatives x', y', z'.
  4  registration on the derivatives (Sangalli 3.1-3.4): similarity of two curves = the mean over x, y, z of
     int g_i' g_0' / sqrt(int g_i'^2 int g_0'^2) on the stretch both cover (their index (2)); warps affine,
     h(s) = m s + p; the curve warped is g_i'((s - p)/m) (the index ignores the scale). Procrustes iteration: E step,
     the reference derivative of each coordinate by loess with span 20% over all current warped curves (Sangalli:
     "Loess with gaussian kernel and smoothness parameter alpha equal to 20%"; here R's loess form, local quadratic
     with tricube weights over the nearest 20% of the samples, on the samples pooled into STEP mm bins, mean and
     count, which keeps it fast; their "gaussian" is read as the least-squares family); M step, each curve shifted
     by at most 5 mm and stretched by at most 10% to maximise its similarity with the reference (their per-step
     bounds), the whole warp kept within M_RANGE and P_MAX and the overlap at least MIN_SHARE of the curve (added);
     then all warps rescaled to mean m = 1 and mean p = 0 (their (5)). ITERATIONS rounds, Sangalli's five (their
     stop, every curve gaining < 0.01, is not met in 1,600 LADs); the share still gaining >= 0.01 is reported.
  5  --diagnose: similarity before and after (Sangalli: mean 0.80 -> 0.93, SD 0.11 -> 0.03), m and p, iterations;
     by default a rigid rotation of each curve's derivatives onto the reference (--no-rotate leaves it out) (Kabsch on the paired tangent
     vectors over the overlap, every iteration) before the warp: not in Sangalli (their index is invariant to a
     shift and scale of each axis but not to rotation), a deviation to use only if the similarity stays low.
  6  registered curvature C_i(s) = kappa_i((s - p_i)/m_i) (Sangalli: the curvature warped along h_i, no rescaling),
     in degrees/mm.
  7  window: the stretch of the registered axis covered by the curvature profiles of 100% (Sangalli: the interval
     where all curves are available), 95% and 90% of the curves, from lengths only; chosen with --window.
  8  --analyse: FPCA of the registered curvature on a STEP mm grid inside the window, (A) around the sample mean
     (Sangalli) and (B) each curve minus its own mean (as the rest of the thesis); K = --k components.
  9  plaque-free against plaque in any segment of the artery (baseline_plaque_geometry.group_of), for both
     definitions (obstructive, any): amplitude, logistic plaque ~ six risk factors [+ the window's average curvature
     in B] + the K scores per SD, LR test q = K, OR per SD each; phase, plaque ~ risk factors + m + p per SD, LR test
     q = 2. Group means with t 95% CI.
  10 not code: --diagnose prints the lines to record.

Outputs next to this script (aggregates only, counts 1-4 as <5): registration_diagnostics.md, registration_analysis.md
and registration_analysis_any.md; figures (PDF) in --rows: registration_derivatives_<artery>, registration_similarity,
registration_warps, registration_modes_<artery>[_any], registration_scores[_any]. Warps in --rows/warps.csv
(individual, server only).
"""
import argparse
import os
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # the shared modules in CGPS_data/
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))
import cohort_tables as ct  # noqa: E402
import curvature_covariates as cc  # noqa: E402
from figure_colours import INK, INK2, PALETTE, SERIES  # noqa: E402

STEP = 0.5          # grid step in mm
BW, DEGREE = 3.0, 4  # Sangalli: local polynomial degree 4, bandwidth 3
SPAN = 0.20         # Sangalli: loess span 20%
MAX_SHIFT, MAX_STRETCH = 5.0, 0.10  # Sangalli: per M step, +-5 mm and +-10%
TOL = 0.01          # Sangalli's stop: every gain below 0.01; reported only, ITERATIONS rounds are run
ITERATIONS = 5      # Sangalli: five iterations
M_RANGE, P_MAX = (0.8, 1.25), 5.0  # bounds on the whole warp, not only on each step (2026-12-05, see above)
MIN_SHARE = 0.80    # the overlap with the reference must hold this share of the curve's own warped stretch
ARTERIES = ("LAD",)  # registered (2026-12-05, user: pLAD and mLAD only, where the obstructive events are)
LENGTH = 65.0       # mm from the ostium registered and analysed: the pLAD and mLAD (mean mid/distal boundary 53 mm)
PARTS = {"pLAD": ("plad",), "mLAD": ("mlad",)}  # step 9: one model each, split at the mean registered pm boundary
PROFILE_LENGTH = (LENGTH + P_MAX) / M_RANGE[0]  # 87.5 mm: h(s) = m s + p reaches LENGTH for every allowed warp
MIN_OVERLAP = 10.0  # mm of overlap needed for a similarity
MIN_REF = 5         # curves needed in a bin for the reference there
COVERAGE = (1.0, 0.95, 0.90)
COMP_COLOURS = (*SERIES, PALETTE[2], PALETTE[4])


# ---------------------------------------------------------------- step 3: smoothing (pure)

def smooth_derivatives(s, Y, bw=BW, degree=DEGREE, step=STEP):
    """(grid, first derivatives n x 3) of the curve Y(s) by Gaussian-kernel local polynomial regression of each
    coordinate, evaluated on a step mm grid from s[0] to s[-1]."""
    s, Y = np.asarray(s, float), np.asarray(Y, float)
    grid = np.arange(s[0], s[-1] + 1e-9, step)
    D = s[None, :] - grid[:, None]                                   # (g, n)
    W = np.exp(-0.5 * (D / bw) ** 2) * (np.abs(D) <= 4 * bw)
    V = D[..., None] ** np.arange(degree + 1)                          # (g, n, d+1)
    A = np.einsum("gn,gni,gnj->gij", W, V, V)
    B = np.einsum("gn,gni,nc->gic", W, V, Y)
    beta = np.linalg.solve(A + 1e-12 * np.eye(degree + 1), B)        # (g, d+1, 3)
    return grid, beta[:, 1, :]


# ---------------------------------------------------------------- step 4: registration (pure)

def warped(curve, m, p, S, R=None):
    """The curve's derivatives warped by h(s) = m s + p, on the reference grid S: (values, valid mask)."""
    u = (S - p) / m
    ok = (u >= curve["grid"][0]) & (u <= curve["grid"][-1])
    G = curve["G"] if R is None else curve["G"] @ R.T
    vals = np.column_stack([np.interp(u, curve["grid"], G[:, c]) for c in range(3)])
    return vals, ok


def similarity(G1, ok1, G0, ok0, step=STEP):
    """Sangalli's index (2): the mean over x, y, z of the uncentred correlation of the derivatives on the overlap."""
    ov = ok1 & ok0
    if ov.sum() * step < MIN_OVERLAP or ov.sum() < MIN_SHARE * ok1.sum():
        return np.nan
    a, b = G1[ov], G0[ov]
    den = np.sqrt((a ** 2).sum(0) * (b ** 2).sum(0))
    return float(np.mean(np.where(den > 0, (a * b).sum(0) / np.maximum(den, 1e-300), 0.0)))


def loess_reference(S, sums, counts, span=SPAN):
    """Loess (local quadratic, tricube, nearest span of the samples) of the binned samples: sums (g x 3) and counts
    (g) per bin of S. NaN where fewer than MIN_REF curves cover the bin."""
    ok = counts > 0
    xb, nb = S[ok], counts[ok]
    yb = sums[ok] / nb[:, None]
    total = nb.sum()
    ref = np.full((len(S), 3), np.nan)
    for i, x in enumerate(S):
        if counts[i] < MIN_REF:
            continue
        d = np.abs(xb - x)
        o = np.argsort(d)
        h = d[o][np.searchsorted(np.cumsum(nb[o]), span * total)] if total else 0.0
        h = max(h, 3 * STEP)
        w = nb * np.clip(1 - (d / (h * 1.0001)) ** 3, 0, None) ** 3
        X = np.column_stack([np.ones_like(xb), xb - x, (xb - x) ** 2])
        A = X.T @ (X * w[:, None])
        ref[i] = np.linalg.lstsq(A, X.T @ (yb * w[:, None]), rcond=None)[0][0]
    return ref


def reference(curves, warps, S, rots=None):
    sums, counts = np.zeros((len(S), 3)), np.zeros(len(S))
    for i, c in enumerate(curves):
        G, ok = warped(c, *warps[i], S, None if rots is None else rots[i])
        sums[ok] += G[ok]
        counts += ok
    return loess_reference(S, sums, counts)


def kabsch(curve, m, p, S, G0, ok0):
    """Rotation R that best turns the curve's warped derivatives onto the reference's over their overlap."""
    G, ok = warped(curve, m, p, S)
    ov = ok & ok0
    if ov.sum() < 3:
        return np.eye(3)
    U, _, Vt = np.linalg.svd(G[ov].T @ G0[ov])
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T


def best_step(curve, m, p, S, G0, ok0, R=None):
    """The step (a, b), |a - 1| <= MAX_STRETCH and |b| <= MAX_SHIFT, maximising the similarity of the curve warped by
    a (m s + p) + b with the reference: a coarse grid, then a bounded Powell search from its best point."""
    from scipy.optimize import minimize

    def neg(x):
        mm, pp = x[0] * m, x[0] * p + x[1]
        if not (M_RANGE[0] <= mm <= M_RANGE[1] and abs(pp) <= P_MAX):  # the whole warp stays plausible
            return 1.0
        r = similarity(*warped(curve, mm, pp, S, R), G0, ok0)
        return 1.0 if np.isnan(r) else -r
    cand = [(a, b) for a in np.linspace(1 - MAX_STRETCH, 1 + MAX_STRETCH, 5)
            for b in np.linspace(-MAX_SHIFT, MAX_SHIFT, 11)]
    x0 = min(cand, key=neg)
    res = minimize(neg, x0, method="Powell",
                   bounds=[(1 - MAX_STRETCH, 1 + MAX_STRETCH), (-MAX_SHIFT, MAX_SHIFT)],
                   options={"xtol": 1e-3, "ftol": 1e-6})
    if min(res.fun, neg(x0)) >= 1.0:  # no allowed step with a similarity: keep the warp
        return 1.0, 0.0, np.nan
    x = res.x if res.fun <= neg(x0) else np.asarray(x0)
    return x[0], x[1], -min(res.fun, neg(x0))


def register(curves, rotate=False, max_iter=ITERATIONS, verbose=False):
    """Sangalli's Procrustes registration. Returns warps (n x 2: m, p), rotations, the similarity of each curve before
    (identity warps, first reference) and after each iteration, and the final reference on its grid."""
    n = len(curves)
    smax = max(c["grid"][-1] for c in curves)
    S = np.arange(-MAX_SHIFT * 3, smax * (1 + MAX_STRETCH) + MAX_SHIFT * 3 + STEP, STEP)
    warps = np.tile([1.0, 0.0], (n, 1))
    rots = [np.eye(3) for _ in range(n)] if rotate else None
    G0 = reference(curves, warps, S, rots)
    ok0 = ~np.isnan(G0).any(axis=1)
    sim0 = np.array([similarity(*warped(c, 1.0, 0.0, S), G0, ok0) for c in curves])
    history = [sim0]
    for it in range(max_iter):
        if rotate:
            rots = [kabsch(c, *warps[i], S, np.nan_to_num(G0), ok0) for i, c in enumerate(curves)]
        new = np.empty(n)
        for i, c in enumerate(curves):
            a, b, r = best_step(c, *warps[i], S, np.nan_to_num(G0), ok0, None if rots is None else rots[i])
            warps[i] = (a * warps[i][0], a * warps[i][1] + b)
            new[i] = r
        g = 1 / warps[:, 0].mean()                       # Sangalli (5): one affine map of the common axis so that
        warps *= g                                       # mean m = 1 and mean p = 0
        warps[:, 1] -= warps[:, 1].mean()
        G0 = reference(curves, warps, S, rots)
        ok0 = ~np.isnan(G0).any(axis=1)
        sim = np.array([similarity(*warped(c, *warps[i], S, None if rots is None else rots[i]), G0, ok0)
                        for i, c in enumerate(curves)])
        gain = sim - history[-1]
        history.append(sim)
        if verbose:
            print(f"  iteration {it + 1}: mean similarity {np.nanmean(sim):.3f}, median gain {np.nanmedian(gain):.4f}")
    return {"warps": warps, "rots": rots, "history": history, "S": S, "ref": G0}


# ---------------------------------------------------------------- steps 6-7: registered curvature and window (pure)

def registered_domain(prof, m, p):
    """The registered stretch [start, end] covered by a curvature profile (pos, kappa) under h(s) = m s + p."""
    return m * prof[0][0] + p, m * prof[0][-1] + p


def window_table(profiles, warps):
    """Per coverage level: a stretch covered by about that share of the registered profiles (half the rest cut at the
    start, half at the end), and the curves covering it."""
    dom = np.array([registered_domain(pr, *w) for pr, w in zip(profiles, warps)])
    out = []
    for cov in COVERAGE:
        cut = (1 - cov) / 2
        a, b = np.quantile(dom[:, 0], 1 - cut), min(np.quantile(dom[:, 1], cut), LENGTH)  # not past the registered part
        n = int(((dom[:, 0] <= a) & (dom[:, 1] >= b)).sum()) if b > a else 0
        out.append((cov, a, b, n))
    return out


def registered_curvature(profiles, warps, window, step=STEP):
    """(rows covering the window, curvature on the window's grid in degrees/mm): C_i(s) = kappa_i((s - p)/m)."""
    grid = np.arange(window[0], window[1] + 1e-9, step)
    keep, X = [], []
    for i, ((pos, kappa), (m, p)) in enumerate(zip(profiles, warps)):
        u = (grid - p) / m
        if u[0] < pos[0] or u[-1] > pos[-1]:
            continue
        keep.append(i)
        X.append(np.degrees(np.interp(u, pos, kappa)))
    return np.array(keep, int), np.array(X).reshape(-1, len(grid)), grid


def fpca_mean(X, k):
    """FPCA around the sample mean (Sangalli; no own-mean removal): mean, eigenfunctions (positive at the first grid
    point), eigenvalues, FVE and scores per SD."""
    mu = X.mean(axis=0)
    lam, V = np.linalg.eigh(np.cov(X - mu, rowvar=False))
    o = np.argsort(lam)[::-1]
    lam, V = np.clip(lam[o], 0, None), V[:, o].T
    V = V * np.where(V[:, :1] < 0, -1.0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        Z = (X - mu) @ V[:k].T / np.sqrt(lam[:k])
    return mu, V[:k], lam[:k], lam[:k] / lam.sum(), Z


# ---------------------------------------------------------------- step 9: tests (pure)

def tests(X, y, d, warps, k, variant):
    """Amplitude (K scores, LR q = K) and phase (m and p, LR q = 2) for plaque against plaque-free."""
    import association_models as am
    import baseline_plaque_geometry as bpg
    fit = fpca_mean(X, k) if variant == "A" else cc.fpca(X, k)
    Z = fit[4] / fit[4].std(axis=0, ddof=1)
    R = bpg.risk_matrix(d)
    base = np.column_stack([np.ones(len(y)), R])
    if variant == "B":
        avg = X.mean(axis=1)
        base = np.column_stack([base, (avg - avg.mean()) / avg.std(ddof=1)])
    f0, f1 = am.fit_glm(base, y), am.fit_glm(np.column_stack([base, Z]), y)
    amp = {"b": f1["beta"][-k:], "se": f1["se"][-k:], "p": am.lr_test(f0, f1, k)[1],
           "means": [[cc.mean_ci(Z[y == g, j]) for j in range(k)] for g in (0, 1)], "fve": fit[3], "fit": fit}
    W = (warps - warps.mean(axis=0)) / warps.std(axis=0, ddof=1)
    g0 = am.fit_glm(np.column_stack([np.ones(len(y)), R]), y)
    g1 = am.fit_glm(np.column_stack([np.ones(len(y)), R, W]), y)
    phase = {"b": g1["beta"][-2:], "se": g1["se"][-2:], "p": am.lr_test(g0, g1, 2)[1],
             "means": [[cc.mean_ci(warps[y == g, j]) for j in range(2)] for g in (0, 1)],
             "means_z": [[cc.mean_ci(W[y == g, j]) for j in range(2)] for g in (0, 1)]}
    return amp, phase


# ---------------------------------------------------------------- server: collect (step 1)

def collect_one(pid):
    import tracer_io
    from curvature_feature import curvature_profile
    from split_trunks import graph, split
    try:
        arts = split(*graph(tracer_io.tracer_tree(pid)), roots=tracer_io.tracer_ostia(pid))
    except Exception:  # noqa: BLE001 - no curves; counted as missing
        return [], [], []
    cl, pr, bd = [], [], []
    for a in ct.ARTERIES:
        if a not in arts:
            continue
        pm, md, end, _, Y, s = arts[a]
        Y, s = np.asarray(Y, float), np.asarray(s, float)
        cl += [(pid, a, si, *yi) for si, yi in zip(s, Y)]
        pos, kappa = curvature_profile(Y, s=s)
        pr += [(pid, a, q, k) for q, k in zip(pos, kappa)]
        bd.append((pid, a, pm, md, end))
    return cl, pr, bd


def collect(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            res = pool.map(collect_one, ids, chunksize=4)
    else:
        res = [collect_one(pid) for pid in ids]
    return (pd.DataFrame([r for c, _, _ in res for r in c], columns=["id", "artery", "s", "x", "y", "z"]),
            pd.DataFrame([r for _, p, _ in res for r in p], columns=["id", "artery", "pos", "kappa"]),
            pd.DataFrame([r for _, _, b in res for r in b], columns=["id", "artery", "pm", "md", "end"]))


def load(rows):
    cl = pd.read_csv(rows / "centerlines.csv", dtype={"id": str})
    pr = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
    bd = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    return cl, pr, bd


def curves_of(cl, pr, bd, artery):
    """The artery's curves: smoothed derivatives, curvature profile and boundaries, for every participant with both."""
    P = {k: (g["pos"].to_numpy(float), g["kappa"].to_numpy(float)) for k, g in pr[pr["artery"] == artery].groupby("id")}
    B = bd[bd["artery"] == artery].set_index("id")
    out = []
    for pid, g in cl[cl["artery"] == artery].groupby("id"):
        g = g[g["s"] <= LENGTH]
        if pid not in P or len(g) < 20:
            continue
        pos, kappa = P[pid]
        cut = pos <= PROFILE_LENGTH  # registered on the first LENGTH mm, the profile kept a little further
        if cut.sum() < cc.MIN_POINTS:
            continue
        grid, G = smooth_derivatives(g["s"].to_numpy(float), g[["x", "y", "z"]].to_numpy(float))
        out.append({"id": pid, "grid": grid, "G": G, "prof": (pos[cut], kappa[cut]), "pm": B.at[pid, "pm"],
                    "md": B.at[pid, "md"]})
    return out


# ---------------------------------------------------------------- reports and figures

def label(a):
    return ct.ARTERY_LABEL.get(a, a)


def fmt_ms(x):
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    return "" if not len(x) else f"{np.mean(x):.3f} ({np.std(x, ddof=1):.3f}); median {np.median(x):.3f}"


def diagnostics_report(res, rotate):
    from cgps_stats import count
    L = ["# Registration diagnostics (Sangalli et al. 2009, Section 3)\n",
         f"No group or plaque data read. Smoothing: local polynomial degree {DEGREE}, Gaussian kernel, bandwidth {BW} mm. "
         f"Loess span {100 * SPAN:.0f}%. LAD only, first {LENGTH:g} mm from the ostium. Per step at most +-{MAX_SHIFT:g} mm "
         f"and +-{100 * MAX_STRETCH:.0f}%; whole warp m in {M_RANGE[0]}-{M_RANGE[1]}, |p| <= {P_MAX:g} mm; overlap with the "
         f"reference at least {100 * MIN_SHARE:.0f}% of the curve; mean m = 1, mean p = 0; {ITERATIONS} rounds "
         f"(Sangalli's five). Rotation: {'yes (Kabsch, a deviation from Sangalli)' if rotate else 'no'}. "
         "Sangalli: similarity mean (SD) 0.80 (0.11) before, 0.93 (0.03) after five iterations. The index is an "
         "uncentred correlation, so a coordinate whose derivative keeps one sign along the artery (an artery heading "
         "steadily one way) gives a high similarity whatever the alignment; read the derivative figure, not only the "
         "number.\n"]
    rows = []
    for a, r in res.items():
        h = r["reg"]["history"]
        w = r["reg"]["warps"]
        rows.append((label(a), count(len(w)), len(h) - 1, fmt_ms(h[0]), fmt_ms(h[-1]),
                     f"{w[:, 0].mean():.3f} ({w[:, 0].std(ddof=1):.3f}), {w[:, 0].min():.2f} to {w[:, 0].max():.2f}",
                     f"{w[:, 1].mean():.2f} ({w[:, 1].std(ddof=1):.2f}), {w[:, 1].min():.1f} to {w[:, 1].max():.1f}"))
    L += ["## Similarity and warps\n"]
    L += [f"Still gaining >= {TOL} in the last iteration: " + ", ".join(
        f"{label(a)} {100 * np.nanmean((r['reg']['history'][-1] - r['reg']['history'][-2]) >= TOL):.1f}% of curves"
        for a, r in res.items() if len(r["reg"]["history"]) > 1) + ".\n"]
    L += ct.md_table(["artery", "curves", "iterations", "similarity before, mean (SD)", "similarity after, mean (SD)",
                      "m, mean (SD), range", "p mm, mean (SD), range"], rows)
    L += ["## Window (registered mm from the ostium) by coverage, from lengths only\n"]
    trows = []
    for a, r in res.items():
        for cov, s0, s1, n in r["windows"]:
            trows.append((label(a), f"{100 * cov:.0f}%", f"{s0:.1f}" if s1 > s0 else "-",
                          f"{s1:.1f}" if s1 > s0 else "-", f"{max(s1 - s0, 0):.1f}", count(n),
                          f"{100 * n / len(r['curves']):.0f}%"))
    L += ct.md_table(["artery", "aimed share", "start", "end", "length mm", "curves kept", "share kept"], trows)
    L += ["## Mean registered segment boundaries (mm from the ostium)\n"]
    L += ct.md_table(["artery", "proximal/mid", "mid/distal"],
                     [(label(a), f"{np.mean(r['pm_reg']):.1f}", f"{np.mean(r['md_reg']):.1f}")
                      for a, r in res.items()])
    L += ["## To record before the follow-up outcome is linked (step 10)\n",
          f"Registration (Sangalli 2009 §3): bandwidth {BW} mm, degree {DEGREE}, loess span {100 * SPAN:.0f}%, "
          f"+-{MAX_SHIFT:g} mm / +-{100 * MAX_STRETCH:.0f}% per step, whole warp m {M_RANGE[0]}-{M_RANGE[1]} and |p| <= "
          f"{P_MAX:g} mm, overlap >= {100 * MIN_SHARE:.0f}%, {ITERATIONS} rounds, LAD first {LENGTH:g} mm, rotation "
          f"{'yes' if rotate else 'no'}; window LAD a-b mm (fill in from the table above), split at the mean pLAD/mLAD "
          "boundary; date.\n"]
    return "\n".join(L)


def save_pdf(fig, folder, name):
    out = Path(folder) / f"{name}.pdf"
    fig.savefig(out)
    return [out]


def plot_diagnostics(res, folder, tag=""):
    import matplotlib.pyplot as plt
    cc.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    files = []
    for a, r in res.items():
        reg, cv = r["reg"], r["curves"]
        S = reg["S"]
        fig, axes = plt.subplots(3, 2, figsize=(7.2, 6.0), sharex=True, sharey="row")
        for col, (lab, W) in enumerate((("before", np.tile([1.0, 0.0], (len(cv), 1))), ("after", reg["warps"]))):
            vals = np.full((len(cv), len(S), 3), np.nan)
            for i, c in enumerate(cv):
                G, ok = warped(c, *W[i], S, None if reg["rots"] is None or col == 0 else reg["rots"][i])
                vals[i, ok] = G[ok]
            n = (~np.isnan(vals[..., 0])).sum(0)
            for k in range(3):
                ax = axes[k, col]
                cc.style(ax)
                with np.errstate(all="ignore"):
                    lo, me, hi = (np.nanquantile(vals[..., k], q, axis=0) for q in (0.1, 0.5, 0.9))
                m = n >= 10
                ax.fill_between(S[m], lo[m], hi[m], color=SERIES[k], alpha=0.3, lw=0)
                ax.plot(S[m], me[m], color=SERIES[k], lw=1.0)
                if col == 1:
                    okr = ~np.isnan(reg["ref"][:, k])
                    ax.plot(S[okr], reg["ref"][okr, k], color=INK, lw=0.8, ls="--")
                ax.set_ylabel(("x'", "y'", "z'")[k], fontsize=8, color=INK2)
                if k == 0:
                    ax.set_title(f"{label(a)}, {lab} registration (median, 10-90%; dashed: reference)",
                                 fontsize=7.5, color=INK, loc="left")
            axes[2, col].set_xlabel("mm from the ostium", fontsize=8, color=INK2)
        fig.tight_layout()
        files += save_pdf(fig, folder, f"registration_derivatives_{label(a)}{tag}")
        plt.close(fig)
    fig, axes = plt.subplots(1, len(res), figsize=(7.2, 2.8), squeeze=False)
    for ax, (a, r) in zip(axes[0], res.items()):
        cc.style(ax)
        h = [x[~np.isnan(x)] for x in r["reg"]["history"]]
        ax.boxplot(h, showfliers=False, widths=0.6)
        ax.set_xticks(range(1, len(h) + 1), ["before"] + [str(i) for i in range(1, len(h))], fontsize=6.5)
        ax.set_title(label(a), fontsize=8.5, color=INK, loc="left")
        ax.set_xlabel("iteration", fontsize=8, color=INK2)
    axes[0, 0].set_ylabel("similarity to the reference", fontsize=8, color=INK2)
    fig.tight_layout()
    files += save_pdf(fig, folder, f"registration_similarity{tag}")
    plt.close(fig)
    fig, axes = plt.subplots(2, len(res), figsize=(7.2, 4.4), squeeze=False)
    for j, (a, r) in enumerate(res.items()):
        for k, lab in enumerate(("stretch m", "shift p (mm)")):
            ax = axes[k, j]
            cc.style(ax)
            x = r["reg"]["warps"][:, k]
            cnt, edges = np.histogram(x, bins=15)
            cnt = np.where(cnt >= 5, cnt, 0)  # bins with 1-4 curves are not drawn (disclosure)
            ax.bar(edges[:-1], cnt, width=np.diff(edges), align="edge", color=SERIES[j], alpha=0.8)
            ax.set_xlabel(lab, fontsize=8, color=INK2)
            if k == 0:
                ax.set_title(label(a), fontsize=8.5, color=INK, loc="left")
    fig.tight_layout()
    files += save_pdf(fig, folder, f"registration_warps{tag}")
    plt.close(fig)
    for a, r in res.items():  # the curvature profile before and after (aggregates: median, 10-90%, mean)
        cv, W = r["curves"], r["reg"]["warps"]
        G = np.arange(0.0, LENGTH + 1e-9, STEP)
        vals = np.full((2, len(cv), len(G)), np.nan)
        for i, (c, (m, p)) in enumerate(zip(cv, W)):
            pos, kappa = c["prof"]
            for j, u in enumerate((G, (G - p) / m)):
                ok = (u >= pos[0]) & (u <= pos[-1])
                vals[j, i, ok] = np.degrees(np.interp(u[ok], pos, kappa))
        fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7), sharey=True)
        bounds = ((np.mean([c["pm"] for c in cv]), np.mean([c["md"] for c in cv])),
                  (np.mean(r["pm_reg"]), np.mean(r["md_reg"])))
        for j, lab in enumerate(("before: mm from the ostium", "after: registered mm")):
            ax = axes[j]
            cc.style(ax)
            n = (~np.isnan(vals[j])).sum(0)
            ok = n >= max(10, 0.1 * len(cv))
            with np.errstate(all="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)  # columns no curve covers
                lo, me, hi = (np.nanquantile(vals[j], q, axis=0) for q in (0.1, 0.5, 0.9))
                mu = np.nanmean(vals[j], axis=0)
            ax.fill_between(G[ok], lo[ok], hi[ok], color=SERIES[j], alpha=0.3, lw=0, label="10-90%")
            ax.plot(G[ok], me[ok], color=SERIES[j], lw=1.0, label="median")
            ax.plot(G[ok], mu[ok], color=INK, lw=1.0, ls="--", label="mean")
            for b in bounds[j]:
                if b < LENGTH:
                    ax.axvline(b, color=INK2, lw=0.5, ls=":")
            ax.set_title(f"{label(a)}, {lab}", fontsize=7.5, color=INK, loc="left")
            ax.set_xlabel("mm", fontsize=8, color=INK2)
            axes[2].plot(G[ok], mu[ok], color=SERIES[j], lw=1.4, label=("before", "after")[j])
        axes[0].set_ylabel("curvature (degrees/mm)", fontsize=8, color=INK2)
        axes[0].legend(fontsize=6.5, frameon=False)
        cc.style(axes[2])
        axes[2].set_title("mean curvature, before and after", fontsize=7.5, color=INK, loc="left")
        axes[2].set_xlabel("mm", fontsize=8, color=INK2)
        axes[2].legend(fontsize=6.5, frameon=False)
        fig.suptitle("Segment boundaries dotted (mean). Sharper peaks after = bends lined up across people.",
                     fontsize=7, color=INK2, x=0.02, ha="left")
        fig.tight_layout()
        files += save_pdf(fig, folder, f"registration_curvature_{label(a)}{tag}")
        plt.close(fig)
    return files


def analysis_report(out, k):
    import association_models as am
    import baseline_plaque_geometry as bpg
    from cgps_stats import count
    L = [f"# Registered curvature: plaque-free vs {bpg.W['title']}\n",
         "Registration following Sangalli et al. (2009) Section 3 (registration.py), first "
         f"{LENGTH:g} mm of the LAD. The window is split at the mean registered pLAD/mLAD boundary; each part is its own "
         f"model, plaque in that segment against plaque-free; BL data only. FPCA (A) around the sample mean (Sangalli), (B) each curve minus its own "
         f"mean with the window's average curvature in the base. K = {k}. Phase: the warp's stretch m and shift p.\n"]
    for a, r in out.items():
        L.append(f"## {label(a)}: window {r['window'][0]:.1f}-{r['window'][1]:.1f} mm, plaque-free "
                 f"{count(r['n'][0])}, {bpg.W['sick']} {count(r['n'][1])}\n")
        if "A" not in r:
            L.append(f"Not tested: fewer than {bpg.FPCA_MIN} curves in a group.\n")
            continue
        for v in ("A", "B"):
            amp = r[v][0]
            L.append(f"### Amplitude, variant {v}: LR p = {bpg.fmt_p(amp['p'])} (q = {k})\n")
            L += ct.md_table(["component", "FVE, %", "plaque-free, mean score (95% CI)",
                              f"{bpg.W['sick']}, mean score (95% CI)", "OR per SD (95% CI)"],
                             [(j + 1, f"{100 * amp['fve'][j]:.1f}",
                               *(f"{m_:.2f} ({lo:.2f} to {hi:.2f})" for _, m_, lo, hi in
                                 (amp["means"][0][j], amp["means"][1][j])),
                               am.or_ci(amp["b"][j], amp["se"][j])) for j in range(k)])
        ph = r["A"][1]
        L.append(f"### Phase: LR p = {bpg.fmt_p(ph['p'])} (q = 2)\n")
        L += ct.md_table(["warp", "plaque-free, mean (95% CI)", f"{bpg.W['sick']}, mean (95% CI)",
                          "OR per SD (95% CI)"],
                         [(nm, *(f"{m_:.3f} ({lo:.3f} to {hi:.3f})" for _, m_, lo, hi in
                                 (ph["means"][0][j], ph["means"][1][j])), am.or_ci(ph["b"][j], ph["se"][j]))
                          for j, nm in enumerate(("stretch m", "shift p (mm)"))])
    return "\n".join(L)


def plot_analysis(out, k, folder):
    import matplotlib.pyplot as plt
    import baseline_plaque_geometry as bpg
    cc.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    files = []
    for a, r in out.items():
        if "A" not in r:
            continue
        fig, axes = plt.subplots(2, k, figsize=(7.2, 4.6), squeeze=False, sharex=True)
        for row, v in enumerate(("A", "B")):
            mu, V, lam, fve, _ = r[v][0]["fit"]
            for j in range(k):
                ax = axes[row, j]
                cc.style(ax)
                step = np.sqrt(lam[j]) * V[j]
                ax.plot(r["grid"], mu, color=INK2, lw=0.9)
                ax.plot(r["grid"], mu + 2 * step, color=COMP_COLOURS[j], lw=1.2, ls=(0, (1, 1.5)))
                ax.plot(r["grid"], mu - 2 * step, color=COMP_COLOURS[j], lw=1.2, ls=(0, (4, 2)))
                for b in r["boundaries"]:
                    if r["grid"][0] < b < r["grid"][-1]:
                        ax.axvline(b, color=INK2, lw=0.5, ls=":")
                ax.set_title(f"{v}, component {j + 1} ({100 * fve[j]:.0f}%)", fontsize=7.5, color=INK, loc="left")
                if row == 1:
                    ax.set_xlabel("registered mm from the ostium", fontsize=7, color=INK2)
        fig.suptitle(f"{label(a)}: mean (grey) +- 2 sqrt(lambda) phi (dotted +, dashed -); boundaries dotted",
                     fontsize=7.5, color=INK2, x=0.02, ha="left")
        fig.tight_layout()
        files += save_pdf(fig, folder, f"registration_modes_{label(a)}{bpg.W['suffix']}")
        plt.close(fig)
    arts = [a for a in out if "A" in out[a]]
    if arts:
        cols = cc.group_colours(2)
        fig, axes = plt.subplots(len(arts), 3, figsize=(7.2, 2.4 * len(arts)), squeeze=False)
        for i, a in enumerate(arts):
            r = out[a]
            for c, (v, title) in enumerate((("A", "scores, A"), ("B", "scores, B"), ("phase", "warp"))):
                ax = axes[i, c]
                cc.style(ax)
                ax.axhline(0, color=INK2, lw=0.4, ls=":")
                if v == "phase":
                    means, labs = r["A"][1]["means_z"], ("stretch m", "shift p")
                    title = "warp (SD units)"
                else:
                    means, labs = r[v][0]["means"], [str(j + 1) for j in range(k)]
                for g, off in ((0, -0.12), (1, 0.12)):
                    for j, (n_, m_, lo, hi) in enumerate(means[g]):
                        if n_ >= 5 and np.isfinite(m_):
                            ax.errorbar([j + off], [m_], yerr=[[m_ - lo], [hi - m_]], fmt="o", ms=3.5, color=cols[g],
                                        ecolor=cols[g], elinewidth=1.1, capsize=0)
                ax.set_xticks(range(len(labs)), labs, fontsize=7)
                ax.set_title(f"{label(a)}, {title}", fontsize=7.5, color=INK, loc="left")
        fig.suptitle(f"Light: plaque-free, dark: {bpg.W['sick']} in the segment; mean with 95% CI", fontsize=7.5,
                     color=INK2, x=0.02, ha="left")
        fig.tight_layout()
        files += save_pdf(fig, folder, f"registration_scores{bpg.W['suffix']}")
        plt.close(fig)
    return files


# ---------------------------------------------------------------- stages

def diagnose(cl, pr, bd, rotate, max_iter, verbose=True):
    res = {}
    for a in ARTERIES:
        cv = curves_of(cl, pr, bd, a)
        if len(cv) < 10:
            continue
        if verbose:
            print(f"{label(a)}: {len(cv)} curves")
        reg = register(cv, rotate, max_iter, verbose)
        res[a] = {"curves": cv, "reg": reg, "windows": window_table([c["prof"] for c in cv], reg["warps"]),
                  "pm_reg": [m * c["pm"] + p for c, (m, p) in zip(cv, reg["warps"])],
                  "md_reg": [m * c["md"] + p for c, (m, p) in zip(cv, reg["warps"])]}
    return res


def analyse(res, D, windows, k):
    import baseline_plaque_geometry as bpg
    out = {}
    r = res.get("LAD")
    if r is None or "LAD" not in windows:
        return out
    cv, W = r["curves"], r["reg"]["warps"]
    w0, w1 = windows["LAD"]
    pm = float(np.mean(r["pm_reg"]))
    for part, segs, win in (("pLAD", PARTS["pLAD"], (w0, min(pm, w1))), ("mLAD", PARTS["mLAD"], (max(pm, w0), w1))):
        if win[1] - win[0] < 5:
            continue
        keep, X, grid = registered_curvature([c["prof"] for c in cv], W, win)
        ids = [cv[i]["id"] for i in keep]
        y = bpg.group_of(D, segs).reindex(ids).to_numpy(float)
        ok = ~np.isnan(y)
        n = (int((y[ok] == 0).sum()), int((y[ok] == 1).sum()))
        o = {"window": win, "n": n, "grid": grid,
             "boundaries": (pm, float(np.mean(r["md_reg"])))}
        if min(n) >= bpg.FPCA_MIN:
            d = D.loc[[i for i, g in zip(ids, ok) if g]]
            for v in ("A", "B"):
                o[v] = tests(X[ok], y[ok], d, W[keep][ok], k, v)
        out[part] = o
    return out


# ---------------------------------------------------------------- check

def template(u):
    """A made-up artery that bends in all three coordinates, as a function of u (mm)."""
    return np.column_stack([10 * np.sin(u / 7), 8 * np.sin(u / 5 + 0.5), 6 * np.cos(u / 6)])


def made_curve(m, p, L, rng, bend=1.0, R=None, noise=0.03):
    """Points of the template seen through h(s) = m s + p: Y(s) = template(m s + p), s = 0..L in 0.5 mm steps.
    bend scales a local bend near template position 40 mm; R rotates the curve."""
    s = np.arange(0.0, L, 0.5)
    u = m * s + p
    Y = template(u)
    Y[:, 2] += (bend - 1) * 8 * np.exp(-0.5 * ((u - 40) / 4.0) ** 2)
    Y = Y + rng.normal(0, noise, Y.shape)
    return s, Y @ (np.eye(3) if R is None else R).T


def rot(angle, axis):
    a = np.radians(angle)
    c, s = np.cos(a), np.sin(a)
    i, j = [k for k in range(3) if k != axis]
    R = np.eye(3)
    R[i, i], R[i, j], R[j, i], R[j, j] = c, -s, s, c
    return R


def synthetic_rows(n=80, seed=0, shift_group=0.0, bend_group=0.0, rotate_deg=0.0):
    """(centerlines, profiles, boundaries, D, true warps) of made-up LADs; group 1 shifted (phase) or bent more."""
    from curvature_feature import curvature_profile
    rng = np.random.default_rng(seed)
    cl, pr, bd, truth = [], [], [], []
    g = (rng.random(n) < 0.4).astype(float)
    for i in range(n):
        pid = str(i)
        m, p = rng.uniform(0.93, 1.07), rng.uniform(-3, 3) + shift_group * g[i]
        L = rng.uniform(70, 95)
        R = rot(rng.normal(0, rotate_deg), 2) if rotate_deg else None
        s, Y = made_curve(m, p, L, rng, 1 + bend_group * g[i] + rng.normal(0, 0.3), R)
        cl += [(pid, "LAD", si, *yi) for si, yi in zip(s, Y)]
        pos, kappa = curvature_profile(Y, s=s)
        pr += [(pid, "LAD", q, k) for q, k in zip(pos, kappa)]
        bd.append((pid, "LAD", 25.0, 50.0, L))
        truth.append((m, p))
    D = pd.DataFrame({"age": rng.normal(57, 9, n), "sbp": rng.normal(135, 18, n), "tc": rng.normal(5.6, 1, n),
                      "hdl": rng.normal(1.6, 0.4, n), "male": rng.integers(0, 2, n).astype(float),
                      "smoking": (rng.random(n) < 0.15).astype(float)}, index=[str(i) for i in range(n)])
    for s_ in ct.SEGS:
        D[f"obs_{s_}"] = g if s_ in ct.NAMES["LAD"] else 0.0
    D["clean"] = 1 - g
    return (pd.DataFrame(cl, columns=["id", "artery", "s", "x", "y", "z"]),
            pd.DataFrame(pr, columns=["id", "artery", "pos", "kappa"]),
            pd.DataFrame(bd, columns=["id", "artery", "pm", "md", "end"]), D, np.array(truth))


def check():
    import baseline_plaque_geometry as bpg
    rng = np.random.default_rng(1)
    # 1 smoothing: a helix of radius r and pitch c has unit tangent (-r sin, r cos, c)/sqrt(r^2 + c^2) per arc length
    r_, c_ = 10.0, 3.0
    w = np.sqrt(r_ ** 2 + c_ ** 2)
    s = np.arange(0, 80, 0.5)
    Y = np.column_stack([r_ * np.cos(s / w), r_ * np.sin(s / w), c_ * s / w]) + rng.normal(0, 0.02, (len(s), 3))
    grid, G = smooth_derivatives(s, Y)
    true = np.column_stack([-r_ / w * np.sin(grid / w), r_ / w * np.cos(grid / w), np.full(len(grid), c_ / w)])
    inner = (grid > 10) & (grid < 70)
    assert np.abs(G[inner] - true[inner]).max() < 0.02, np.abs(G[inner] - true[inner]).max()
    # 2 similarity: 1 for the same curve, invariant to a scale of one axis
    cur = {"grid": grid, "G": G}
    S = np.arange(-20, 120, STEP)
    a, oka = warped(cur, 1.0, 0.0, S)
    assert abs(similarity(a, oka, a, oka) - 1) < 1e-9
    assert abs(similarity(a * [2.0, 1.0, 0.5], oka, a, oka) - 1) < 1e-9
    short = oka & (S > 60)                                    # the reference covers only the curve's last 20 mm
    assert np.isnan(similarity(a, oka, a, short))            # < MIN_SHARE of the curve: no similarity, no shrink-to-fit
    # 3 registration recovers known warps up to the global normalisation
    cl, pr, bd, D, truth = synthetic_rows(n=40, seed=2)
    cv = curves_of(cl, pr, bd, "LAD")
    reg = register(cv)
    est = reg["warps"]
    truth = truth[[int(c["id"]) for c in cv]]  # curves_of orders by id as text
    # the estimate maps observed s to the common axis, the truth maps s to template u: equal up to one affine map
    assert np.corrcoef(truth[:, 0], est[:, 0])[0, 1] > 0.95, np.corrcoef(truth[:, 0], est[:, 0])
    assert np.corrcoef(truth[:, 1], est[:, 1])[0, 1] > 0.95, np.corrcoef(truth[:, 1], est[:, 1])
    assert abs(est[:, 0].mean() - 1) < 1e-9 and abs(est[:, 1].mean()) < 1e-9
    assert np.all((est[:, 0] > M_RANGE[0] - 0.05) & (est[:, 0] < M_RANGE[1] + 0.05) & (np.abs(est[:, 1]) < P_MAX + 1))
    h = reg["history"]
    assert np.nanmean(h[-1]) > 0.95 and np.nanmean(h[-1]) > np.nanmean(h[0]) and len(h) - 1 == ITERATIONS, \
        (np.nanmean(h[0]), np.nanmean(h[-1]), len(h))
    # 4 rotation: rotated copies are low without --rotate and higher with it
    cl_r, pr_r, bd_r, _, _ = synthetic_rows(n=30, seed=3, rotate_deg=35)
    cv_r = curves_of(cl_r, pr_r, bd_r, "LAD")
    plain, turned = register(cv_r, False, 15), register(cv_r, True, 15)
    assert np.nanmean(turned["history"][-1]) > np.nanmean(plain["history"][-1]) + 0.02, \
        (np.nanmean(plain["history"][-1]), np.nanmean(turned["history"][-1]))
    # 5 registered curvature is the profile relabelled: C(h(u)) = kappa(u)
    prof = cv[0]["prof"]
    m0, p0 = est[0]
    keep, X, g_ = registered_curvature([prof], [(m0, p0)], (m0 * prof[0][5] + p0, m0 * prof[0][-5] + p0))
    u = (g_ - p0) / m0
    assert len(keep) == 1 and np.allclose(X[0], np.degrees(np.interp(u, *prof)))
    # 6 analysis: phase planted -> the m/p test; amplitude planted -> the score test
    for kind, kw, part in (("phase", {"shift_group": 4.0}, "phase"), ("amplitude", {"bend_group": 1.0}, "amp")):
        cl_a, pr_a, bd_a, D_a, _ = synthetic_rows(n=160, seed=5, **kw)
        res = diagnose(cl_a, pr_a, bd_a, False, 20, verbose=False)
        win = res["LAD"]["windows"][0]
        out = analyse(res, D_a, {"LAD": (win[1], win[2])}, 3)
        amp, ph = out["mLAD"]["A"]  # the planted bend (template 40 mm) lies in the mLAD part
        if part == "phase":
            assert ph["p"] < 0.001, (kind, ph["p"])
        else:
            assert amp["p"] < 0.001, (kind, amp["p"])
    # 7 reports and figures; diagnose reads no group columns
    res = diagnose(cl, pr, bd, False, 10, verbose=False)
    text = diagnostics_report(res, False)
    assert "Window" in text and "To record" in text
    win = res["LAD"]["windows"][0]
    with tempfile.TemporaryDirectory() as tmp:
        files = plot_diagnostics(res, tmp)
        for kind in bpg.KINDS:
            bpg.use(kind)
            out = analyse(res, D, {"LAD": (win[1], win[2])}, 3)
            files += plot_analysis(out, 3, tmp)
            assert "Phase" in analysis_report(out, 3)
        assert all(f.exists() for f in files)
    bpg.use("obstructive")
    print(text)
    print("\nall checks passed")


# ---------------------------------------------------------------- main

def parse_windows(items):
    """{artery: (start, end)} from items such as LAD=5,60 (LCx may be written CX or LCX)."""
    names = {"LAD": "LAD", "CX": "CX", "LCX": "CX", "RCA": "RCA"}
    out = {}
    for it in items or []:
        a, rng_ = it.split("=") if "=" in it else ("LAD", it)
        lo, hi = (float(x) for x in rng_.split(","))
        out[names[a.upper()]] = (lo, hi)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--collect", action="store_true", help="server: read the tracer trees of the participants")
    ap.add_argument("--diagnose", action="store_true", help="register and report, reading no group data")
    ap.add_argument("--analyse", action="store_true", help="FPCA and tests in the chosen windows")
    ap.add_argument("--window", nargs="*", help="the LAD window in registered mm, e.g. 8,55 (or LAD=8,55)")
    ap.add_argument("--no-rotate", action="store_true", help="leave out the rigid rotation onto the reference")
    ap.add_argument("--k", type=int, default=3, help="FPCA components tested")
    ap.add_argument("--iterations", type=int, default=ITERATIONS)
    ap.add_argument("--rows", default=None, help="folder for the collected rows and figures")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()
    if args.check:
        check()
        return
    from cgps_stats import OUT_DIR
    import baseline_plaque_geometry as bpg

    rows = Path(args.rows or Path(OUT_DIR) / "registration")
    here = Path(__file__).resolve().parent
    play = not (args.collect or args.diagnose or args.analyse)  # no flags: collect if needed, then diagnose
    if args.collect or (play and not (rows / "centerlines.csv").exists()):
        import tracer_io
        bl, _ = ct.load_sheets()
        have = tracer_io.tracer_ids()
        _, D = bpg.groups(bl, have, bpg.KINDS["any"]["min_rank"], "plaque")  # the widest set: either definition
        ids = sorted(D.index, key=int)[:args.limit]
        cl, pr, bd = collect(ids, args.workers)
        rows.mkdir(parents=True, exist_ok=True)
        cl.to_csv(rows / "centerlines.csv", index=False)
        pr.to_csv(rows / "profiles.csv", index=False)
        bd.to_csv(rows / "boundaries.csv", index=False)
        print(f"collected {len(ids)} participants into {rows}")
    for rotate in ((not args.no_rotate,) if play or args.diagnose or args.analyse else ()):
        cl, pr, bd = load(rows)
        res = diagnose(cl, pr, bd, rotate, args.iterations)
        tag = "" if rotate else "_norotate"
        pd.DataFrame([(c["id"], a, *w, h0, h1) for a, r in res.items()
                      for c, w, h0, h1 in zip(r["curves"], r["reg"]["warps"], r["reg"]["history"][0],
                                              r["reg"]["history"][-1])],
                     columns=["id", "artery", "m", "p", "similarity_before", "similarity_after"]
                     ).to_csv(rows / f"warps{tag}.csv", index=False)
        text = diagnostics_report(res, rotate)
        (here / f"registration_diagnostics{tag}.md").write_text(text, encoding="utf-8")
        files = plot_diagnostics(res, rows, tag)
        print(text)
        print("figures:", ", ".join(str(f) for f in files))
        if args.analyse:
            windows = parse_windows(args.window)
            if not windows:
                raise SystemExit("--analyse needs --window, chosen from the diagnostics")
            import tracer_io
            bl, _ = ct.load_sheets()
            have = tracer_io.tracer_ids()
            for kind, kk in bpg.KINDS.items():
                bpg.use(kind)
                _, D = bpg.groups(bl, have, kk["min_rank"], kk["sick"])
                out = analyse(res, D, windows, args.k)
                text = analysis_report(out, args.k)
                (here / f"registration_analysis{tag}{bpg.W['suffix']}.md").write_text(text, encoding="utf-8")
                files = plot_analysis(out, args.k, rows)
                print(text)
                print("figures:", ", ".join(str(f) for f in files))


if __name__ == "__main__":
    main()
