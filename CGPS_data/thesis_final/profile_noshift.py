"""The curvature profile model of s06 without the shift and without the average curvature: FPCA of the raw curves.

    python CGPS_data/thesis_final/profile_noshift.py [--rows DIR] [--profiles DIR] [--boot 200] [--out MD]
    python CGPS_data/thesis_final/profile_noshift.py --check   # simulated data, needs no data

Written 2026-12-16 (user: "make a code test that removes all of this. no shift no nothing and use fpca"), after the
Discussion caveat that beta(t) of the thesis model averages zero over the segment, so higher odds with bending in the
middle may show up as lower odds at the start. Exploratory, not prespecified, not in run_all.sh and not for the
thesis: the shift and the average curvature in the base were fixed on 2026-12-01, before the outcome was linked.

Per segment of s06.PROFILE_SEGS (pLAD, mLAD), on the rows and grids of s06 models (the s04 cohort rows, --rows, and
profile_grids.csv of s05 profiles, --profiles), two models side by side:
  thesis    s06.profile_fit: each curve shifted by its own mean before FPCA; base = intercept + six risk factors + log
            follow-up + average curvature T (per SD); extended = base + the K scores.
  no shift  FPCA of the raw curves (only the mean curve over participants removed, as in any FPCA); base = intercept +
            six risk factors + log follow-up (no T); extended = base + the K scores.
Both K = helpers.K = 3, joint LR test q = K, OR per SD and Wald p per score, beta(t) with its simultaneous 95% band
(s06.profile_beta), bootstrap stability of each component (as helpers.fpca_stability, on the same FPCA). Also, per
model, the correlation of each score with T (how much of a component is the overall amount of bending) and the mean
of beta(t) over t (zero by construction in the thesis model).

Writes profile_noshift.md and profile_noshift_beta.pdf/png (beta(t) per segment, thesis model above, no-shift model
below): aggregates only (n and events as helpers.count).
"""

import argparse
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

import helpers
import s06_association_prediction as s06


def fpca_raw(X, k=helpers.K):
    """helpers.fpca without the shift of each curve by its own mean: the mean curve over participants is removed, the
    eigenvectors are unit length and positive at t = 0, scores divided by sqrt(lambda)."""
    mu = X.mean(axis=0)
    lam, V = np.linalg.eigh(np.cov(X - mu, rowvar=False))
    order = np.argsort(lam)[::-1]
    lam, V = np.clip(lam[order], 0, None), V[:, order].T
    V = V * np.where(V[:, :1] < 0, -1.0, 1.0)
    fve = lam / lam.sum()
    Z = (X - mu) @ V[:k].T / np.sqrt(lam[:k])
    return mu, V[:k], lam[:k], fve[:k], Z


def stability_raw(X, k=helpers.K, boot=helpers.BOOT, seed=0):
    """helpers.fpca_stability on fpca_raw."""
    V = fpca_raw(X, k)[1]
    rng = np.random.default_rng(seed)
    cos = np.empty((boot, k))
    for b in range(boot):
        Vb = fpca_raw(X[rng.integers(0, len(X), len(X))], 2 * k)[1]
        cos[b] = np.abs(V @ Vb.T).max(axis=1)
    return np.median(cos, axis=0)


def noshift_fit(P, R, X, k=None, boot=helpers.BOOT):
    """The no-shift model, returned in the keys of s06.profile_fit."""
    k = helpers.K if k is None else k
    y = R["y"].to_numpy(float)
    res = {"n": (len(R), int(y.sum()))}
    if not s06.enough(y) or len(R) <= k:
        return res
    mu, V, lam, fve, Z = fpca_raw(X, k)
    X0 = np.column_stack([np.ones(len(R)), s06.risk_columns(P.loc[R["id"]]).to_numpy(float)])
    f0, f1 = helpers.fit_glm(X0, y), helpers.fit_glm(np.column_stack([X0, Z]), y)
    psi, se, cov = f1["beta"][-k:], f1["se"][-k:], f1["cov"][-k:, -k:]
    beta, bse, lo, hi = s06.profile_beta(V, lam, psi, cov)
    return res | {"mu": mu, "V": V, "lam": lam, "fve": fve, "Z": Z, "base": f0, "extended": f1,
                  "test": (*helpers.lr_test(f0, f1, k), k), "psi": psi, "se": se,
                  "wald_p": 2 * norm.sf(np.abs(psi / se)), "beta": beta, "beta_se": bse, "band": (lo, hi),
                  "stability": stability_raw(X, k, boot) if boot else None}


MODELS = {"thesis": "thesis (shift + average curvature in the base)", "noshift": "no shift, no average curvature"}


def run_segment(P, R, X, boot):
    """{model: fit} for one segment, each with the correlation of its scores with T."""
    out = {"thesis": s06.profile_fit(P, R, X, boot=boot), "noshift": noshift_fit(P, R, X, boot=boot)}
    T = R["T"].to_numpy(float)
    for r in out.values():
        if "Z" in r:
            r["cor_T"] = np.array([np.corrcoef(z, T)[0, 1] for z in r["Z"].T])
    return out


def report(res, boot):
    L = ["# Curvature profile model without the shift (exploratory)", "",
         f"Not prespecified: the thesis model shifts each curve by its own mean and has the average curvature in the "
         f"base. The no-shift model runs FPCA on the raw curves and leaves the average curvature out. K = {helpers.K}, "
         f"joint LR test q = K. Stability: median |cos| over {boot} bootstrap samples, stable at >= {helpers.STABLE}. "
         "r with T: correlation of the score with the segment's average curvature. Mean beta(t): average over t.", ""]
    for seg, fits in res.items():
        L += [f"## {helpers.SEG_LABEL.get(seg, seg)}", ""]
        n, e = fits["thesis"]["n"]
        L += [f"{helpers.count(n)} participants, {helpers.count(e)} with the outcome.", ""]
        for m, lab in MODELS.items():
            r = fits[m]
            L += [f"### {lab}", ""]
            if "test" not in r:
                L += [f"Not fitted: fewer than {helpers.MIN_CELL} events or non-events.", ""]
                continue
            L += [s06.test_line(f"extended vs base", r["test"]),
                  f"Mean beta(t) over t: {r['beta'].mean():.3f}. " + s06.band_line(r), ""]
            st = r["stability"]
            L += helpers.md_table(["component", "FVE, %", "stability", "r with T", "OR per SD (95% CI)", "Wald p"],
                                  [(j + 1, f"{100 * r['fve'][j]:.1f}", "-" if st is None else f"{st[j]:.2f}",
                                    f"{r['cor_T'][j]:.2f}", helpers.or_ci(r["psi"][j], r["se"][j]),
                                    f"{r['wald_p'][j]:.3g}") for j in range(len(r["psi"]))])
    return "\n".join(L)


def plot_beta(res, stem):
    """beta(t) with its band, one column per segment, the thesis model above and the no-shift model below (rows do
    not share y: the two beta(t) are on different scales of the curve)."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    segs = [s for s in res if any("beta" in r for r in res[s].values())]
    fig, axes = plt.subplots(2, len(segs), figsize=(helpers.FIG_W, 4.4), sharex=True, sharey="row",
                             constrained_layout=True, squeeze=False)
    for j, seg in enumerate(segs):
        lab = helpers.SEG_LABEL.get(seg, seg)
        c = helpers.SERIES[next((i for i, p in enumerate(helpers.PARTS) if lab.lower().startswith(p.lower())), 0)]
        for i, m in enumerate(MODELS):
            ax, r = axes[i, j], res[seg][m]
            if "beta" not in r:
                ax.axis("off")
                continue
            t = np.linspace(0, 1, len(r["beta"]))
            ax.fill_between(t, *r["band"], color=helpers.tint(c, 0.6), lw=0)
            ax.plot(t, r["beta"], color=helpers.darken(c, 0.12), lw=1.2)
            ax.axhline(0, color=helpers.INK2, lw=0.7)
            ax.text(0.03, 0.95, f"{lab}, {'thesis' if m == 'thesis' else 'no shift'}, "
                                f"p {helpers.fmt_p_tex(r['test'][1])}",
                    transform=ax.transAxes, ha="left", va="top", fontsize=7.5, color=helpers.INK)
            ax.set_xlim(0, 1)
            helpers.style(ax)
            if i == 1:
                ax.set_xlabel(s06.T_LABEL, fontsize=8, color=helpers.INK2)
        for i in range(2):
            axes[i, 0].set_ylabel(r"$\beta(t)$ (log odds scale)", fontsize=8.5, color=helpers.INK2)
    return helpers.save(fig, stem)


def load(rows, profiles):
    have, F = helpers.load_rows(Path(rows))
    bl, fu = helpers.cohort_sheets()
    _, P, S = helpers.cohort(bl, fu, have, F)
    curv, _, _ = s06.analysis_rows(P, S)
    G = pd.read_csv(Path(profiles) / "profile_grids.csv", dtype={"id": str})
    return P, {seg: s06.profile_rows(curv, G, seg) for seg in s06.PROFILE_SEGS}


def check():
    rng = np.random.default_rng(3)
    n = 1500
    ids = [str(i) for i in range(n)]
    P = pd.DataFrame({c: rng.normal(size=n) for c in s06.CONTINUOUS}, index=ids)
    P["male"], P["smoking"], P["years"] = rng.random(n) < 0.5, rng.random(n) < 0.2, 10 + rng.random(n)
    # the outcome depends only on how much the segment bends overall, not on where
    t = np.linspace(0, 1, helpers.GRID_N)
    level = rng.normal(0, 0.5, n)
    X = 3 + level[:, None] + 0.8 * np.sin(2 * np.pi * (t[None] + rng.uniform(0, 1, n)[:, None])) \
        + rng.normal(0, 0.1, (n, helpers.GRID_N))
    y = (rng.random(n) < 1 / (1 + np.exp(-(-1 + 2 * level)))).astype(float)
    R = pd.DataFrame({"id": ids, "seg": "plad", "y": y, "T": X.mean(axis=1)})
    fits = run_segment(P, R, X, boot=30)
    th, ns = fits["thesis"], fits["noshift"]
    assert abs(th["beta"].mean()) < 1e-6 * max(1, np.abs(th["beta"]).max()), "thesis beta(t) averages zero"
    assert ns["beta"].mean() > 0 and ns["test"][1] < 1e-6, "no-shift beta(t) carries the overall level"
    assert abs(ns["cor_T"][0]) > 0.9, "the first raw component is the average curvature"
    # the bump-position effect of s06 is found by both
    X2, y2 = s06._simulated_profiles(rng, n=n)
    R2 = pd.DataFrame({"id": ids, "seg": "mlad", "y": y2, "T": X2.mean(axis=1)})
    fits2 = run_segment(P, R2, X2, boot=30)
    assert fits2["thesis"]["test"][1] < 1e-6 and fits2["noshift"]["test"][1] < 1e-6
    res = {"plad": fits, "mlad": fits2}
    text = report(res, 30)
    with tempfile.TemporaryDirectory() as d:
        files = plot_beta(res, Path(d) / "profile_noshift_beta")
        assert files and all(Path(f).stat().st_size > 0 for f in files)
    print(text)
    print("all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated data, no data")
    ap.add_argument("--rows", default=None, help="folder of the s04 cohort rows (default OUT_DIR/cohort_tables)")
    ap.add_argument("--profiles", default=None, help="folder of profile_grids.csv (default OUT_DIR/profile_grids)")
    ap.add_argument("--boot", type=int, default=helpers.BOOT)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "profile_noshift.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    out_dir = Path(helpers.OUT_DIR)
    P, segs = load(args.rows or out_dir / "cohort_tables", args.profiles or out_dir / "profile_grids")
    res = {seg: run_segment(P, R, X, args.boot) for seg, (R, X) in segs.items()}
    text = report(res, args.boot)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    print(text)
    print(f"written to {out}; figures: {', '.join(str(f) for f in plot_beta(res, out.with_name('profile_noshift_beta')))}")


if __name__ == "__main__":
    sys.exit(main())
