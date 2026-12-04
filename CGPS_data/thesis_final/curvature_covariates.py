"""Curvature by participant characteristics, and FPCA of the full LAD curvature profile (exploratory, outcome-free).

    python CGPS_data/thesis_final/curvature_covariates.py [--rows DIR] [--ct-rows DIR] [--workers 8] [--limit N]
                                                         [--from-rows] [--out MD]
    python CGPS_data/thesis_final/curvature_covariates.py --check   # synthetic numbers, needs no data

Written 2026-12-04 (user: "make code that looks at how average curvature groups with the covariates, also include
average curvature taken out and then fpca the first 3 components of ONLY the full LAD, what the shapes look like and
how they go with the covariates"; then "the groupings one at a time, average curvature to sex ... for age make it to
buckets. have the visual identity of the thesis in the plots, collect them together so I can report it in the
results"). Plan generic-swimming-eagle.

No outcome is read: the analysis describes the cohort and cannot inform the prespecified tests. It is description,
not a test (no p-values).

Design:
  cohort      the analysed cohort of the text (cohort_tables.cohort on the saved feature rows, --ct-rows): plaque-free
              baseline, gradable follow-up scan, BL tracer files, all six risk factors and the follow-up time.
  groups      one covariate at a time (GROUPS): sex (women, men); age < 50, 50-59, >= 60 years; current smoking (no,
              yes); systolic BP < 120, 120-139, >= 140 mmHg; total and HDL cholesterol in tertiles over the cohort.
  part 1      average curvature of each of the nine segments (cohort_tables T_<seg>, in degrees per mm): per group n,
              mean and t 95% CI; the difference between the last and the first group (e.g. men - women, >= 60 - < 50)
              with a Welch 95% CI.
  part 1b     the same for the whole-artery average curvature of the LAD, LCx and RCA (no segments):
              curvature_feature.artery_curvature over (0, end) of each artery, as hypertension_curvature.py and
              medis_compare.tree_features (2026-12-04, user: "a version where it is RCA, LAD and LCx so no
              segments").
  part 2      the full LAD from split_trunks.split (its own ostium to its traced end) and its profile from
              curvature_feature.curvature_profile, the functions the cohort uses. Position t from 0 at the first to
              1 at the last profile point, 50 grid values by linear interpolation (as Methods 05, sec:method-fpca),
              in degrees per mm. Each curve minus the mean of its 50 values (the average curvature taken out). An LAD
              under 10 mm or with fewer than five profile points is left out (rule of Methods 05). FPCA: eigenvectors
              of the covariance of the centred curves over the 50 positions, the first K = 3 (fixed by the user, not
              chosen by bootstrap as in Methods 05), FVE of each; sign so that the eigenfunction is positive at t = 0
              (rule of app:fpca-model); scores divided by sqrt(lambda_k). Per group the mean score with its 95% CI,
              as in part 1, and the correlation of each score with the LAD average curvature (the mean of the 50
              grid values) and with log LAD length.
  differs     from Methods 05: the full LAD instead of the proximal and the mid LAD, and K fixed at 3.

The LAD grids and the three whole-artery averages (individual data) are saved in --rows (lad_profiles.csv; stays on the server) and --from-rows rebuilds
the report and figures from them.

Figures in the thesis style (setup/figure_colours.py; group means and CIs and eigenfunctions only, no dot per
participant, so aggregates), written as PDF and PNG to --rows:
  curvature_groups      six panels, one per covariate: the nine segments along x, the groups as markers with 95% CI.
  curvature_groups_arteries  the same with the LAD, LCx and RCA along x (whole-artery average).
  curvature_groups_arteries_sex_age  only the sex and age panels of it (user, 2026-12-04: two layouts).
  lad_fpca_modes        three panels, one per component: the mean raw LAD profile (average kept) and the mean plus
                        and minus 2 sqrt(lambda_k) times the eigenfunction; dashed lines at the mean proximal/mid and
                        mid/distal boundaries.
  lad_fpca_groups       six panels, one per covariate: the three components along x, the group mean scores with CI.

Writes curvature_covariates.md next to this script: aggregates only, counts 1-4 shown as <5, a mean or CI only for a
group of MIN_CELL participants (cgps_stats).
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as tdist

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # the shared modules in CGPS_data/
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))
import cohort_tables as ct  # noqa: E402
from figure_colours import INK, INK2, MUTED, SERIES  # noqa: E402  (the thesis colour scheme)

K = 3  # components (user, 2026-12-04)
GRID_N = 50  # grid values per curve (Methods 05)
MIN_LENGTH, MIN_POINTS = 10.0, 5  # an LAD below either is left out (Methods 05)
SEG_SHORT = {s: f"{p[0].lower()}{ct.ARTERY_LABEL[a]}" for a in ct.ARTERIES
             for p, s in zip(ct.PARTS, ct.NAMES[a])}  # pLAD, mLAD, ...
COVARIATES = {"sex": "Sex", "age": "Age, years", "smoking": "Current smoking", "sbp": "Systolic BP, mmHg",
              "tc": "Total cholesterol, mmol/L", "hdl": "HDL cholesterol, mmol/L"}


# ---------------------------------------------------------------- groups and summaries (pure, tested by --check)

def tertile_labels(x, nd):
    a, b = np.nanpercentile(x, [100 / 3, 200 / 3])
    return a, b, (f"< {a:.{nd}f}", f"{a:.{nd}f} to {b:.{nd}f}", f"≥ {b:.{nd}f}")


def groups(R):
    """{covariate: (ordered group labels, Series of the group of each participant)}; NaN where the value is missing."""
    out = {"sex": (("Women", "Men"), R["male"].map({0: "Women", 1: "Men"})),
           "smoking": (("No", "Yes"), R["smoking"].map({0: "No", 1: "Yes"}))}
    lab = ("< 50", "50 to 59", "≥ 60")
    out["age"] = (lab, pd.cut(R["age"], [-np.inf, 50, 60, np.inf], right=False, labels=lab).astype(object))
    lab = ("< 120", "120 to 139", "≥ 140")
    out["sbp"] = (lab, pd.cut(R["sbp"], [-np.inf, 120, 140, np.inf], right=False, labels=lab).astype(object))
    for k, nd in (("tc", 1), ("hdl", 2)):
        a, b, lab = tertile_labels(R[k], nd)
        out[k] = (lab, pd.cut(R[k], [-np.inf, a, b, np.inf], right=False, labels=lab).astype(object))
    return {k: out[k] for k in COVARIATES}


def mean_ci(x):
    """(n, mean, lower, upper) with a t 95% CI; NaN statistics below two values."""
    x = pd.Series(x, dtype=float).dropna()
    n = len(x)
    if n < 2:
        return n, np.nan, np.nan, np.nan
    m, se = x.mean(), x.std(ddof=1) / np.sqrt(n)
    h = tdist.ppf(0.975, n - 1) * se
    return n, m, m - h, m + h


def welch_diff(x, y):
    """(mean(y) - mean(x), lower, upper): Welch 95% CI."""
    x, y = pd.Series(x, dtype=float).dropna(), pd.Series(y, dtype=float).dropna()
    if len(x) < 2 or len(y) < 2:
        return np.nan, np.nan, np.nan
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    d, h = y.mean() - x.mean(), tdist.ppf(0.975, df) * np.sqrt(vx + vy)
    return d, d - h, d + h


def by_group(values, grp, order):
    """{group: (n, mean, lower, upper)} and the last-minus-first difference; statistics hidden below MIN_CELL."""
    from cgps_stats import MIN_CELL
    stats = {}
    for g in order:
        n, m, lo, hi = mean_ci(values[grp == g])
        stats[g] = (n, m, lo, hi) if n >= MIN_CELL else (n, np.nan, np.nan, np.nan)
    first, last = values[grp == order[0]], values[grp == order[-1]]
    ok = min(first.notna().sum(), last.notna().sum()) >= MIN_CELL
    return stats, (welch_diff(first, last) if ok else (np.nan,) * 3)


# ---------------------------------------------------------------- LAD profile and FPCA (pure, tested by --check)

def profile_grid(pos, kappa, pm, md):
    """(50 grid values in degrees/mm, t of the proximal/mid and mid/distal boundaries) of one profile, t from 0 at
    the first to 1 at the last profile point."""
    pos, kappa = np.asarray(pos, float), np.asarray(kappa, float)
    span = pos[-1] - pos[0]
    t = (pos - pos[0]) / span
    grid = np.degrees(np.interp(np.linspace(0, 1, GRID_N), t, kappa))
    return grid, (pm - pos[0]) / span, (md - pos[0]) / span


def fpca(X, k=K):
    """FPCA of the rows of X (curves on the grid) after each is shifted to a mean of zero. Returns the mean centred
    curve, the eigenvectors (k x grid, unit length, positive at t = 0), the eigenvalues, the FVE and the scores
    divided by sqrt(lambda)."""
    C = X - X.mean(axis=1, keepdims=True)
    mu = C.mean(axis=0)
    lam, V = np.linalg.eigh(np.cov(C - mu, rowvar=False))
    order = np.argsort(lam)[::-1]
    lam, V = np.clip(lam[order], 0, None), V[:, order].T
    V = V * np.where(V[:, :1] < 0, -1.0, 1.0)  # sign: positive at t = 0 (app:fpca-model)
    fve = lam / lam.sum()
    Z = (C - mu) @ V[:k].T / np.sqrt(lam[:k])
    return mu, V[:k], lam[:k], fve[:k], Z


# ---------------------------------------------------------------- server

def lad_profile(pid):
    """Row of one participant: the whole-artery average curvature A_<artery> (1/mm) of the LAD, LCx and RCA, and the
    grid of the full LAD or the reason it has none. One task of the pool."""
    import tracer_io
    from curvature_feature import artery_curvature, curvature_profile
    from split_trunks import graph, split

    out = {"id": pid, **{f"A_{a}": np.nan for a in ct.ARTERIES}}
    try:
        arts = split(*graph(tracer_io.tracer_tree(pid)), roots=tracer_io.tracer_ostia(pid))
    except Exception as ex:  # noqa: BLE001 - counted
        return out | {"reason": f"error:{type(ex).__name__}"}
    for a in ct.ARTERIES:
        if a in arts:
            _, _, end, _, Y, s = arts[a]
            try:
                out[f"A_{a}"] = artery_curvature(Y, s, (0.0, end))[0]
            except Exception:  # noqa: BLE001 - left missing
                pass
    if "LAD" not in arts:
        return out | {"reason": "LAD missing"}
    pm, md, end, _, Y, s = arts["LAD"]
    if end < MIN_LENGTH:
        return out | {"reason": f"LAD under {MIN_LENGTH:.0f} mm"}
    pos, kappa = curvature_profile(Y, s=s)
    if len(pos) < MIN_POINTS:
        return out | {"reason": f"fewer than {MIN_POINTS} profile points"}
    grid, tpm, tmd = profile_grid(pos, kappa, pm, md)
    return out | {"reason": "ok", "length": end, "t_pm": tpm, "t_md": tmd, **{f"g{j}": v for j, v in enumerate(grid)}}


def lad_rows(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            return pd.DataFrame(pool.map(lad_profile, ids, chunksize=4))
    return pd.DataFrame([lad_profile(pid) for pid in ids])


def analysed(ct_rows):
    """The analysed cohort of the text (rows of cohort_tables.cohort with status analysed and all risk factors)."""
    bl, fu = ct.load_sheets()
    have, F = ct.load_rows(ct_rows)
    _, P, _ = ct.cohort(bl, fu, have, F)
    return P[(P["status"] == "analysed") & P["risk_ok"]]


# ---------------------------------------------------------------- report

def fmt_stat(n, m, lo, hi, nd=2):
    from cgps_stats import count
    return f"{count(n)} | " + ("" if np.isnan(m) else f"{m:.{nd}f} ({lo:.{nd}f} to {hi:.{nd}f})")


def fmt_diff(d, nd=2):
    return "" if np.isnan(d[0]) else f"{d[0]:.{nd}f} ({d[1]:.{nd}f} to {d[2]:.{nd}f})"


def analyse(R, L):
    """Every number of the report and the figures, as a dict (no text). R: analysed cohort; L: LAD grid rows."""
    G = groups(R)
    part1 = {}
    for s in ct.SEGS:
        x = np.degrees(R[f"T_{s}"])
        part1[s] = {c: by_group(x, G[c][1], G[c][0]) for c in COVARIATES}
    W = L.drop_duplicates("id").set_index("id").reindex(R.index)
    part1b = {a: {c: by_group(np.degrees(W[f"A_{a}"]), G[c][1], G[c][0]) for c in COVARIATES} for a in ct.ARTERIES}
    ok = L[(L["reason"] == "ok") & L["id"].isin(R.index)].set_index("id")
    X = ok[[f"g{j}" for j in range(GRID_N)]].to_numpy(float)
    mu, V, lam, fve, Z = fpca(X)
    scores = pd.DataFrame(Z, index=ok.index, columns=[f"z{k + 1}" for k in range(K)])
    Gl = {c: (order, grp.reindex(ok.index)) for c, (order, grp) in G.items()}
    part2 = {k: {c: by_group(scores[f"z{k + 1}"], Gl[c][1], Gl[c][0]) for c in COVARIATES} for k in range(K)}
    avg, loglen = X.mean(axis=1), np.log(ok["length"].to_numpy(float))
    corr = {k: (np.corrcoef(Z[:, k], avg)[0, 1], np.corrcoef(Z[:, k], loglen)[0, 1]) for k in range(K)}
    left = L[L["id"].isin(R.index) & (L["reason"] != "ok")]["reason"].value_counts()
    return {"G": {c: order for c, (order, _) in G.items()}, "part1": part1, "part1b": part1b, "part2": part2, "n_R": len(R),
            "n_lad": len(ok), "left": left, "mean_raw": X.mean(axis=0), "mu": mu, "V": V, "lam": lam, "fve": fve,
            "corr": corr, "t_pm": ok["t_pm"].mean(), "t_md": ok["t_md"].mean(), "length": ok["length"].to_numpy()}


def report(A):
    from cgps_stats import MIN_CELL, count
    L = ["# Curvature by participant characteristics, and FPCA of the full LAD (curvature_covariates.py)\n",
         (f"Analysed cohort of the text ({count(A['n_R'])} participants), one covariate at a time. No outcome used; "
          f"description, not a test. Counts 1-4 shown as <5; means and CIs only for groups of {MIN_CELL}. "
          "Differences: last group minus first, Welch 95% CI.\n"),
         "## 1. Average curvature by group (degrees/mm, mean (95% CI))\n"]
    for c, name in COVARIATES.items():
        order = A["G"][c]
        L += [f"### {name}\n", "| segment | " + " | ".join(f"n {g} | {g}" for g in order)
              + f" | {order[-1]} - {order[0]} |", "|---|" + "---|---|" * len(order) + "---|"]
        for s in ct.SEGS:
            stats, d = A["part1"][s][c]
            L.append(f"| {ct.SEG_LABEL[s]} | " + " | ".join(fmt_stat(*stats[g]) for g in order) + f" | {fmt_diff(d)} |")
        L.append("")

    L += ["## 1b. Whole-artery average curvature by group (degrees/mm, mean (95% CI))\n"]
    for c, name in COVARIATES.items():
        order = A["G"][c]
        L += [f"### {name}\n", "| artery | " + " | ".join(f"n {g} | {g}" for g in order)
              + f" | {order[-1]} - {order[0]} |", "|---|" + "---|---|" * len(order) + "---|"]
        for a in ct.ARTERIES:
            stats, d = A["part1b"][a][c]
            L.append(f"| {ct.ARTERY_LABEL[a]} | " + " | ".join(fmt_stat(*stats[g]) for g in order) + f" | {fmt_diff(d)} |")
        L.append("")

    L += ["## 2. FPCA of the full LAD curvature profile, average curvature taken out\n",
          (f"LADs in the FPCA: {count(A['n_lad'])}. Grid of {GRID_N} positions from the first (t = 0) to the last "
           f"(t = 1) profile point; mean boundaries at t = {A['t_pm']:.2f} (proximal/mid) and {A['t_md']:.2f} "
           f"(mid/distal); LAD length median {np.median(A['length']):.0f} mm "
           f"(IQR {np.percentile(A['length'], 25):.0f} to {np.percentile(A['length'], 75):.0f}).\n")]
    if len(A["left"]):
        L += ["Left out of the FPCA:\n"] + ct.md_table(["reason", "participants"],
                                                         [(r, count(n)) for r, n in A["left"].items()])
    L += ct.md_table(["component", "eigenvalue (degrees/mm)^2", "FVE, %", "r with LAD average curvature",
                      "r with log LAD length"],
                     [(k + 1, f"{A['lam'][k]:.4g}", f"{100 * A['fve'][k]:.1f}", f"{A['corr'][k][0]:.2f}",
                       f"{A['corr'][k][1]:.2f}") for k in range(K)])
    L += ["Eigenfunctions (unit length over the grid, positive at t = 0) at every fifth position:\n"]
    idx = range(0, GRID_N, 5)
    L += ct.md_table(["component", *(f"t = {j / (GRID_N - 1):.2f}" for j in idx)],
                     [(k + 1, *(f"{A['V'][k][j]:.3f}" for j in idx)) for k in range(K)])
    L += ["### Scores by group (per SD of the score, mean (95% CI))\n"]
    for c, name in COVARIATES.items():
        order = A["G"][c]
        L += [f"#### {name}\n", "| component | " + " | ".join(f"n {g} | {g}" for g in order)
              + f" | {order[-1]} - {order[0]} |", "|---|" + "---|---|" * len(order) + "---|"]
        for k in range(K):
            stats, d = A["part2"][k][c]
            L.append(f"| {k + 1} | " + " | ".join(fmt_stat(*stats[g]) for g in order) + f" | {fmt_diff(d)} |")
        L.append("")
    return "\n".join(L)


# ---------------------------------------------------------------- figures

def tint(hex_, a):
    """Mix a colour towards white by a."""
    from matplotlib.colors import to_rgb
    return tuple(c + (1 - c) * a for c in to_rgb(hex_))


def darken(hex_, a):
    """Mix a colour towards INK by a."""
    from matplotlib.colors import to_rgb
    return tuple(c + (k - c) * a for c, k in zip(to_rgb(hex_), to_rgb(INK)))


def group_colours(n):
    """Ordered groups as shades of the thesis purple, light to dark (one hue: the order is the meaning)."""
    return [tint(SERIES[2], 0.55), darken(SERIES[2], 0.35)] if n == 2 else \
        [tint(SERIES[2], 0.6), SERIES[2], darken(SERIES[2], 0.45)]


def setup_mpl():
    import matplotlib as mpl
    mpl.use("Agg")
    mpl.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                         "axes.unicode_minus": False, "axes.formatter.use_mathtext": True, "font.size": 10,
                         "text.color": INK, "pdf.fonttype": 42})


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(INK2)
        ax.spines[sp].set_linewidth(0.6)
    ax.tick_params(colors=INK2, labelsize=8, width=0.6)


def tex(label):
    """A group label for the figures: cmr10 has no glyph for \u2265 or <, so they go through mathtext."""
    return label.replace("\u2265", r"$\geq$").replace("<", r"$<$")


def group_panel(ax, cells, order, xlabels, label, ylabel):
    """Markers with 95% CI bars, one column per x item and one shade per group; cells[x][group] = (n, m, lo, hi)."""
    cols = group_colours(len(order))
    off = np.linspace(-0.22, 0.22, len(order))
    for gi, g in enumerate(order):
        x, m, lo, hi = [], [], [], []
        for xi, c in enumerate(cells):
            n_, m_, lo_, hi_ = c[g]
            if not np.isnan(m_):
                x.append(xi + off[gi])
                m.append(m_)
                lo.append(m_ - lo_)
                hi.append(hi_ - m_)
        n = max(c[g][0] for c in cells)
        ax.errorbar(x, m, yerr=[lo, hi], fmt="o", ms=3.5, color=cols[gi], ecolor=cols[gi], elinewidth=1.0,
                    capsize=0, label=f"{tex(g)}\n($n$ = {n})")
    ax.set_xticks(range(len(xlabels)), xlabels)
    ax.set_xlim(-0.6, len(xlabels) - 0.4)
    ax.set_ylabel(ylabel, fontsize=8.5, color=INK2)
    ax.annotate(label, xy=(0, 1), xycoords="axes fraction", xytext=(0, 28), textcoords="offset points",
                ha="left", va="bottom", fontsize=9, color=INK)  # fixed distance above the legend, any panel height
    ax.legend(fontsize=7, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=len(order),
              handletextpad=0.3, columnspacing=1.0, borderaxespad=0.2)
    style(ax)


def save(fig, folder, name):
    out = [Path(folder) / f"{name}.pdf", Path(folder) / f"{name}.png"]
    fig.savefig(out[0])
    fig.savefig(out[1], dpi=200)
    return out


def plot(A, folder):
    import matplotlib.pyplot as plt
    setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    files = []

    fig, axes = plt.subplots(3, 2, figsize=(6.3, 8.2))
    for ax, (c, name) in zip(axes.flat, COVARIATES.items()):
        cells = [{g: A["part1"][s][c][0][g] for g in A["G"][c]} for s in ct.SEGS]
        group_panel(ax, cells, A["G"][c], [SEG_SHORT[s] for s in ct.SEGS], name, r"Curvature ($^\circ$/mm)")
        ax.tick_params(axis="x", labelrotation=90)
    fig.tight_layout(h_pad=2.2)
    files += save(fig, folder, "curvature_groups")
    plt.close(fig)

    arts = [ct.ARTERY_LABEL[a] for a in ct.ARTERIES]
    for name_, covs, size in (("curvature_groups_arteries", list(COVARIATES), (6.3, 7.4)),
                              ("curvature_groups_arteries_sex_age", ["sex", "age"], (6.3, 2.9))):
        fig, axes = plt.subplots(len(covs) // 2, 2, figsize=size, squeeze=False)
        for ax, c in zip(axes.flat, covs):
            cells = [{g: A["part1b"][a][c][0][g] for g in A["G"][c]} for a in ct.ARTERIES]
            group_panel(ax, cells, A["G"][c], arts, COVARIATES[c], r"Curvature ($^\circ$/mm)")
        fig.tight_layout(h_pad=2.2)
        files += save(fig, folder, name_)
        plt.close(fig)

    t = np.linspace(0, 1, GRID_N)
    fig, axes = plt.subplots(1, K, figsize=(6.3, 2.3), sharey=True)
    for k, ax in enumerate(axes):
        col = darken(SERIES[k], 0.15)
        step = 2 * np.sqrt(A["lam"][k]) * A["V"][k]
        for tb in (A["t_pm"], A["t_md"]):
            ax.axvline(tb, color=MUTED, lw=0.6, ls=(0, (3, 2)))
        ax.plot(t, A["mean_raw"], color=INK, lw=1.0, label="mean")
        ax.plot(t, A["mean_raw"] + step, color=col, lw=1.2, label=r"mean $+\,2\sqrt{\lambda_%d}\,\phi_%d$" % (k + 1, k + 1))
        ax.plot(t, A["mean_raw"] - step, color=col, lw=1.2, ls=(0, (4, 2)),
                label=r"mean $-\,2\sqrt{\lambda_%d}\,\phi_%d$" % (k + 1, k + 1))
        ax.text(0.01, 1.02, f"Component {k + 1}, FVE {100 * A['fve'][k]:.0f}%", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=9, color=INK)
        ax.set_xlabel("Position along the LAD, $t$", fontsize=8.5, color=INK2)
        ax.legend(fontsize=6.5, frameon=False, loc="upper right")
        style(ax)
    axes[0].set_ylabel(r"Curvature ($^\circ$/mm)", fontsize=8.5, color=INK2)
    fig.tight_layout()
    files += save(fig, folder, "lad_fpca_modes")
    plt.close(fig)

    fig, axes = plt.subplots(3, 2, figsize=(6.3, 7.4))
    for ax, (c, name) in zip(axes.flat, COVARIATES.items()):
        cells = [{g: A["part2"][k][c][0][g] for g in A["G"][c]} for k in range(K)]
        group_panel(ax, cells, A["G"][c], [f"Component {k + 1}" for k in range(K)], name, "Mean score (per SD)")
        ax.axhline(0, color=MUTED, lw=0.6)
    fig.tight_layout(h_pad=2.2)
    files += save(fig, folder, "lad_fpca_groups")
    plt.close(fig)
    return files


# ---------------------------------------------------------------- checks

def synthetic(seed=0, n=600):
    """Analysed-cohort rows with known group differences and LAD grids from two known shapes."""
    rng = np.random.default_rng(seed)
    ids = [str(i) for i in range(n)]
    R = pd.DataFrame({"male": rng.integers(0, 2, n).astype(float), "smoking": rng.integers(0, 2, n).astype(float),
                      "age": rng.uniform(40, 70, n), "sbp": rng.normal(130, 17, n), "tc": rng.normal(5.3, 1, n),
                      "hdl": rng.normal(1.6, 0.5, n)}, index=ids)
    for s in ct.SEGS:  # women 0.01 1/mm more curved in every segment
        R[f"T_{s}"] = rng.normal(0.06, 0.02, n) + 0.01 * (R["male"] == 0)
    R.loc[ids[:7], "T_dcx"] = np.nan
    t = np.linspace(0, 1, GRID_N)
    f1 = np.sin(2 * np.pi * t) - np.sin(2 * np.pi * t).mean()
    f2 = np.cos(3 * np.pi * t) - np.cos(3 * np.pi * t).mean()
    f2 = f2 - (f2 @ f1) / (f1 @ f1) * f1  # orthogonal shapes, so FPCA can recover both
    c1, c2 = rng.normal(0, 2.0, n), rng.normal(0, 0.8, n)
    X = 3.0 + c1[:, None] * f1 + c2[:, None] * f2 + rng.normal(0, 0.05, (n, GRID_N)) + rng.normal(0, 0.5, (n, 1))
    L = pd.DataFrame(X, columns=[f"g{j}" for j in range(GRID_N)])
    L.insert(0, "id", ids)
    L["reason"], L["length"], L["t_pm"], L["t_md"] = "ok", rng.uniform(80, 140, n), 0.3, 0.6
    for a in ct.ARTERIES:  # women 0.01 1/mm more curved in every artery
        L[f"A_{a}"] = rng.normal(0.06, 0.015, n) + 0.01 * (R["male"].to_numpy() == 0)
    L.loc[5, "A_CX"] = np.nan
    L.loc[:2, "reason"] = "LAD missing"
    return R, L, (f1, f2)


def check():
    import tempfile
    R, L, (f1, f2) = synthetic()
    G = groups(R)
    assert G["age"][1][R["age"] < 50].eq("< 50").all() and G["age"][1][R["age"] >= 60].eq("≥ 60").all()
    assert G["sbp"][1][(R["sbp"] >= 120) & (R["sbp"] < 140)].eq("120 to 139").all()
    assert G["sex"][1][R["male"] == 0].eq("Women").all()
    assert G["tc"][1].value_counts().min() >= len(R) // 3 - 1, "tertiles"

    stats, d = by_group(np.degrees(R["T_plad"]), G["sex"][1], G["sex"][0])
    true = -np.degrees(0.01)  # men - women
    assert d[1] < true < d[2], (d, true)
    n, m, lo, hi = stats["Women"]
    assert lo < m < hi and n == (R["male"] == 0).sum()
    assert np.isnan(by_group(pd.Series([1.0, 2, 3, 4, 5, 6]), pd.Series(list("aaaabb")), ("a", "b"))[0]["a"][1]), \
        "a group under MIN_CELL is hidden"

    pos = np.linspace(5, 105, 201)
    grid, tpm, tmd = profile_grid(pos, np.radians(0.5 + 0.01 * pos), 30.0, 55.0)
    assert np.allclose(grid, 0.5 + 0.01 * np.linspace(5, 105, GRID_N)) and np.isclose(tpm, 0.25) and np.isclose(tmd, 0.5)
    assert np.isclose((grid - grid.mean()).mean(), 0), "average taken out"

    X = L[[f"g{j}" for j in range(GRID_N)]].to_numpy(float)
    mu, V, lam, fve, Z = fpca(X)
    for k, f in enumerate((f1, f2)):
        fc = f - f.mean()
        cos = abs(V[k] @ fc) / np.linalg.norm(fc)
        assert cos > 0.99, (k, cos)
    assert (V[:, 0] > 0).all(), "sign: positive at t = 0"
    assert fve[0] > fve[1] > fve[2] and np.allclose(Z.std(axis=0, ddof=1), 1), "scores per SD"
    assert np.allclose(V @ np.ones(GRID_N), 0, atol=1e-8), "average taken out: no constant in the components"

    A = analyse(R, L)
    d = A["part1b"]["RCA"]["sex"][1]
    assert d[1] < -np.degrees(0.01) < d[2], d
    assert A["part1b"]["CX"]["sex"][0]["Women"][0] + A["part1b"]["CX"]["sex"][0]["Men"][0] == len(R) - 1
    assert A["n_lad"] == len(R) - 3 and A["left"]["LAD missing"] == 3
    text = report(A)
    for sec in ("## 1. Average curvature", "## 1b. Whole-artery", "## 2. FPCA of the full LAD", "### Scores by group", "#### Sex"):
        assert sec in text, sec
    with tempfile.TemporaryDirectory() as tmp:
        files = plot(A, tmp)
        assert all(f.exists() and f.stat().st_size > 0 for f in files) and len(files) == 10, files
    print("curvature_covariates: all checks passed")


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "curvature_covariates.md"))
    ap.add_argument("--rows", default=None, help="folder for the LAD grids and the figures")
    ap.add_argument("--ct-rows", default=None, help="folder of the saved cohort_tables feature rows")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants (1: no pool)")
    ap.add_argument("--from-rows", action="store_true", help="reuse the LAD grids of an earlier run")
    args = ap.parse_args()
    if args.check:
        check()
        return
    from cgps_stats import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "curvature_covariates")
    R = analysed(Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables"))
    if args.from_rows:
        L = pd.read_csv(rows / "lad_profiles.csv", dtype={"id": str})
    else:
        L = lad_rows(sorted(R.index, key=int)[:args.limit], args.workers)
        rows.mkdir(parents=True, exist_ok=True)
        L.to_csv(rows / "lad_profiles.csv", index=False)
    A = analyse(R, L)
    text = report(A)
    Path(args.out).write_text(text, encoding="utf-8")
    files = plot(A, rows)
    print(text)
    print(f"written to {args.out}; LAD grids and figures in {rows} ({', '.join(f.name for f in files)})")


if __name__ == "__main__":
    main()
