"""Curvature Profile Model (sec:method-fpca): registration and FPCA of the curvature profiles.

    python CGPS_data/thesis_final/s05_curvature_profile.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/s05_curvature_profile.py --check               # every check of this section, no data

Commands (each was a script of its own until 2026-12-06; its docstring is DOC_<COMMAND> below):
  covariates             Curvature by participant characteristics, and FPCA of the full LAD curvature profile (exploratory, outcome-free).
  fpca_options           Which FPCA set-up describes the curvature profiles best? A comparison of options on the LAD, LCx and RCA.
  extremes               3D views of two participants at opposite ends of one FPCA component of one segment's curvature profile, with
  registration           Registration of the coronary centerlines following Sangalli et al. (2009, JASA, Section 3), then FPCA of the
  registration_explained A visual walk-through of registration.py on made-up arteries: one page per step, drawn with the script's own

Shared functions are in helpers.py.
"""


import argparse
import os
import sys
import tempfile
import textwrap
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as tdist

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))  # figure_colours
from figure_colours import INK, INK2, MUTED, SERIES, PALETTE  # noqa: E402  (the thesis colour scheme)
import helpers  # noqa: E402


# ====================================================================================================
# covariates: was CGPS_data/thesis_final/curvature_covariates.py
# ====================================================================================================

DOC_COVARIATES = """Curvature by participant characteristics, and FPCA of the full LAD curvature profile (exploratory, outcome-free).

    python CGPS_data/thesis_final/s05_curvature_profile.py covariates [--rows DIR] [--ct-rows DIR] [--workers 8] [--limit N]
                                                         [--from-rows] [--out MD]
    python CGPS_data/thesis_final/s05_curvature_profile.py covariates --check   # synthetic numbers, needs no data

Written 2026-12-04 (user: "make code that looks at how average curvature groups with the covariates, also include
average curvature taken out and then fpca the first 3 components of ONLY the full LAD, what the shapes look like and
how they go with the covariates"; then "the groupings one at a time, average curvature to sex ... for age make it to
buckets. have the visual identity of the thesis in the plots, collect them together so I can report it in the
results"). Plan generic-swimming-eagle.

No outcome is read: the analysis describes the cohort and cannot inform the prespecified tests. It is description,
not a test (no p-values).

Design:
  cohort      the analysed cohort of the text (helpers.cohort on the saved feature rows, --ct-rows): plaque-free
              baseline, gradable follow-up scan, BL tracer files, all six risk factors and the follow-up time.
  groups      one covariate at a time (GROUPS): sex (women, men); age < 50, 50-59, >= 60 years; current smoking (no,
              yes); systolic BP < 120, 120-139, >= 140 mmHg; total and HDL cholesterol in tertiles over the cohort.
  part 1      average curvature of each of the nine segments (cohort_tables T_<seg>, in degrees per mm): per group n,
              mean and t 95% CI; the difference between the last and the first group (e.g. men - women, >= 60 - < 50)
              with a Welch 95% CI.
  part 1b     the same for the whole-artery average curvature of the LAD, LCx and RCA (no segments):
              helpers.artery_curvature over (0, end) of each artery, as s03_reliability.py (hypertension) and
              s03_reliability.tree_features (2026-12-04, user: "a version where it is RCA, LAD and LCx so no
              segments").
  part 2      the full LAD from helpers.split (its own ostium to its traced end) and its profile from
              helpers.curvature_profile, the functions the cohort uses. Position t from 0 at the first to
              1 at the last profile point, 50 grid values by linear interpolation (as Methods 05, sec:method-fpca),
              in degrees per mm. Each curve minus the mean of its 50 values (the average curvature taken out). An LAD
              under 10 mm or with fewer than five profile points is left out (rule of Methods 05). FPCA: eigenvectors
              of the covariance of the centred curves over the 50 positions, the first K = 3 (fixed by the user, not
              chosen by bootstrap as in Methods 05), FVE of each; sign so that the eigenfunction is positive at t = 0
              (rule of app:fpca-model); scores divided by sqrt(lambda_k). Per group the mean score with its 95% CI,
              as in part 1, and the correlation of each score with the LAD average curvature (the mean of the 50
              grid values) and with log LAD length.
  adjusted    (2026-12-04, user: "add the adjusted means, both versions in one figure") beside every unadjusted
              group mean: least-squares group means from one linear regression per covariate and outcome of the
              figure, value ~ group dummies + the other five risk factors (age, systolic BP, total and HDL
              cholesterol continuous, sex and smoking 0/1), predicted for each group at the mean of the other five over
              the rows of the regression, with a t 95% CI from the coefficient covariance (s^2 (X'X)^-1). The adjusted
              difference is the coefficient of the last group against the first. Answers "what would each group's mean
              be if the groups were alike in the other five factors"; still description, not a test.
  part 3      (2026-12-04, user: "could some people still have exactly this pattern ... add that, for all three
              arteries") the same FPCA on the LCx and RCA grids (same rules as the LAD). For each participant and
              component k the share of the participant's shape that is component k: xi_ik^2 / ||x_i - mu||^2 (the
              squared score over the squared deviation of the centred curve from the mean centred curve), and the
              score in SD units. Per artery and component: median share (IQR), % of participants with a share above
              50%, % with |score| > 2 SD. The high-share participants: the top 10% by share, split by the sign of the
              score, and the mean raw curve of each half (shown only for MIN_CELL participants).
  differs     from Methods 05: the full LAD instead of the proximal and the mid LAD, and K fixed at 3.

The grids of the three arteries and their whole-artery averages (individual data) are saved in --rows
(artery_profiles.csv; stays on the server; LAD columns unprefixed, LCx and RCA prefixed CX_ and RCA_) and --from-rows rebuilds
the report and figures from them.

Figures in the thesis style (setup/figure_colours.py; group means and CIs and eigenfunctions only, no dot per
participant, so aggregates), written as PDF and PNG to --rows:
  curvature_groups      six panels, one per covariate: the nine segments along x, the groups as markers with 95% CI;
                        filled = unadjusted, hollow = adjusted for the other five factors (all group figures).
  curvature_groups_arteries  the same with the LAD, LCx and RCA along x (whole-artery average).
  curvature_groups_arteries_sex_age  only the sex and age panels of it (user, 2026-12-04: two layouts).
  lad_fpca_modes        three panels, one per component: the mean raw LAD profile (average kept) and the mean plus
                        and minus 2 sqrt(lambda_k) times the eigenfunction; dashed lines at the mean proximal/mid and
                        mid/distal boundaries.
  lad_fpca_groups       six panels, one per covariate: the three components along x, the group mean scores with CI.
  fpca_share_curves     3 x 3 panels (artery x component): the mean raw profile, and the mean raw profile of the
                        high-share participants with a positive and with a negative score.

Writes curvature_covariates.md in results/: aggregates only, counts 1-4 shown as <5, a mean or CI only for a
group of MIN_CELL participants (cgps_stats).
"""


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
    from helpers import MIN_CELL
    stats = {}
    for g in order:
        n, m, lo, hi = helpers.mean_ci(values[grp == g])
        stats[g] = (n, m, lo, hi) if n >= MIN_CELL else (n, np.nan, np.nan, np.nan)
    first, last = values[grp == order[0]], values[grp == order[-1]]
    ok = min(first.notna().sum(), last.notna().sum()) >= MIN_CELL
    return stats, (welch_diff(first, last) if ok else (np.nan,) * 3)


FACTOR = {"sex": "male", "age": "age", "smoking": "smoking", "sbp": "sbp", "tc": "tc", "hdl": "hdl"}


def adjusted_by_group(values, R, c, grp, order):
    """As by_group, but each group mean adjusted for the other five risk factors: least-squares means from
    values ~ group dummies + the other five, at the mean of the other five; the difference is the last group's
    coefficient. Hidden below MIN_CELL as by_group."""
    from helpers import MIN_CELL
    others = [FACTOR[k] for k in COVARIATES if k != c]
    d = pd.DataFrame({"y": np.asarray(values, float), "g": np.asarray(grp, object)}, index=R.index).join(R[others])
    d = d.dropna()
    n_g = {g: int((d["g"] == g).sum()) for g in order}
    nan = {g: (n_g[g], np.nan, np.nan, np.nan) for g in order}
    X = np.column_stack([np.ones(len(d)), *[(d["g"] == g).to_numpy(float) for g in order[1:]],
                         d[others].to_numpy(float)])
    if len(d) <= X.shape[1] + 1 or min(n_g.values()) < 1:
        return nan, (np.nan,) * 3
    beta, *_ = np.linalg.lstsq(X, d["y"].to_numpy(float), rcond=None)
    df = len(d) - X.shape[1]
    s2 = np.sum((d["y"].to_numpy(float) - X @ beta) ** 2) / df
    cov = s2 * np.linalg.pinv(X.T @ X)
    q = tdist.ppf(0.975, df)
    xbar = d[others].mean().to_numpy(float)
    stats = {}
    for i, g in enumerate(order):
        v = np.r_[1.0, [float(i == j) for j in range(1, len(order))], xbar]
        m, se = v @ beta, np.sqrt(v @ cov @ v)
        stats[g] = (n_g[g], m, m - q * se, m + q * se) if n_g[g] >= MIN_CELL else nan[g]
    j = len(order) - 1  # coefficient of the last group against the first
    diff = (beta[j], beta[j] - q * np.sqrt(cov[j, j]), beta[j] + q * np.sqrt(cov[j, j]))
    ok = min(n_g[order[0]], n_g[order[-1]]) >= MIN_CELL
    return stats, (diff if ok else (np.nan,) * 3)


# ---------------------------------------------------------------- LAD profile and FPCA (pure, tested by --check)

def profile_grid(pos, kappa, pm, md):
    """(50 grid values in degrees/mm, t of the proximal/mid and mid/distal boundaries) of one profile, t from 0 at
    the first to 1 at the last profile point."""
    pos, kappa = np.asarray(pos, float), np.asarray(kappa, float)
    span = pos[-1] - pos[0]
    t = (pos - pos[0]) / span
    grid = np.degrees(np.interp(np.linspace(0, 1, helpers.GRID_N), t, kappa))
    return grid, (pm - pos[0]) / span, (md - pos[0]) / span


TOP_SHARE = 0.9


def shares(X, k=helpers.K):
    """Per participant and component: the share of the participant's shape that is the component (squared score
    over the squared deviation of the centred curve from the mean centred curve), and the score in SD units."""
    C = X - X.mean(axis=1, keepdims=True)
    mu, V, lam, fve, Z = helpers.fpca(X, k)
    D = C - mu
    xi = D @ V.T
    return xi ** 2 / np.maximum((D ** 2).sum(axis=1, keepdims=True), 1e-300), Z, (mu, V, lam, fve)


def share_summary(X, k=helpers.K):
    """Per component: median, quartiles, % above 50%, % |score| > 2 SD, and the mean raw curves (with n) of the
    high-share participants with a positive and with a negative score."""
    S, Z, (_, V, lam, fve) = shares(X, k)
    out = []
    for j in range(k):
        top = S[:, j] >= np.quantile(S[:, j], TOP_SHARE)
        hi = {sgn: X[top & (np.sign(Z[:, j]) == sgn)] for sgn in (1, -1)}
        out.append({"q": np.percentile(S[:, j], [25, 50, 75]), "above50": 100 * np.mean(S[:, j] > 0.5),
                    "beyond2": 100 * np.mean(np.abs(Z[:, j]) > 2), "fve": fve[j],
                    "curves": {sgn: (len(c), c.mean(axis=0) if len(c) else None) for sgn, c in hi.items()}})
    return out


# ---------------------------------------------------------------- server

def col(a, name):
    """Column of an artery's grid fields: the LAD unprefixed (as before 2026-12-04), the LCx and RCA prefixed."""
    return name if a == "LAD" else f"{a}_{name}"


def profile_row(pid):
    """Row of one participant: the whole-artery average curvature A_<artery> (1/mm) of the LAD, LCx and RCA, and the
    grid of each artery or the reason it has none. One task of the pool."""
    from helpers import artery_curvature, curvature_profile
    from helpers import graph, split

    out = {"id": pid, **{f"A_{a}": np.nan for a in helpers.ARTERIES}}
    try:
        arts = split(*graph(helpers.tracer_tree(pid)), roots=helpers.tracer_ostia(pid))
    except Exception as ex:  # noqa: BLE001 - counted
        return out | {col(a, "reason"): f"error:{type(ex).__name__}" for a in helpers.ARTERIES}
    for a in helpers.ARTERIES:
        if a in arts:
            _, _, end, _, Y, s = arts[a]
            try:
                out[f"A_{a}"] = artery_curvature(Y, s, (0.0, end))[0]
            except Exception:  # noqa: BLE001 - left missing
                pass
    for a in helpers.ARTERIES:
        name = helpers.ARTERY_LABEL[a]
        if a not in arts:
            out[col(a, "reason")] = f"{name} missing"
            continue
        pm, md, end, _, Y, s = arts[a]
        if end < helpers.MIN_LENGTH:
            out[col(a, "reason")] = f"{name} under {helpers.MIN_LENGTH:.0f} mm"
            continue
        pos, kappa = curvature_profile(Y, s=s)
        if len(pos) < helpers.MIN_POINTS:
            out[col(a, "reason")] = f"fewer than {helpers.MIN_POINTS} profile points"
            continue
        grid, tpm, tmd = profile_grid(pos, kappa, pm, md)
        out |= {col(a, "reason"): "ok", col(a, "length"): end, col(a, "t_pm"): tpm, col(a, "t_md"): tmd,
                **{col(a, f"g{j}"): v for j, v in enumerate(grid)}}
    return out


def profile_rows(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            return pd.DataFrame(pool.map(profile_row, ids, chunksize=4))
    return pd.DataFrame([profile_row(pid) for pid in ids])


def analysed(ct_rows):
    """The analysed cohort of the text (rows of cohort_tables.cohort with status analysed and all risk factors)."""
    bl, fu = helpers.cohort_sheets()
    have, F = helpers.load_rows(ct_rows)
    _, P, _ = helpers.cohort(bl, fu, have, F)
    return P[(P["status"] == "analysed") & P["risk_ok"]]


# ---------------------------------------------------------------- report

def fmt_stat(n, m, lo, hi, nd=2):
    from helpers import count
    return f"{count(n)} | " + ("" if np.isnan(m) else f"{m:.{nd}f} ({lo:.{nd}f} to {hi:.{nd}f})")


def fmt_diff(d, nd=2):
    return "" if np.isnan(d[0]) else f"{d[0]:.{nd}f} ({d[1]:.{nd}f} to {d[2]:.{nd}f})"


def analyse_covariates(R, L):
    """Every number of the report and the figures, as a dict (no text). R: analysed cohort; L: LAD grid rows."""
    G = groups(R)
    def both(x, Rx, Gx):
        """{covariate: unadjusted} and {covariate: adjusted} for one set of values."""
        return ({c: by_group(x, Gx[c][1], Gx[c][0]) for c in COVARIATES},
                {c: adjusted_by_group(x, Rx, c, Gx[c][1], Gx[c][0]) for c in COVARIATES})

    part1, part1a = {}, {}
    for s in helpers.SEGS:
        part1[s], part1a[s] = both(np.degrees(R[f"T_{s}"]), R, G)
    W = L.drop_duplicates("id").set_index("id").reindex(R.index)
    part1b, part1ba = {}, {}
    for a in helpers.ARTERIES:
        part1b[a], part1ba[a] = both(np.degrees(W[f"A_{a}"]), R, G)
    def grids(a):
        """(rows of the participants of R with a grid of artery a, their grid matrix)."""
        o = L[(L[col(a, "reason")] == "ok") & L["id"].isin(R.index)].set_index("id")
        return o, o[[col(a, f"g{j}") for j in range(helpers.GRID_N)]].to_numpy(float)

    part3 = {}
    for a in helpers.ARTERIES:
        o, Xa = grids(a)
        part3[a] = {"n": len(o), "summary": share_summary(Xa), "mean_raw": Xa.mean(axis=0),
                    "t_pm": o[col(a, "t_pm")].mean(), "t_md": o[col(a, "t_md")].mean()}
    ok, X = grids("LAD")
    mu, V, lam, fve, Z = helpers.fpca(X)
    scores = pd.DataFrame(Z, index=ok.index, columns=[f"z{k + 1}" for k in range(helpers.K)])
    Gl = {c: (order, grp.reindex(ok.index)) for c, (order, grp) in G.items()}
    part2, part2a = {}, {}
    for k in range(helpers.K):
        part2[k], part2a[k] = both(scores[f"z{k + 1}"], R.reindex(ok.index), Gl)
    avg, loglen = X.mean(axis=1), np.log(ok["length"].to_numpy(float))
    corr = {k: (np.corrcoef(Z[:, k], avg)[0, 1], np.corrcoef(Z[:, k], loglen)[0, 1]) for k in range(helpers.K)}
    left = L[L["id"].isin(R.index) & (L["reason"] != "ok")]["reason"].value_counts()  # LAD
    return {"G": {c: order for c, (order, _) in G.items()}, "part1": part1, "part1b": part1b, "part2": part2,
            "part1a": part1a, "part1ba": part1ba, "part2a": part2a, "part3": part3, "n_R": len(R),
            "n_lad": len(ok), "left": left, "mean_raw": X.mean(axis=0), "mu": mu, "V": V, "lam": lam, "fve": fve,
            "corr": corr, "t_pm": ok["t_pm"].mean(), "t_md": ok["t_md"].mean(), "length": ok["length"].to_numpy()}


def report_covariates(A):
    from helpers import MIN_CELL, count
    L = ["# Curvature by participant characteristics, and FPCA of the full LAD (curvature_covariates.py)\n",
         (f"Analysed cohort of the text ({count(A['n_R'])} participants), one covariate at a time. No outcome used; "
          f"description, not a test. Counts 1-4 shown as <5; means and CIs only for groups of {MIN_CELL}. "
          "Differences: last group minus first, Welch 95% CI. Rows marked adjusted: least-squares group means "
          "adjusted for the other five risk factors (at their mean), and the difference as the regression "
          "coefficient of the last group against the first, t 95% CI.\n"),
         "## 1. Average curvature by group (degrees/mm, mean (95% CI))\n"]
    for c, name in COVARIATES.items():
        order = A["G"][c]
        L += [f"### {name}\n", "| segment | " + " | ".join(f"n {g} | {g}" for g in order)
              + f" | {order[-1]} - {order[0]} |", "|---|" + "---|---|" * len(order) + "---|"]
        for s in helpers.SEGS:
            for tag, key in (("", "part1"), (", adjusted", "part1a")):
                stats, d = A[key][s][c]
                L.append(f"| {helpers.SEG_LABEL[s]}{tag} | " + " | ".join(fmt_stat(*stats[g]) for g in order)
                         + f" | {fmt_diff(d)} |")
        L.append("")

    L += ["## 1b. Whole-artery average curvature by group (degrees/mm, mean (95% CI))\n"]
    for c, name in COVARIATES.items():
        order = A["G"][c]
        L += [f"### {name}\n", "| artery | " + " | ".join(f"n {g} | {g}" for g in order)
              + f" | {order[-1]} - {order[0]} |", "|---|" + "---|---|" * len(order) + "---|"]
        for a in helpers.ARTERIES:
            for tag, key in (("", "part1b"), (", adjusted", "part1ba")):
                stats, d = A[key][a][c]
                L.append(f"| {helpers.ARTERY_LABEL[a]}{tag} | " + " | ".join(fmt_stat(*stats[g]) for g in order)
                         + f" | {fmt_diff(d)} |")
        L.append("")

    L += ["## 2. FPCA of the full LAD curvature profile, average curvature taken out\n",
          (f"LADs in the FPCA: {count(A['n_lad'])}. Grid of {helpers.GRID_N} positions from the first (t = 0) to the last "
           f"(t = 1) profile point; mean boundaries at t = {A['t_pm']:.2f} (proximal/mid) and {A['t_md']:.2f} "
           f"(mid/distal); LAD length median {np.median(A['length']):.0f} mm "
           f"(IQR {np.percentile(A['length'], 25):.0f} to {np.percentile(A['length'], 75):.0f}).\n")]
    if len(A["left"]):
        L += ["Left out of the FPCA:\n"] + helpers.md_table(["reason", "participants"],
                                                         [(r, count(n)) for r, n in A["left"].items()])
    L += helpers.md_table(["component", "eigenvalue (degrees/mm)^2", "FVE, %", "r with LAD average curvature",
                      "r with log LAD length"],
                     [(k + 1, f"{A['lam'][k]:.4g}", f"{100 * A['fve'][k]:.1f}", f"{A['corr'][k][0]:.2f}",
                       f"{A['corr'][k][1]:.2f}") for k in range(helpers.K)])
    L += ["Eigenfunctions (unit length over the grid, positive at t = 0) at every fifth position:\n"]
    idx = range(0, helpers.GRID_N, 5)
    L += helpers.md_table(["component", *(f"t = {j / (helpers.GRID_N - 1):.2f}" for j in idx)],
                     [(k + 1, *(f"{A['V'][k][j]:.3f}" for j in idx)) for k in range(helpers.K)])
    L += ["### Scores by group (per SD of the score, mean (95% CI))\n"]
    for c, name in COVARIATES.items():
        order = A["G"][c]
        L += [f"#### {name}\n", "| component | " + " | ".join(f"n {g} | {g}" for g in order)
              + f" | {order[-1]} - {order[0]} |", "|---|" + "---|---|" * len(order) + "---|"]
        for k in range(helpers.K):
            for tag, key in (("", "part2"), (", adjusted", "part2a")):
                stats, d = A[key][k][c]
                L.append(f"| {k + 1}{tag} | " + " | ".join(fmt_stat(*stats[g]) for g in order) + f" | {fmt_diff(d)} |")
        L.append("")

    L += ["## 3. How much of each participant's shape is each component (LAD, LCx, RCA)\n",
          ("Same FPCA in each artery (average curvature taken out, K = 3). Share: squared score over the participant's "
           "squared deviation from the mean shape (1 = the shape is exactly this component). High-share "
           f"participants: the top {100 * (1 - TOP_SHARE):.0f}% by share, split by the sign of the score; their mean "
           "curves are in fpca_share_curves.\n"),
          "| artery | curves | component | FVE (%) | share, median (IQR) (%) | share > 50% (%) | abs(score) > 2 SD (%) "
          "| high share, positive / negative score |", "|---|---|---|---|---|---|---|---|"]
    for a in helpers.ARTERIES:
        P3 = A["part3"][a]
        for j, s in enumerate(P3["summary"]):
            q = 100 * s["q"]
            L.append(f"| {helpers.ARTERY_LABEL[a]} | {count(P3['n'])} | {j + 1} | {100 * s['fve']:.1f} | {q[1]:.1f} "
                     f"({q[0]:.1f} to {q[2]:.1f}) | {s['above50']:.1f} | {s['beyond2']:.1f} | "
                     f"{count(s['curves'][1][0])} / {count(s['curves'][-1][0])} |")
    L.append("")
    return "\n".join(L)


def tex(label):
    """A group label for the figures: cmr10 has no glyph for \u2265 or <, so they go through mathtext."""
    return label.replace("\u2265", r"$\geq$").replace("<", r"$<$")


def group_panel(ax, cells, order, xlabels, label, ylabel, adj=None):
    """Markers with 95% CI bars, one column per x item and one shade per group; cells[x][group] = (n, m, lo, hi).
    adj: the adjusted cells in the same form, drawn hollow just right of each unadjusted marker."""
    cols = helpers.group_colours(len(order))
    off = np.linspace(-0.22, 0.22, len(order))
    pair = 0.055 if adj is not None else 0.0
    for gi, g in enumerate(order):
        for which, shift in ((cells, -pair), (adj, pair)):
            if which is None:
                continue
            x, m, lo, hi = [], [], [], []
            for xi, c in enumerate(which):
                n_, m_, lo_, hi_ = c[g]
                if not np.isnan(m_):
                    x.append(xi + off[gi] + shift)
                    m.append(m_)
                    lo.append(m_ - lo_)
                    hi.append(hi_ - m_)
            hollow = which is adj
            n = max(c[g][0] for c in cells)
            ax.errorbar(x, m, yerr=[lo, hi], fmt="o", ms=3.5, color=cols[gi], ecolor=cols[gi], elinewidth=1.0,
                        capsize=0, mfc="white" if hollow else cols[gi], mew=1.0,
                        label=None if hollow else f"{tex(g)}\n($n$ = {n})")
    ax.set_xticks(range(len(xlabels)), xlabels)
    ax.set_xlim(-0.6, len(xlabels) - 0.4)
    ax.set_ylabel(ylabel, fontsize=8.5, color=INK2)
    ax.annotate(label, xy=(0, 1), xycoords="axes fraction", xytext=(0, 28), textcoords="offset points",
                ha="left", va="bottom", fontsize=9, color=INK)  # fixed distance above the legend, any panel height
    ax.legend(fontsize=7, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=len(order),
              handletextpad=0.3, columnspacing=1.0, borderaxespad=0.2)
    helpers.style(ax)


def add_key(fig):
    """One key for the whole figure: filled = unadjusted, hollow = adjusted for the other five factors."""
    from matplotlib.lines import Line2D
    h = [Line2D([], [], ls="", marker="o", ms=4, color=INK2),
         Line2D([], [], ls="", marker="o", ms=4, color=INK2, mfc="white", mew=1.0)]
    fig.legend(h, ["unadjusted", "adjusted for the other five risk factors"], loc="lower center", ncol=2,
               fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, 0.0))


def save(fig, folder, name):
    out = [Path(folder) / f"{name}.pdf", Path(folder) / f"{name}.png"]
    fig.savefig(out[0])
    fig.savefig(out[1], dpi=200)
    return out


def plot_covariates(A, folder):
    import matplotlib.pyplot as plt
    helpers.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    files = []

    fig, axes = plt.subplots(3, 2, figsize=(6.3, 8.2))
    for ax, (c, name) in zip(axes.flat, COVARIATES.items()):
        cells = [{g: A["part1"][s][c][0][g] for g in A["G"][c]} for s in helpers.SEGS]
        adj = [{g: A["part1a"][s][c][0][g] for g in A["G"][c]} for s in helpers.SEGS]
        group_panel(ax, cells, A["G"][c], [helpers.SEG_SHORT[s] for s in helpers.SEGS], name, r"Curvature ($^\circ$/mm)", adj)
        ax.tick_params(axis="x", labelrotation=90)
    add_key(fig)
    fig.tight_layout(h_pad=2.2, rect=(0, 0.03, 1, 1))
    files += save(fig, folder, "curvature_groups")
    plt.close(fig)

    arts = [helpers.ARTERY_LABEL[a] for a in helpers.ARTERIES]
    for name_, covs, size in (("curvature_groups_arteries", list(COVARIATES), (6.3, 7.4)),
                              ("curvature_groups_arteries_sex_age", ["sex", "age"], (6.3, 2.9))):
        fig, axes = plt.subplots(len(covs) // 2, 2, figsize=size, squeeze=False)
        for ax, c in zip(axes.flat, covs):
            cells = [{g: A["part1b"][a][c][0][g] for g in A["G"][c]} for a in helpers.ARTERIES]
            adj = [{g: A["part1ba"][a][c][0][g] for g in A["G"][c]} for a in helpers.ARTERIES]
            group_panel(ax, cells, A["G"][c], arts, COVARIATES[c], r"Curvature ($^\circ$/mm)", adj)
        add_key(fig)
        fig.tight_layout(h_pad=2.2, rect=(0, 0.07 if len(covs) == 2 else 0.03, 1, 1))
        files += save(fig, folder, name_)
        plt.close(fig)

    t = np.linspace(0, 1, helpers.GRID_N)
    fig, axes = plt.subplots(1, helpers.K, figsize=(6.3, 2.3), sharey=True)
    for k, ax in enumerate(axes):
        col = helpers.darken(SERIES[k], 0.15)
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
        helpers.style(ax)
    axes[0].set_ylabel(r"Curvature ($^\circ$/mm)", fontsize=8.5, color=INK2)
    fig.tight_layout()
    files += save(fig, folder, "lad_fpca_modes")
    plt.close(fig)

    fig, axes = plt.subplots(3, 2, figsize=(6.3, 7.4))
    for ax, (c, name) in zip(axes.flat, COVARIATES.items()):
        cells = [{g: A["part2"][k][c][0][g] for g in A["G"][c]} for k in range(helpers.K)]
        adj = [{g: A["part2a"][k][c][0][g] for g in A["G"][c]} for k in range(helpers.K)]
        group_panel(ax, cells, A["G"][c], [f"Component {k + 1}" for k in range(helpers.K)], name, "Mean score (per SD)", adj)
        ax.axhline(0, color=MUTED, lw=0.6)
    add_key(fig)
    fig.tight_layout(h_pad=2.2, rect=(0, 0.03, 1, 1))
    files += save(fig, folder, "lad_fpca_groups")
    plt.close(fig)

    from helpers import MIN_CELL
    from matplotlib.lines import Line2D
    fig, axes = plt.subplots(len(helpers.ARTERIES), helpers.K, figsize=(6.3, 6.4), sharex=True, sharey="row")
    for r, a in enumerate(helpers.ARTERIES):
        P3 = A["part3"][a]
        for j in range(helpers.K):
            ax, s = axes[r, j], P3["summary"][j]
            c_ = helpers.darken(SERIES[j], 0.15)
            for tb in (P3["t_pm"], P3["t_md"]):
                ax.axvline(tb, color=MUTED, lw=0.6, ls=(0, (3, 2)))
            ax.plot(t, P3["mean_raw"], color=INK, lw=1.0)
            for sgn, ls in ((1, "-"), (-1, (0, (4, 2)))):
                n, curve = s["curves"][sgn]
                if n >= MIN_CELL:
                    ax.plot(t, curve, color=c_, lw=1.2, ls=ls)
            ax.text(0.98, 0.96, f"median share {100 * s['q'][1]:.0f}%\nshare $>$ 50%: {s['above50']:.0f}%",
                    transform=ax.transAxes, ha="right", va="top", fontsize=6.5, color=INK2)
            helpers.style(ax)
            if r == 0:
                ax.annotate(f"Component {j + 1}", xy=(0, 1), xycoords="axes fraction", xytext=(0, 4),
                            textcoords="offset points", ha="left", va="bottom", fontsize=9, color=INK)
            if r == len(helpers.ARTERIES) - 1:
                ax.set_xlabel("Position along the artery, $t$", fontsize=8.5, color=INK2)
        axes[r, 0].set_ylabel(f"{helpers.ARTERY_LABEL[a]}\ncurvature ($^\\circ$/mm)", fontsize=8.5, color=INK2)
    h = [Line2D([], [], color=INK, lw=1.0), Line2D([], [], color=INK2, lw=1.2),
         Line2D([], [], color=INK2, lw=1.2, ls=(0, (4, 2)))]
    fig.legend(h, ["mean of all", f"top {100 * (1 - TOP_SHARE):.0f}% by share, positive score",
                   f"top {100 * (1 - TOP_SHARE):.0f}% by share, negative score"],
               loc="lower center", ncol=3, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    files += save(fig, folder, "fpca_share_curves")
    plt.close(fig)
    return files


# ---------------------------------------------------------------- checks

def synthetic_covariates(seed=0, n=600):
    """Analysed-cohort rows with known group differences and LAD grids from two known shapes."""
    rng = np.random.default_rng(seed)
    ids = [str(i) for i in range(n)]
    R = pd.DataFrame({"male": rng.integers(0, 2, n).astype(float), "smoking": rng.integers(0, 2, n).astype(float),
                      "age": rng.uniform(40, 70, n), "sbp": rng.normal(130, 17, n), "tc": rng.normal(5.3, 1, n),
                      "hdl": rng.normal(1.6, 0.5, n)}, index=ids)
    for s in helpers.SEGS:  # women 0.01 1/mm more curved in every segment
        R[f"T_{s}"] = rng.normal(0.06, 0.02, n) + 0.01 * (R["male"] == 0)
    R.loc[ids[:7], "T_dcx"] = np.nan
    t = np.linspace(0, 1, helpers.GRID_N)
    f1 = np.sin(2 * np.pi * t) - np.sin(2 * np.pi * t).mean()
    f2 = np.cos(3 * np.pi * t) - np.cos(3 * np.pi * t).mean()
    f2 = f2 - (f2 @ f1) / (f1 @ f1) * f1  # orthogonal shapes, so FPCA can recover both
    c1, c2 = rng.normal(0, 2.0, n), rng.normal(0, 0.8, n)
    X = 3.0 + c1[:, None] * f1 + c2[:, None] * f2 + rng.normal(0, 0.05, (n, helpers.GRID_N)) + rng.normal(0, 0.5, (n, 1))
    L = pd.DataFrame(X, columns=[f"g{j}" for j in range(helpers.GRID_N)])
    L.insert(0, "id", ids)
    L["reason"], L["length"], L["t_pm"], L["t_md"] = "ok", rng.uniform(80, 140, n), 0.3, 0.6
    for a in helpers.ARTERIES:  # women 0.01 1/mm more curved in every artery
        L[f"A_{a}"] = rng.normal(0.06, 0.015, n) + 0.01 * (R["male"].to_numpy() == 0)
    L.loc[5, "A_CX"] = np.nan
    L.loc[:2, "reason"] = "LAD missing"
    for a in ("CX", "RCA"):  # same shapes, other noise
        Xa = 3.0 + c1[:, None] * f1 + c2[:, None] * f2 + rng.normal(0, 0.05, (n, helpers.GRID_N))
        L = pd.concat([L, pd.DataFrame(Xa, columns=[col(a, f"g{j}") for j in range(helpers.GRID_N)])], axis=1)
        L[col(a, "reason")], L[col(a, "length")], L[col(a, "t_pm")], L[col(a, "t_md")] = "ok", 80.0, 0.3, 0.6
    L.loc[3, "RCA_reason"] = "RCA missing"
    return R, L, (f1, f2)


def check_covariates():
    import tempfile
    R, L, (f1, f2) = synthetic_covariates()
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
    assert np.allclose(grid, 0.5 + 0.01 * np.linspace(5, 105, helpers.GRID_N)) and np.isclose(tpm, 0.25) and np.isclose(tmd, 0.5)
    assert np.isclose((grid - grid.mean()).mean(), 0), "average taken out"

    X = L[[f"g{j}" for j in range(helpers.GRID_N)]].to_numpy(float)
    mu, V, lam, fve, Z = helpers.fpca(X)
    for k, f in enumerate((f1, f2)):
        fc = f - f.mean()
        cos = abs(V[k] @ fc) / np.linalg.norm(fc)
        assert cos > 0.99, (k, cos)
    assert (V[:, 0] > 0).all(), "sign: positive at t = 0"
    assert fve[0] > fve[1] > fve[2] and np.allclose(Z.std(axis=0, ddof=1), 1), "scores per SD"
    assert np.allclose(V @ np.ones(helpers.GRID_N), 0, atol=1e-8), "average taken out: no constant in the components"

    rng = np.random.default_rng(3)  # women older; curvature depends on age only: the sex gap goes when adjusted
    R2 = R.copy()
    R2["age"] = rng.normal(55, 6, len(R2)) + 8 * (R2["male"] == 0)
    y = 0.05 * R2["age"] + rng.normal(0, 0.3, len(R2))
    g2 = groups(R2)["sex"][1]
    raw = by_group(y, g2, ("Women", "Men"))[1]
    adj_stats, adj = adjusted_by_group(y, R2, "sex", g2, ("Women", "Men"))
    assert raw[2] < 0 and adj[1] < 0 < adj[2], (raw, adj)
    assert abs(adj_stats["Women"][1] - adj_stats["Men"][1] - (-adj[0])) < 1e-9, "difference = coefficient"
    st, _ = adjusted_by_group(R["age"] * 0 + 1.0, R, "age", groups(R)["age"][1], groups(R)["age"][0])
    assert all(abs(v[1] - 1) < 1e-9 for v in st.values()), "a constant has adjusted means equal to it"

    t_ = np.linspace(0, 1, helpers.GRID_N)
    pure = np.r_[[3 + 2 * f1], [3 - 2 * f1], [3 + 0 * t_ + f2]]  # two pure component-1 curves, one pure other shape
    Xs = np.vstack([pure, 3.0 + np.random.default_rng(4).normal(0, 1, (200, 1)) * f2
                    + np.random.default_rng(5).normal(0, 0.3, (200, helpers.GRID_N))])
    S, Zs, _ = shares(Xs)
    assert np.all((S >= 0) & (S <= 1 + 1e-9)), "a share lies in [0, 1]"
    assert S[:3].sum(axis=1).max() <= 1 + 1e-9

    A = analyse_covariates(R, L)
    assert A["part3"]["RCA"]["n"] == len(R) - 1 and A["part3"]["LAD"]["n"] == len(R) - 3
    s1 = A["part3"]["CX"]["summary"][0]
    assert s1["q"][1] > 0.5 and s1["curves"][1][0] + s1["curves"][-1][0] >= len(R) * (1 - TOP_SHARE) - 1, s1["q"]
    d = A["part1b"]["RCA"]["sex"][1]
    assert d[1] < -np.degrees(0.01) < d[2], d
    assert A["part1b"]["CX"]["sex"][0]["Women"][0] + A["part1b"]["CX"]["sex"][0]["Men"][0] == len(R) - 1
    assert A["n_lad"] == len(R) - 3 and A["left"]["LAD missing"] == 3
    text = report_covariates(A)
    for sec in ("## 3. How much of each participant", "| RCA |", "## 1. Average curvature", "## 1b. Whole-artery", "## 2. FPCA of the full LAD", "### Scores by group", "#### Sex"):
        assert sec in text, sec
    with tempfile.TemporaryDirectory() as tmp:
        files = plot_covariates(A, tmp)
        assert all(f.exists() and f.stat().st_size > 0 for f in files) and len(files) == 12, files
    print("curvature_covariates: all checks passed")


# ---------------------------------------------------------------- main

def main_covariates():
    ap = argparse.ArgumentParser(description=DOC_COVARIATES, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "curvature_covariates.md"))
    ap.add_argument("--rows", default=None, help="folder for the LAD grids and the figures")
    ap.add_argument("--ct-rows", default=None, help="folder of the saved cohort_tables feature rows")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants (1: no pool)")
    ap.add_argument("--from-rows", action="store_true", help="reuse the LAD grids of an earlier run")
    args = ap.parse_args()
    if args.check:
        check_covariates()
        return
    from helpers import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "curvature_covariates")
    R = analysed(Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables"))
    if args.from_rows:
        L = pd.read_csv(rows / "artery_profiles.csv", dtype={"id": str})
    else:
        L = profile_rows(sorted(R.index, key=int)[:args.limit], args.workers)
        rows.mkdir(parents=True, exist_ok=True)
        L.to_csv(rows / "artery_profiles.csv", index=False)
    A = analyse_covariates(R, L)
    text = report_covariates(A)
    Path(args.out).write_text(text, encoding="utf-8")
    files = plot_covariates(A, rows)
    print(text)
    print(f"written to {args.out}; LAD grids and figures in {rows} ({', '.join(f.name for f in files)})")


# ====================================================================================================
# fpca_options: was CGPS_data/thesis_final/fpca_options.py
# ====================================================================================================

DOC_FPCA_OPTIONS = """Which FPCA set-up describes the curvature profiles best? A comparison of options on the LAD, LCx and RCA.

    python CGPS_data/thesis_final/s05_curvature_profile.py fpca_options [--rows DIR] [--ct-rows DIR] [--workers 8] [--limit N]
                                                  [--boot 200] [--from-rows] [--out MD]
    python CGPS_data/thesis_final/s05_curvature_profile.py fpca_options --check   # synthetic profiles, needs no data

Written 2026-12-04 (user: "make a test for the different fpca options, so we can choose the best one for all rca, lad
and lcx, it might be to do segment wise, maybe I should consider smoothing before running fpca"), after the full-LAD
FPCA of s05_curvature_profile.py (covariates) explained only 15%, 9% and 6% of the variation with its first three components.

No outcome is read, so the choice can be made before the outcome is linked (as Methods 05 requires for K).

Profiles: the analysed cohort of the text (s05_curvature_profile.analysed); per artery the profile of
helpers.curvature_profile on the helpers.split artery (the cohort's functions) and its segment
boundaries pm and md. Raw profiles (individual data) are saved in --rows and stay on the server.

Options (every combination is one set-up):
  unit        the whole artery, or one segment (proximal, mid, distal; the profile points inside it).
  alignment   whole artery only. uniform: t from 0 at the first to 1 at the last profile point (Methods 05).
              landmark: piecewise linear in arc length, so that the proximal/mid and mid/distal boundaries of every
              participant land at the same t (the cohort mean of their uniform t), so a bend at a boundary is at the
              same t in everyone. A segment is aligned at its two ends by construction.
  smoothing   none, or a Gaussian kernel average along arc length with an SD of 2 or 5 mm, applied to the profile of
              the whole artery before it is cut or put on the grid (so segment ends are not edge points). The
              curvature itself already averages over its 5 mm chords (Methods 02c, no separate smoothing).
Then, as in s05_curvature_profile.py (covariates) and Methods 05: 50 grid values (degrees/mm), each curve minus its own mean, FPCA
of the covariance; a curve under 10 mm or with fewer than five profile points is left out.

Measures of each set-up:
  FVE         of components 1 to 3 and their sum; K80, the components needed for 80% of the variation.
  stability   Methods 05 / app:fpca-model: FPCA on --boot bootstrap samples of the curves; for each of the first
              five components the median over samples of the largest |cos| with a component of the sample (1: the
              shape returns unchanged up to its sign). K stable: the components with median |cos| >= 0.9 before
              the first one below.
  roughness   of components 1 to 3: the mean sum of squared second differences of the unit-length eigenfunction
              (0 for a straight line; grows with wiggles), to tell broad shapes from noise.

Pooling check (2026-12-04, user: "we should have all the main arteries like the curvature model", then "yes" to a
check before pooling): could one FPCA serve all nine segments of the curvature GLMM? For each segment, the curves
(segment ends aligned, each minus its own mean) minus the segment's mean shape, so the shape a segment has by design is
removed and only how participants deviate from it remains. Three FPCAs of these deviations: the segment's own, one
pooled over all nine segments, one pooled over the three segments of its artery. Per segment: captured, the variance
the pooled first K components hold in that segment as a % of what its own first K hold (100: pooling loses nothing),
and for each own component its length inside the span of the pooled first K (1: fully described by them). Stability of
the pooled FPCAs as above, but resampling participants, so all segments of a participant enter a sample together.
Run for every smoothing level; the figure (fpca_pooling, --pool-smooth) overlays per artery and component the nine
own components (proximal yellow, mid pink, distal purple, the colours of the thesis) on the pooled ones.

How to choose (also printed in the report): smoothing always raises the FVE, since it removes variation no component
can hold, so the FVE alone favours the most smoothing. Prefer the simplest set-up whose first components are
stable and broad, and smooth only as much as needed for that; a smoothing SD at or below the 5 mm chord changes the
profile little. The chosen set-up must then be written into Methods 05 (it now says uniform t, no smoothing, the
proximal and mid LAD).

Writes fpca_options.md in results/ (aggregates only, counts 1-4 as <5) and, per artery, a figure of the
eigenfunctions of the whole-artery set-ups (fpca_options_<artery>.pdf/.png in --rows; shapes only, no participant)
and one of each segment's own FPCA at every smoothing level (fpca_segments_<artery>; added 2026-12-04, user).
"""


SMOOTH = (0.0, 2.0, 5.0)


ALIGN = ("uniform", "landmark")


KMAX = 5


STABLE = 0.9


PART_NAMES = ("proximal", "mid", "distal")


def landmark_tau(profiles):
    """Cohort mean of the uniform t of the two boundaries over the usable profiles."""
    t = [((pm - p[0]) / (p[-1] - p[0]), (md - p[0]) / (p[-1] - p[0])) for p, _, pm, md, *_ in profiles
         if helpers.usable(p) and p[0] < pm < md < p[-1]]
    return tuple(np.mean(t, axis=0))


def spectrum(X):
    """FVE of every component of the curves (each minus its own mean)."""
    C = X - X.mean(axis=1, keepdims=True)
    lam = np.clip(np.sort(np.linalg.eigvalsh(np.cov(C - C.mean(axis=0), rowvar=False)))[::-1], 0, None)
    return lam / lam.sum()


def stability(X, boot, seed=0):
    """Median over bootstrap samples of the largest |cos| between each of the first KMAX components and the
    components of the sample (Methods 05), and K stable."""
    V = helpers.fpca(X, KMAX)[1]
    rng = np.random.default_rng(seed)
    cos = np.empty((boot, KMAX))
    for b in range(boot):
        Vb = helpers.fpca(X[rng.integers(0, len(X), len(X))], 2 * KMAX)[1]
        cos[b] = np.abs(V @ Vb.T).max(axis=1)
    med = np.median(cos, axis=0)
    k = int(np.argmin(np.r_[med >= STABLE, False]))
    return med, k


def roughness(V):
    return float(np.mean([np.sum(np.diff(v, 2) ** 2) for v in V]))


def evaluate(profiles, boot):
    """{(unit, align, sd): measures} of every set-up for one artery."""
    tau = landmark_tau(profiles)
    setups = [("artery", a, s) for a in ALIGN for s in SMOOTH] + [(p, "ends", s) for p in range(3) for s in SMOOTH]
    out = {}
    for unit, align, sd in setups:
        X, left = helpers.curves(profiles, unit, align, sd, tau)
        if len(X) < 2 * helpers.GRID_N:
            out[(unit, align, sd)] = {"n": len(X), "left": left}
            continue
        fve = spectrum(X)
        V = helpers.fpca(X, helpers.K)[1]
        med, ks = stability(X, boot)
        out[(unit, align, sd)] = {"n": len(X), "left": left, "fve": fve[:helpers.K], "k80": int(np.argmax(np.cumsum(fve) >= 0.8)) + 1,
                                  "cos": med, "k_stable": ks, "rough": roughness(V), "V": V}
    return out, tau


def deviations(X):
    """Each curve minus its own mean, then minus the mean of these curves (the segment's mean shape)."""
    C = X - X.mean(axis=1, keepdims=True)
    return C - C.mean(axis=0)


def top(D, k):
    """(first k eigenvectors as rows, all eigenvalues) of the covariance of the rows of D (already centred)."""
    lam, V = np.linalg.eigh(D.T @ D / max(len(D) - 1, 1))
    o = np.argsort(lam)[::-1]
    V = V[:, o].T[:k]
    return V * np.where(V[:, :1] < 0, -1.0, 1.0), np.clip(lam[o], 0, None)


def pooled_stability(grids, keys, boot, seed=0):
    """Median largest |cos| of each of the first KMAX pooled components over bootstrap samples of participants
    (all segments of a sampled participant enter together; mean shapes re-estimated per sample), and K stable."""
    V = top(np.vstack([deviations(grids[s][0]) for s in keys]), KMAX)[0]
    ids = np.unique(np.concatenate([grids[s][1] for s in keys]))
    rng = np.random.default_rng(seed)
    cos = np.empty((boot, KMAX))
    for b in range(boot):
        n_of = dict(zip(*np.unique(rng.choice(ids, len(ids)), return_counts=True)))
        D = []
        for s in keys:
            X, sid = grids[s]
            rep = np.array([n_of.get(i, 0) for i in sid], dtype=int)
            if rep.sum() > 1:
                D.append(deviations(np.repeat(X, rep, axis=0)))
        Vb = top(np.vstack(D), 2 * KMAX)[0]
        cos[b] = np.abs(V @ Vb.T).max(axis=1)
    med = np.median(cos, axis=0)
    return med, int(np.argmin(np.r_[med >= STABLE, False]))


def pooling(grids, boot, k=None):
    """Pooled over all segments and per artery: components, FVE, stability; per segment: own FVE, the % of its own
    first k components' variance captured by each pooled set, and the length of each own component in their span."""
    k = k or helpers.K
    ok = [s for s in helpers.FPCA_SEGMENTS if len(grids[s][0]) >= 2 * helpers.GRID_N]
    D = {s: deviations(grids[s][0]) for s in ok}
    sets = {"all": ok, **{a: [s for s in ok if s[0] == a] for a in helpers.ARTERIES}}
    pooled = {}
    for name, keys in sets.items():
        if not keys:
            continue
        V, lam = top(np.vstack([D[s] for s in keys]), k)
        med, ks = pooled_stability(grids, keys, boot)
        pooled[name] = {"V": V, "fve": lam[:k] / lam.sum(), "cos": med, "k_stable": ks, "segments": len(keys)}
    seg = {}
    for s in helpers.FPCA_SEGMENTS:
        if s not in D:
            seg[s] = {"n": len(grids[s][0])}
            continue
        Vo, lam = top(D[s], k)
        S = D[s].T @ D[s] / (len(D[s]) - 1)
        own = lam[:k].sum()
        m = {"n": len(D[s]), "V": Vo, "fve": lam[:k] / lam.sum()}
        for name in ("all", s[0]):
            if name in pooled:
                Vp = pooled[name]["V"]
                m[f"captured {name}"] = 100 * np.trace(Vp @ S @ Vp.T) / own
                m[f"span {name}"] = np.linalg.norm(Vo @ Vp.T, axis=1)
        seg[s] = m
    return {"pooled": pooled, "segments": seg}


# ---------------------------------------------------------------- report and figure

def label_fpca_options(unit, align, sd, artery):
    name = f"whole {helpers.ARTERY_LABEL[artery]}" if unit == "artery" else f"{PART_NAMES[unit]} {helpers.ARTERY_LABEL[artery]}"
    return name, (align if unit == "artery" else "segment ends"), ("none" if sd == 0 else f"{sd:g} mm")


def report_fpca_options(results, boot):
    from helpers import count
    L = ["# FPCA options for the curvature profiles (fpca_options.py)\n",
         (f"Analysed cohort of the text; no outcome used. Grid of {helpers.GRID_N}, each curve minus its own mean. "
          f"Stability over {boot} bootstrap samples: median largest |cos| per component (K stable: components with "
          f"median >= {STABLE} before the first below). Roughness: mean sum of squared second differences of the "
          "unit-length eigenfunctions 1-3 (higher = more wiggly).\n"),
         ("How to choose: smoothing always raises the FVE (it removes variation no component can hold), so the FVE "
          "alone favours the most smoothing. Prefer the simplest set-up whose first components are stable and broad "
          "(low roughness), and smooth only as much as that needs.\n")]
    for a in helpers.ARTERIES:
        res, tau = results[a]
        L += [f"## {helpers.ARTERY_LABEL[a]}\n", f"Landmark t of the two boundaries: {tau[0]:.2f} and {tau[1]:.2f}.\n",
              "| curves | alignment | smoothing | n | left out | FVE 1, 2, 3 (%) | sum (%) | K80 | median abs(cos) 1-5 "
              "| K stable | roughness |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        for (unit, align, sd), m in res.items():
            name, al, sm = label_fpca_options(unit, align, sd, a)
            if "fve" not in m:
                L.append(f"| {name} | {al} | {sm} | {count(m['n'])} | {count(m['left'])} | too few curves | | | | | |")
                continue
            L.append(f"| {name} | {al} | {sm} | {count(m['n'])} | {count(m['left'])} | "
                     + ", ".join(f"{100 * f:.1f}" for f in m["fve"]) + f" | {100 * m['fve'].sum():.1f} | {m['k80']} | "
                     + ", ".join(f"{c:.2f}" for c in m["cos"]) + f" | {m['k_stable']} | {m['rough']:.3f} |")
        L.append("")
    return "\n".join(L)


def pooling_report(pools, boot):
    from helpers import count
    L = ["## Pooling check: one FPCA for all nine segments?\n",
         ("Deviations from each segment's mean shape (the shape a segment has by design removed). Captured: variance "
          "the pooled first 3 components hold in the segment, as a % of what its own first 3 hold. Span: length of "
          "each own component inside the span of the pooled first 3 (1 = fully described by them). Pooled stability: "
          f"{boot} bootstrap samples of participants. Segments with fewer than {2 * helpers.GRID_N} curves are not used.\n"),
         ("Reading: captured near 100% and span near 1 in every segment supports one pooled FPCA (K slopes in the "
          "curvature model); high only against the artery's own pooled FPCA supports pooling per artery (3 K slopes); "
          "low against both means the shapes are segment-specific.\n")]
    for sd, P in pools.items():
        L += [f"### Smoothing: {'none' if sd == 0 else f'{sd:g} mm'}\n",
              "| pooled over | segments | FVE 1, 2, 3 (%) | median abs(cos) 1-5 | K stable |", "|---|---|---|---|---|"]
        for name, m in P["pooled"].items():
            L.append(f"| {'all nine segments' if name == 'all' else helpers.ARTERY_LABEL[name]} | {m['segments']} | "
                     + ", ".join(f"{100 * f:.1f}" for f in m["fve"]) + " | "
                     + ", ".join(f"{c:.2f}" for c in m["cos"]) + f" | {m['k_stable']} |")
        L += ["", "| segment | curves | own FVE 1, 2, 3 (%) | captured, all (%) | span 1, 2, 3, all | "
                  "captured, artery (%) | span 1, 2, 3, artery |", "|---|---|---|---|---|---|---|"]
        for a, part in helpers.FPCA_SEGMENTS:
            m = P["segments"][(a, part)]
            name = f"{PART_NAMES[part]} {helpers.ARTERY_LABEL[a]}"
            if "V" not in m:
                L.append(f"| {name} | {count(m['n'])} | too few curves | | | | |")
                continue
            L.append(f"| {name} | {count(m['n'])} | " + ", ".join(f"{100 * f:.1f}" for f in m["fve"])
                     + f" | {m['captured all']:.0f} | " + ", ".join(f"{v:.2f}" for v in m["span all"])
                     + f" | {m[f'captured {a}']:.0f} | " + ", ".join(f"{v:.2f}" for v in m[f"span {a}"]) + " |")
        L.append("")
    return "\n".join(L)


def pooling_plot(P, folder, sd):
    """Rows = arteries, columns = components: the own components of the three segments (proximal yellow, mid pink,
    distal purple; sign turned to agree with the pooled one) over the pooled one (black) and the artery-pooled one
    (grey dashed)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    helpers.setup_mpl()
    t = np.linspace(0, 1, helpers.GRID_N)
    fig, axes = plt.subplots(len(helpers.ARTERIES), helpers.K, figsize=(6.3, 6.0), sharex=True, sharey=True)
    for r, a in enumerate(helpers.ARTERIES):
        for k in range(helpers.K):
            ax = axes[r, k]
            ax.axhline(0, color=MUTED, lw=0.5)
            ref = P["pooled"]["all"]["V"][k] if "all" in P["pooled"] else None
            for part in range(3):
                m = P["segments"][(a, part)]
                if "V" in m:
                    v = m["V"][k] * (np.sign(m["V"][k] @ ref) or 1.0 if ref is not None else 1.0)
                    ax.plot(t, v, color=helpers.darken(SERIES[part], 0.1), lw=1.0)
            if a in P["pooled"]:
                v = P["pooled"][a]["V"][k]
                ax.plot(t, v * (np.sign(v @ ref) or 1.0 if ref is not None else 1.0), color=INK2, lw=1.0,
                        ls=(0, (3, 2)))
            if ref is not None:
                ax.plot(t, ref, color=INK, lw=1.4)
            helpers.style(ax)
            if r == 0:
                ax.annotate(f"Component {k + 1}", xy=(0, 1), xycoords="axes fraction", xytext=(0, 4),
                            textcoords="offset points", ha="left", va="bottom", fontsize=9, color=INK)
            if r == len(helpers.ARTERIES) - 1:
                ax.set_xlabel("Position along the segment, $t$", fontsize=8.5, color=INK2)
        axes[r, 0].set_ylabel(helpers.ARTERY_LABEL[a], fontsize=9, color=INK2)
    h = [Line2D([], [], color=helpers.darken(SERIES[i], 0.1), lw=1.0) for i in range(3)] + \
        [Line2D([], [], color=INK, lw=1.4), Line2D([], [], color=INK2, lw=1.0, ls=(0, (3, 2)))]
    fig.legend(h, ["proximal", "mid", "distal", "pooled, all nine", "pooled, this artery"], loc="lower center",
               ncol=5, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    files = save(fig, folder, "fpca_pooling")
    plt.close(fig)
    return files


def plot_fpca_options(results, folder):
    """Per artery two figures, columns = components 1-3, the eigenfunctions with FVE and |cos|: fpca_options_<artery>
    (rows = the whole-artery set-ups) and fpca_segments_<artery> (rows = each segment's own FPCA, ends aligned, at
    every smoothing level; added 2026-12-04, user: the segment FVE were only in the md)."""
    import matplotlib.pyplot as plt
    helpers.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    files = []
    t = np.linspace(0, 1, helpers.GRID_N)
    for a in helpers.ARTERIES:
        res, tau = results[a]
        whole = [k for k in res if k[0] == "artery"]
        parts = sorted((k for k in res if k[0] != "artery"), key=lambda k: (k[0], k[2]))
        for setups, stem, xname in ((whole, "fpca_options", helpers.ARTERY_LABEL[a]), (parts, "fpca_segments", "segment")):
            fig, axes = plt.subplots(len(setups), helpers.K, figsize=(6.3, 1.05 * len(setups) + 0.5), sharex=True,
                                     sharey=True, squeeze=False)
            for r, key in enumerate(setups):
                m = res[key]
                name, al, sm = label_fpca_options(*key, a)
                row = f"{al}\nsmoothing: {sm}" if key[0] == "artery" else f"{name}\nsmoothing: {sm}"
                axes[r, 0].annotate(row, xy=(0, 0.5), xycoords="axes fraction", xytext=(-36, 0),
                                    textcoords="offset points", ha="right", va="center", fontsize=7.5, color=INK2)
                for k in range(helpers.K):
                    ax = axes[r, k]
                    ax.axhline(0, color=MUTED, lw=0.5)
                    if key[1] == "landmark":
                        for tb in tau:
                            ax.axvline(tb, color=MUTED, lw=0.5, ls=(0, (3, 2)))
                    if "V" in m:
                        ax.plot(t, m["V"][k], color=helpers.darken(SERIES[k], 0.15), lw=1.1)
                        ax.text(0.98, 0.95, f"FVE {100 * m['fve'][k]:.0f}%, $|\\cos|$ {m['cos'][k]:.2f}",
                                transform=ax.transAxes, ha="right", va="top", fontsize=6.5, color=INK2)
                    elif k == 0:
                        ax.text(0.02, 0.95, "too few curves", transform=ax.transAxes, ha="left", va="top",
                                fontsize=6.5, color=INK2)
                    helpers.style(ax)
                    if r == 0:
                        ax.annotate(f"Component {k + 1}", xy=(0, 1), xycoords="axes fraction", xytext=(0, 4),
                                    textcoords="offset points", ha="left", va="bottom", fontsize=9, color=INK)
            for ax in axes[-1]:
                ax.set_xlabel(f"Position along the {xname}, $t$", fontsize=8, color=INK2)
            fig.tight_layout(w_pad=0.6, h_pad=0.4)
            fig.subplots_adjust(left=0.22)
            files += save(fig, folder, f"{stem}_{helpers.ARTERY_LABEL[a]}")
            plt.close(fig)
    return files


# ---------------------------------------------------------------- checks

def synthetic_fpca_options(seed=0, n=300, noise=0.015):
    """Profiles whose one shared feature is a bump of random height at the mid/distal boundary, which sits at a
    different fraction of the artery in each participant, plus point noise; 0.5 mm steps."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        end = rng.uniform(80, 140)
        pos = np.arange(5.0, end - 5.0, 0.5)
        pm, md = end * rng.uniform(0.2, 0.35), end * rng.uniform(0.5, 0.75)
        kappa = 0.06 + rng.normal(0, 0.04) * np.exp(-0.5 * ((pos - md) / 6.0) ** 2) + rng.normal(0, noise, len(pos))
        out.append((pos, kappa, pm, md))
    return out


def check_fpca_options():
    import tempfile
    pos = np.arange(0, 50, 0.5)
    assert np.allclose(helpers.smooth(pos, np.full(len(pos), 0.07), 2.0), 0.07), "a constant stays"
    noisy = 0.06 + np.random.default_rng(1).normal(0, 0.02, len(pos))
    assert helpers.smooth(pos, noisy, 2.0).std() < noisy.std() / 2, "noise reduced"
    assert np.array_equal(helpers.smooth(pos, noisy, 0.0), noisy), "SD 0: unchanged"
    g = helpers.to_grid(pos, np.radians(pos), (0, 20, 30, 49.5), (0, 0.5, 0.75, 1))
    tt = np.linspace(0, 1, helpers.GRID_N)
    assert np.allclose(g, np.interp(tt, (0, 0.5, 0.75, 1), (0, 20, 30, 49.5))), "piecewise-linear landmark map"

    P = synthetic_fpca_options()
    tau = landmark_tau(P)
    Xu, _ = helpers.curves(P, "artery", "uniform", 0.0)
    Xl, _ = helpers.curves(P, "artery", "landmark", 0.0, tau)
    Xs, _ = helpers.curves(P, "artery", "landmark", 2.0, tau)
    fu, fl, fs = spectrum(Xu)[0], spectrum(Xl)[0], spectrum(Xs)[0]
    assert fl > fu + 0.05, (fu, fl)  # the bump is tied to the boundary: alignment gathers it into one component
    assert fs > fl, (fl, fs)  # smoothing removes point noise
    Xm, left = helpers.curves(P, 1, "ends", 0.0)
    assert len(Xm) + left == len(P) and Xm.shape[1] == helpers.GRID_N
    med, ks = stability(Xs, 40)
    assert med[0] > STABLE and ks >= 1, med
    flat = np.tile(np.linspace(0, 1, helpers.GRID_N), (2, 1))
    assert roughness(flat) < 1e-12 and roughness(np.sin(20 * flat)) > roughness(np.sin(2 * flat))

    rng = np.random.default_rng(7)  # same deviation modes in every segment, different mean shapes; then one odd artery
    tt = np.linspace(0, 1, helpers.GRID_N)
    f1, f2 = np.sin(np.pi * tt) - np.sin(np.pi * tt).mean(), tt - 0.5
    f2 = f2 - (f2 @ f1) / (f1 @ f1) * f1
    odd = np.cos(4 * np.pi * tt) - np.cos(4 * np.pi * tt).mean()
    f1, f2, odd = (v / np.linalg.norm(v) for v in (f1, f2, odd))  # unit shapes: the amplitudes set the variances
    grids = {}
    for i, (a, part) in enumerate(helpers.FPCA_SEGMENTS):
        n = 300
        shape = np.cos((i + 1) * tt)  # mean shape by design, different per segment
        mode, amp = (odd, 0.6) if a == "RCA" else (f1, 1.0)  # the odd RCA mode too weak to enter the pooled top 2
        X = shape + rng.normal(0, amp, (n, 1)) * mode + rng.normal(0, 0.5, (n, 1)) * f2 + rng.normal(0, 0.05, (n, helpers.GRID_N))
        grids[(a, part)] = (X, np.array([f"p{j}" for j in range(n)], dtype=object))
    pr = pooling(grids, 10, k=2)
    lad, rca = pr["segments"][("LAD", 0)], pr["segments"][("RCA", 0)]
    assert lad["captured LAD"] > 98 and rca["captured RCA"] > 98, (lad["captured LAD"], rca["captured RCA"])
    assert rca["captured all"] < lad["captured all"], "the odd artery is described worse by the pooled FPCA"
    assert all(abs(np.linalg.norm(v) - 1) < 1e-9 for v in pr["pooled"]["all"]["V"]), "unit eigenvectors"
    assert pr["pooled"]["LAD"]["cos"][0] > STABLE
    same = {s: (grids[s][0][:, :], grids[s][1]) for s in helpers.FPCA_SEGMENTS if s[0] != "RCA"}
    D = deviations(same[("LAD", 1)][0])
    assert np.allclose(D.mean(axis=0), 0) and np.allclose(D.mean(axis=1), 0), "mean shape and own level removed"

    results = {a: evaluate(synthetic_fpca_options(seed=i), 20) for i, a in enumerate(helpers.ARTERIES)}
    P = {a: synthetic_fpca_options(seed=i, n=150) for i, a in enumerate(helpers.ARTERIES)}
    pools = {sd: pooling(helpers.seg_grids(P, sd), 5) for sd in (0.0, 2.0)}
    ptext = pooling_report(pools, 5)
    assert "| pooled over |" in ptext and "| proximal LAD |" in ptext, ptext[:400]
    text = report_fpca_options(results, 20)
    for sec in ("## LAD", "## LCx", "## RCA", "| whole LAD | landmark | 2 mm |", "| mid RCA | segment ends | none |"):
        assert sec in text, sec
    with tempfile.TemporaryDirectory() as tmp:
        files = plot_fpca_options(results, tmp) + pooling_plot(pools[2.0], tmp, 2.0)
        assert len(files) == 14 and all(f.stat().st_size > 0 for f in files)
    print(f"fpca_options: all checks passed (synthetic FVE 1: uniform {fu:.2f}, landmark {fl:.2f}, "
          f"landmark + 2 mm {fs:.2f})")


# ---------------------------------------------------------------- main

def main_fpca_options():
    ap = argparse.ArgumentParser(description=DOC_FPCA_OPTIONS, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--boot", type=int, default=200, help="bootstrap samples for the stability (Methods 05: 200)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "fpca_options.md"))
    ap.add_argument("--rows", default=None, help="folder for the raw profiles and the figures")
    ap.add_argument("--ct-rows", default=None, help="folder of the saved cohort_tables feature rows")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants (1: no pool)")
    ap.add_argument("--from-rows", action="store_true", help="reuse the raw profiles of an earlier run")
    ap.add_argument("--pool-smooth", type=float, default=0.0, choices=SMOOTH, help="smoothing of the pooling figure")
    args = ap.parse_args()
    if args.check:
        check_fpca_options()
        return
    from helpers import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "fpca_options")
    if args.from_rows:
        prof = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
        meta = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    else:
        R = analysed(Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables"))
        prof, meta = helpers.collect(sorted(R.index, key=int)[:args.limit], args.workers)
        rows.mkdir(parents=True, exist_ok=True)
        prof.to_csv(rows / "profiles.csv", index=False)
        meta.to_csv(rows / "boundaries.csv", index=False)
    P = helpers.by_artery(prof, meta)
    results = {a: evaluate(P[a], args.boot) for a in helpers.ARTERIES}
    pools = {sd: pooling(helpers.seg_grids(P, sd), args.boot) for sd in SMOOTH}
    text = report_fpca_options(results, args.boot) + "\n" + pooling_report(pools, args.boot)
    Path(args.out).write_text(text, encoding="utf-8")
    files = plot_fpca_options(results, rows) + pooling_plot(pools[args.pool_smooth], rows, args.pool_smooth)
    print(text)
    print(f"written to {args.out}; raw profiles and figures in {rows} ({', '.join(f.name for f in files)})")


# ====================================================================================================
# extremes: was CGPS_data/thesis_final/profile_extremes_3d.py
# ====================================================================================================

DOC_EXTREMES = """3D views of two participants at opposite ends of one FPCA component of one segment's curvature profile, with
their profiles (server only: the figure shows single participants).

    python CGPS_data/thesis_final/s05_curvature_profile.py extremes [--rows DIR] [--artery LAD] [--segment all]
                                                         [--component 1] [--smooth 0] [--pick sd|extreme] [--sd 2]
    python CGPS_data/thesis_final/s05_curvature_profile.py extremes --check   # a made-up artery, needs no data

Written 2026-12-04 (user: "a very well 3d figure of the artery with the most of component 1 in the proximal lad and one
with the opposite"; then "do it also for the mid and distal": --segment all, the default, runs one FPCA and one
figure per segment; then "there should be the component underneath in each, so make 3 plots": under each view its
own panel with that participant's curve, and --component all, the default, one figure per component 1-3). No outcome
is read.

Curves: the raw profiles that s05_curvature_profile.py (fpca_options) saved (--rows, profiles.csv and boundaries.csv), cut to the segment and
put on the grid exactly as helpers.curves does for a segment (ends aligned, the --smooth Gaussian SD in mm, each
curve minus its own mean, segments under 10 mm or five points left out); FPCA by helpers.fpca (sign:
positive at t = 0; scores per SD).

Participants: --pick sd (default) takes the participant whose score is closest to +--sd and the one closest to -SD;
--pick extreme the highest and the lowest score. The default avoids the extremes, which are the curves most likely
to hold a tracing error, so the two views show the component rather than an outlier. The ids and scores are printed
to the terminal only; the figure and file names hold no id.

Each view (2026-12-04, user: "do they render like the figure made from image cas in figure 1.1"): the renderer and
the view of Figure 1.1 (intro_question_figures.render and TREE, 40 degrees left anterior oblique, head up, the whole
tree drawn, the centerline over its own lumen; --frame segment (default; 2026-12-04, user: "zoom in on the segment
I am doing fpca on") fills the view with that segment, --frame artery with the artery, --frame tree shows the whole
tree as Figure 1.1), so the views match the Introduction and face the same way
in both participants. --renderer pyvista renders with PyVista off screen instead (camera along the artery's smallest
principal axis); untested, as off-screen OpenGL hangs on the Mac where --check runs. In both: the CoronaryExplorer lumen surface (helpers.tracer_lumen), each vertex
coloured by the nearest centerline point: the chosen artery's proximal, mid and distal segments in the thesis colours
(yellow, pink, purple; helpers.split boundaries, as the cohort), every other branch light grey. --colour curvature
colours the chosen segment by its curvature profile instead (a light-to-dark map of the segment's colour, shared by
both views) and the rest of the artery grey. The camera looks along the smallest principal axis of the artery's
centerline, so the artery lies in the image plane, with its ostium at the top.

Figure profile_extremes_<artery>_<segment>_pc<k> (.pdf, .png) in --rows/profile_extremes, nine by default (three
segments x three components): the two views side by side and, under each, that participant's curve of the segment on
the grid (degrees/mm against t, minus its own mean), the cohort mean, the component's shape as the two modes
mean +- 2 sqrt(lambda_k) phi_k (dotted +, dashed -), and the part of the curve the component accounts for, mean +
xi_k phi_k (2026-12-04, user: "add the shape it represents ... I want to include what it came from"). Each panel also
gives the participant's average curvature, the mean of the 50 grid values that was taken out before the FPCA, with
the cohort mean of these averages (2026-12-04, user: "add their average curvature to the plot"), and its score with
the share of its shape that is the component, xi_k^2 / ||x - mu||^2 of the curve minus its own mean (as
s05_curvature_profile.shares; 2026-12-04, user: "how much of that shape the artery contains"). Single participants: check with the data rules before copying it off the server.

--groups obstructive|any (2026-12-05, user: "overstatement promotes understanding: take one in the high group from the
low from the sick"): an exaggerated illustration of the shape-score result of s07_secondary_plaque.py (baseline) (part 3).
The profiles, groups and FPCA are those of that script: its saved rows (--rows, default
<OUT_DIR>/baseline_plaque_geometry), the participants of the segment's comparison (plaque-free against plaque in the
segment, obstructive or any grade, helpers.groups and group_of), and one FPCA over both groups. The
group with plaque leans to one side of the component (the sign of its mean score minus the plaque-free mean); the
figure shows the participant with plaque whose score is closest to that side's --sd, and the plaque-free participant
closest to the opposite side. It shows the direction of the difference at its most visible, not a typical pair: the
two groups overlap, and the mean shift is printed to the terminal. Files profile_groups_<artery>_<segment>_pc<k>
(_any for any plaque). With --groups only component 1 is drawn, for every segment of every artery whose shape-score
test (helpers.score_test, first component, q = 1, same participants) has p below --alpha (0.05);
the p of every segment is printed (2026-12-05, user: "it should just be the first component ... in all segments where
the significance level is below 0.05"). --artery and --segment then only narrow the search.

--groups ... --quantiles --artery A --segment S [--portion a b] (2026-12-05, user: "find the shape of the first component
only on the first half of the distal rca and give me 3 of the obstructive that are in the top quarter, middle and
bottom ... and do the same for healthy, also have the score below as usual"): one FPCA (component 1) of the segment's
curves cut to the fraction a..b of its arc length (--portion 0 0.5: the first half), over the participants of the
segment's comparison (as --groups). In each group the participants whose scores are closest to the group's 87.5th,
50th and 12.5th percentiles (the middle of the top quarter, the median, the middle of the bottom quarter). Figure
profile_quantiles_<artery>_<segment>_<a>-<b>_pc1[_any]: six views, a column of three on top of each other per group
(plaque left, plaque-free right), and under each column that group's curve plot, with that group's three curves (minus their own means) in light,
middle and dark shades of the segment colour, matching the view titles, over the cohort mean and mean +- 2 sqrt(lambda)
phi (2026-12-05, user: "6 arteries and 2 plots"); the first-score test p of the cut curves (score_test, q = 1) and
the group mean scores in the title. The views show the whole segment in its colour; the curve is the cut part only.
Examples (after s07_secondary_plaque.py (baseline) has saved its rows):
    the first half of the dRCA:  --groups obstructive --quantiles --artery RCA --segment distal --portion 0 0.5
    the first third of the mLAD: --groups obstructive --quantiles --artery LAD --segment mid --portion 0 0.3333
(--groups any for any plaque; the interval scan's fraction column gives --portion).
"""


PARTS_EXTREMES = {"proximal": 0, "mid": 1, "distal": 2}


OTHER = helpers.tint(MUTED, 0.55)


WINDOW = (1400, 1400)


MARGIN = 8.0


def choose(z, pick="sd", sd=2.0):
    """Row indices (high, low) of the score vector z."""
    if pick == "extreme":
        return int(np.argmax(z)), int(np.argmin(z))
    return int(np.argmin(np.abs(z - sd))), int(np.argmin(np.abs(z + sd)))


def choose_groups(z, y, sd=2.0):
    """Row indices (high, low) for --groups: the participant with plaque (y = 1) closest to the side its group leans
    to (+-sd), the plaque-free one (y = 0) closest to the other side; and whether the plaque group leans low."""
    z, y = np.asarray(z, float), np.asarray(y, float)
    low = z[y == 1].mean() < z[y == 0].mean()
    sick, healthy = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    s = sick[np.argmin(np.abs(z[sick] - (-sd if low else sd)))]
    h = healthy[np.argmin(np.abs(z[healthy] - (sd if low else -sd)))]
    return (h, s, True) if low else (s, h, False)


QUANTS = (0.875, 0.5, 0.125)


QUANT_NAMES = ("top quarter", "median", "bottom quarter")


def choose_quantiles(z, qs=QUANTS):
    """Row indices of the scores closest to the quantiles qs of z, all different."""
    z = np.asarray(z, float)
    out = []
    for q in qs:
        order = np.argsort(np.abs(z - np.quantile(z, q)))
        out.append(int(next(i for i in order if i not in out)))
    return out


# ---------------------------------------------------------------- geometry and colours

def segment_of(s, pm, md):
    """0, 1, 2 (proximal, mid, distal) for each arc length s of the artery."""
    return np.digitize(s, (pm, md))


def vertex_colours(verts, Y, s, pm, md, others, part=None, kappa=None, cmap=None, norm=None):
    """RGB per lumen vertex from its nearest centerline point: the artery's segment colour, or (part, kappa given) the
    curvature colour inside that segment and grey elsewhere on the artery; OTHER for the nearest point of any other
    branch."""
    from scipy.spatial import cKDTree

    d_art, j = cKDTree(Y).query(verts)
    d_oth = cKDTree(others).query(verts)[0] if len(others) else np.full(len(verts), np.inf)
    seg = segment_of(s[j], pm, md)
    rgb = np.tile(OTHER, (len(verts), 1))
    on = d_art <= d_oth + 1e-6
    if kappa is None:
        for p in range(3):
            rgb[on & (seg == p)] = helpers.darken(SERIES[p], 0.05)
    else:
        k = np.interp(s[j], *kappa)
        inside = on & (seg == part)
        rgb[on & ~inside] = helpers.tint(MUTED, 0.3)
        rgb[inside] = np.asarray(cmap(norm(k[inside])))[:, :3]
    return rgb


def camera(Y):
    """(position, focal point, view up) looking along the smallest principal axis of Y, ostium at the top."""
    c = Y.mean(axis=0)
    _, _, W = np.linalg.svd(Y - c, full_matrices=False)
    normal = W[2]
    up = Y[0] - Y[-1]
    up = up - (up @ normal) * normal
    up /= np.linalg.norm(up) or 1.0
    size = np.ptp(Y, axis=0).max()
    return tuple(c + normal * 4.0 * size), tuple(c), tuple(up)


def render(geo, out, part=None, kappa=None, cmap=None, norm=None):
    """One off-screen view of a participant's lumen, coloured as vertex_colours, saved as PNG with a white
    background."""
    import pyvista as pv

    pv.OFF_SCREEN = True
    faces = np.hstack([np.full((len(geo["tris"]), 1), 3), geo["tris"]]).ravel()
    mesh = pv.PolyData(np.asarray(geo["verts"], float), faces).compute_normals(auto_orient_normals=True)
    mesh["rgb"] = vertex_colours(mesh.points, geo["Y"], geo["s"], geo["pm"], geo["md"], geo["others"], part, kappa,
                                 cmap, norm)
    pl = pv.Plotter(off_screen=True, window_size=WINDOW, lighting="three lights")
    pl.set_background("white")
    pl.add_mesh(mesh, scalars="rgb", rgb=True, smooth_shading=True, specular=0.25, specular_power=20,
                ambient=0.15, diffuse=0.8)
    pl.camera_position = camera(geo["Y"])
    pl.camera.parallel_projection = True
    pl.reset_camera(bounds=pv.PolyData(geo["Y"]).bounds)
    pl.camera.zoom(1.05)
    pl.enable_anti_aliasing("ssaa")
    pl.screenshot(str(out))
    pl.close()
    return out


INTRO = Path(__file__).resolve().parents[2] / "Thesis_coronary" / "content" / "introduction" / "figures"


def scan_like(geo):
    """The geometry in the form intro_question_figures.render draws (its Scan): tree, V, F, outward face normals
    (pointing away from the nearest centerline point, whatever the mesh's own orientation) and face centroids."""
    from types import SimpleNamespace
    from scipy.spatial import cKDTree

    V, F = np.asarray(geo["verts"], float), np.asarray(geo["tris"], int)
    T = V[F]
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
    c = T.mean(axis=1)
    cl = np.concatenate([P for P, _ in geo["tree"]])
    out = np.einsum("ij,ij->i", c - cl[cKDTree(cl).query(c)[1]], n)
    return SimpleNamespace(tree=geo["tree"], V=V, F=F, normal=n * np.where(out < 0, -1.0, 1.0)[:, None], centroid=c)


def render_mpl(geo, out, part=None, kappa=None, cmap=None, norm=None, frame="segment", zoom=0):
    """The view of Figure 1.1 (fig:intro-design): the renderer of intro_question_figures (faces towards the viewer,
    key light from the upper left with a specular highlight, painted back to front, the centerline over its own
    lumen) and its view TREE, 40 degrees left anterior oblique with the head up. frame 'segment': segment zoom
    (0, 1, 2) of the chosen artery plus MARGIN mm fills the view, the rest of the tree around it as context;
    'artery': the whole chosen artery; 'tree': the whole tree."""
    import matplotlib.pyplot as plt

    sys.path.insert(0, str(INTRO))
    import intro_question_figures as iq

    sc = scan_like(geo)
    vcol = vertex_colours(sc.V, geo["Y"], geo["s"], geo["pm"], geo["md"], geo["others"], part, kappa, cmap, norm)
    B = iq.basis(*iq.TREE)
    fig = plt.figure(figsize=(WINDOW[0] / 200, WINDOW[1] / 200), dpi=200)
    ax = fig.add_axes((0, 0, 1, 1))
    iq.render(ax, sc, vcol, B, lw=0.4)
    target = {"tree": sc.V, "artery": geo["Y"],
              "segment": geo["Y"][segment_of(geo["s"], geo["pm"], geo["md"]) == zoom]}[frame]
    xy, _ = iq.project(B, target)
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    half, mid = 0.5 * (hi - lo).max() + (0.0 if frame == "tree" else MARGIN), (lo + hi) / 2
    ax.set_xlim(mid[0] - half, mid[0] + half)
    ax.set_ylim(mid[1] - half, mid[1] + half)
    ax.set_aspect("equal")
    ax.set_axis_off()
    fig.savefig(out, facecolor="white")
    plt.close(fig)
    return out


def geometry(pid, artery):
    """Lumen surface, the artery's centerline with arc length and boundaries, and the other branches' points."""
    from helpers import surface
    from helpers import graph, split

    tree = helpers.tracer_tree(pid)
    pm, md, _, _, Y, s = split(*graph(tree), roots=helpers.tracer_ostia(pid))[artery]
    verts, tris = surface(helpers.tracer_lumen(pid))
    Yr = np.round(Y, 2)
    others = np.concatenate([P for P, _ in tree])
    others = others[~(np.round(others, 2)[:, None, :] == Yr[None, :, :]).all(axis=2).any(axis=1)]
    return {"verts": verts, "tris": tris, "Y": np.asarray(Y, float), "s": np.asarray(s, float), "pm": pm, "md": md,
            "others": others, "tree": tree}


# ---------------------------------------------------------------- figure

def figure(views, curves, zs, fit, comp, labels, part, artery_label, folder, stem, cbar=None, avg=np.nan):
    """views: two PNG paths; curves: two grid curves (own mean included); zs: their scores (per SD) on the component;
    fit: (mu, V, lam) of the FPCA; avg: the cohort mean of the curves' own means."""
    import matplotlib.pyplot as plt
    from matplotlib.image import imread

    helpers.setup_mpl()
    mu, V, lam = fit
    t = np.linspace(0, 1, helpers.GRID_N)
    seg = SERIES[part]
    fig = plt.figure(figsize=(6.3, 6.0))
    gs = fig.add_gridspec(2, 2, height_ratios=(3.2, 1.6), hspace=0.3, wspace=0.08, bottom=0.17)
    for c, (png, lab) in enumerate(zip(views, labels)):
        ax = fig.add_subplot(gs[0, c])
        img = imread(png)
        rows, cols = np.where((img[..., :3] < 0.995).any(axis=2))
        if len(rows):
            pad = 20
            img = img[max(rows.min() - pad, 0):rows.max() + pad, max(cols.min() - pad, 0):cols.max() + pad]
        ax.imshow(img)
        ax.set_axis_off()
        ax.set_title(lab, fontsize=9, color=INK)
    step = np.sqrt(lam[comp]) * V[comp]  # one SD of the component, in degrees/mm
    k = comp + 1
    axes = [fig.add_subplot(gs[1, 0])]
    axes.append(fig.add_subplot(gs[1, 1], sharey=axes[0]))
    for c, (ax, x, z) in enumerate(zip(axes, curves, zs)):
        ax.plot(t, mu + 2 * step, color=INK2, lw=0.8, ls=(0, (1, 1.5)), label=rf"mean $+ 2\sqrt{{\lambda_{k}}}\,\phi_{k}$")
        ax.plot(t, mu - 2 * step, color=INK2, lw=0.8, ls=(0, (4, 2)), label=rf"mean $- 2\sqrt{{\lambda_{k}}}\,\phi_{k}$")
        ax.plot(t, mu, color=INK2, lw=0.9, label="cohort mean")
        ax.plot(t, mu + z * step, color=helpers.darken(seg, 0.45), lw=1.0, ls=(0, (5, 1.5)),
                label=rf"mean $+$ its component {k}")
        ax.plot(t, x - x.mean(), color=helpers.darken(seg, 0.15), lw=1.4, label="this participant")
        d = x - x.mean() - mu
        share = 100 * (d @ V[comp]) ** 2 / max(d @ d, 1e-300)
        ax.set_title(f"score ${z:+.1f}$ SD, {share:.0f}% of its shape\n"
                     f"average curvature {x.mean():.1f} degrees/mm (cohort {avg:.1f})", fontsize=7, color=INK2,
                     loc="left")
        helpers.style(ax)
        ax.set_xlabel(f"Position along the {PART_LABEL[part]} {artery_label}, $t$", fontsize=8, color=INK2)
        if c == 0:
            ax.set_ylabel("Curvature minus own mean\n(degrees/mm)", fontsize=8, color=INK2)
        else:
            ax.tick_params(labelleft=False)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, fontsize=6.5, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 0.0))
    if cbar is not None:
        cmap, norm = cbar
        cax = fig.add_axes((0.495, 0.56, 0.012, 0.22))
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="vertical")
        cb.set_label("Curvature\n(degrees/mm)", fontsize=7, color=INK2)
        cb.ax.tick_params(labelsize=6.5, colors=INK2, width=0.5)
        cb.outline.set_linewidth(0.4)
    files = save(fig, folder, stem)
    plt.close(fig)
    return files


PART_LABEL = {v: k for k, v in PARTS_EXTREMES.items()}


def quantile_colours(part):
    """Three shades of the segment's colour, light to dark: top quarter, median, bottom quarter."""
    return [helpers.tint(SERIES[part], 0.35), SERIES[part], helpers.darken(SERIES[part], 0.5)]


def curves_panel(ax, xs, zs, mu, step, cols):
    """Three participants' curves (each minus its own mean) over the cohort mean and mean +- 2 sqrt(lambda) phi."""
    t = np.linspace(0, 1, len(mu))
    ax.plot(t, mu + 2 * step, color=INK2, lw=0.8, ls=(0, (1, 1.5)), label=r"mean $+ 2\sqrt{\lambda_1}\,\phi_1$")
    ax.plot(t, mu - 2 * step, color=INK2, lw=0.8, ls=(0, (4, 2)), label=r"mean $- 2\sqrt{\lambda_1}\,\phi_1$")
    ax.plot(t, mu, color=INK2, lw=0.9, label="cohort mean")
    for x, z, c, q in zip(xs, zs, cols, QUANT_NAMES):
        ax.plot(t, x - x.mean(), color=c, lw=1.5, label=q)  # the score is in the view's title
    helpers.style(ax)
    ax.tick_params(labelsize=6.5)


def figure_quantiles(views, curves, zs, fit, groups_lab, part, artery_label, portion, head, folder, stem):
    """Six views (a row of three per group, the plaque group first) and two curve plots, one per group, each with the
    group's three curves in the shades of its views' titles (user, 2026-12-05: "6 arteries and 2 plots")."""
    import matplotlib.pyplot as plt
    import textwrap
    from matplotlib.image import imread

    helpers.setup_mpl()
    mu, V, lam = fit
    step = np.sqrt(lam[0]) * V[0]
    cols = quantile_colours(part)
    fig = plt.figure(figsize=(7.2, 11.0))
    gs = fig.add_gridspec(4, 2, height_ratios=(2.0, 2.0, 2.0, 1.9), hspace=0.32, wspace=0.18, bottom=0.08, top=0.93)
    for g in range(2):  # one column per group, its three views on top of each other
        for c in range(3):
            i = 3 * g + c
            ax = fig.add_subplot(gs[c, g])
            img = imread(views[i])
            rows, cs = np.where((img[..., :3] < 0.995).any(axis=2))
            if len(rows):
                img = img[max(rows.min() - 20, 0):rows.max() + 20, max(cs.min() - 20, 0):cs.max() + 20]
            ax.imshow(img)
            ax.set_axis_off()
            ax.set_title((f"{groups_lab[g]}\n" if c == 0 else "\n") + f"{QUANT_NAMES[c]}, score ${zs[i]:+.1f}$ SD",
                         fontsize=7.5, color=helpers.darken(cols[c], 0.2), loc="left")
    first = None
    for g in range(2):  # the two curve plots side by side, each under its group's column
        ax = fig.add_subplot(gs[3, g], sharey=first)
        first = first or ax
        curves_panel(ax, curves[3 * g:3 * g + 3], zs[3 * g:3 * g + 3], mu, step, cols)
        ax.set_xlabel(f"$t$ along the {portion} of the {PART_LABEL[part]} {artery_label}", fontsize=7, color=INK2)
        if g == 0:
            ax.set_ylabel("Curvature minus\nown mean (degrees/mm)", fontsize=7, color=INK2)
        else:
            ax.tick_params(labelleft=False)
        ax.set_title(groups_lab[g], fontsize=8, color=INK, loc="left")
    h, lab = ax.get_legend_handles_labels()
    fig.legend(h, lab[:3] + list(QUANT_NAMES), fontsize=6.5, frameon=False, ncol=3, loc="lower center",
               bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("\n".join(textwrap.wrap(head, 120)), fontsize=8, color=INK2, x=0.02, ha="left")
    files = save(fig, folder, stem)
    plt.close(fig)
    return files


def run_quantiles(P, geo_of, args, folder, group_of, D):
    """--quantiles: component 1 of the segment's curves cut to --portion; three participants per group at the
    quantiles QUANTS of their group's scores."""

    part = PARTS_EXTREMES[args.segment]
    name = helpers.NAMES[args.artery][part]
    a, b = args.portion
    ids, X = helpers.segment_grids(P, part, args.smooth, (a, b))
    y = np.array([group_of(pid, name) for pid in ids], float)
    keep = ~np.isnan(y)
    ids, X, y = [i for i, k in zip(ids, keep) if k], X[keep], y[keep]
    mu, V, lam, fve, Z = helpers.fpca(X, 1)
    z = Z[:, 0]
    p = helpers.score_test(X, y, D.loc[ids], k=1)["p"]
    picks = []
    for gv in (1, 0):
        rows = np.flatnonzero(y == gv)
        picks += [rows[i] for i in choose_quantiles(z[rows])]
    seg_lab = helpers.SEG_SHORT[name]
    portion = "first half" if (a, b) == (0.0, 0.5) else f"part {a:g}-{b:g}"
    groups_lab = (f"{args.word[0].upper() + args.word[1:]} in the {seg_lab}", "Plaque-free")
    head = (f"Component 1 of the {portion} of the {seg_lab} (FVE {100 * fve[0]:.0f}%). Mean score: plaque-free "
            f"{z[y == 0].mean():+.2f}, {args.word} {z[y == 1].mean():+.2f} SD (n {int((y == 0).sum())} / "
            f"{int((y == 1).sum())}); first-score test p = {p:.3g}.")
    print(head)
    for r, q in zip(picks, QUANT_NAMES * 2):
        print(f"{'plaque' if y[r] else 'plaque-free'} {q}: id {ids[r]}, score {z[r]:+.2f} SD")
    folder.mkdir(parents=True, exist_ok=True)
    stem = (f"profile_quantiles_{helpers.ARTERY_LABEL[args.artery]}_{args.segment}_{a:g}-{b:g}_pc1"
            + ("_any" if args.word == "plaque" else ""))
    draw = render if getattr(args, "renderer", "matplotlib") == "pyvista" else render_mpl
    extra = {} if draw is render else {"frame": getattr(args, "frame", "segment"), "zoom": part}
    views = [draw(geo_of(ids[r]), folder / f"{stem}_{i}.png", **extra) for i, r in enumerate(picks)]
    return figure_quantiles(views, [X[r] for r in picks], [z[r] for r in picks], (mu, V, lam), groups_lab, part,
                            helpers.ARTERY_LABEL[args.artery], portion, head, folder, stem)


def curvature_map(part):
    """Light-to-dark map of the segment's colour (curvature views)."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("seg", [helpers.tint(SERIES[part], 0.85), SERIES[part],
                                                     helpers.darken(SERIES[part], 0.6)])


def run(P, geo_of, args, folder):
    """P: [(pos, kappa, pm, md, id), ...] of the artery; geo_of(pid) -> geometry dict."""
    from matplotlib.colors import Normalize

    part, comp = PARTS_EXTREMES[args.segment], int(args.component) - 1
    ids, X = helpers.segment_grids(P, part, args.smooth)
    groups = getattr(args, "group_of", None)
    if groups is not None:  # --groups: only the participants of the segment's comparison
        y = np.array([groups(pid, helpers.NAMES[args.artery][part]) for pid in ids], float)
        keep = ~np.isnan(y)
        ids, X, y = [i for i, k in zip(ids, keep) if k], X[keep], y[keep]
    mu, V, lam, fve, Z = helpers.fpca(X, max(helpers.K, comp + 1))
    if groups is None:
        hi, lo = choose(Z[:, comp], args.pick, args.sd)
        picks = [(ids[hi], Z[hi, comp]), (ids[lo], Z[lo, comp])]
        labels = [f"Component {comp + 1} score ${z:+.1f}$ SD" for _, z in picks]
    else:
        hi, lo, sick_low = choose_groups(Z[:, comp], y, args.sd)
        picks = [(ids[hi], Z[hi, comp]), (ids[lo], Z[lo, comp])]
        names = ("plaque-free", f"{args.word} in the {helpers.SEG_SHORT[helpers.NAMES[args.artery][part]]}")
        names = (names[0], names[1]) if sick_low else (names[1], names[0])
        labels = [f"{nm[0].upper() + nm[1:]}, score ${z:+.1f}$ SD" for nm, (_, z) in zip(names, picks)]
        print(f"group mean scores: plaque-free {Z[y == 0, comp].mean():+.2f}, {args.word} {Z[y == 1, comp].mean():+.2f} "
              f"(n {int((y == 0).sum())} / {int((y == 1).sum())})")
    for name, (pid, z) in zip(("high", "low"), picks):
        print(f"{name}: id {pid}, component {comp + 1} score {z:+.2f} SD")
    geos = [geo_of(pid) for pid, _ in picks]
    kappas, cbar = [None, None], None
    if args.colour == "curvature":
        prof = {p[4]: p for p in P}
        for i, (pid, _) in enumerate(picks):
            pos, kappa = prof[pid][0], helpers.smooth(prof[pid][0], prof[pid][1], args.smooth)
            kappas[i] = (pos, np.degrees(kappa))
        inside = np.concatenate([k for g, (pos, k) in zip(geos, kappas)
                                 for k in [k[segment_of(pos, g["pm"], g["md"]) == part]]])
        cbar = (curvature_map(part), Normalize(*np.percentile(inside, (2, 98))))
    folder.mkdir(parents=True, exist_ok=True)
    stem = f"profile_extremes_{helpers.ARTERY_LABEL[args.artery]}_{args.segment}_pc{comp + 1}"
    if groups is not None:
        stem = f"profile_groups_{helpers.ARTERY_LABEL[args.artery]}_{args.segment}_pc{comp + 1}" + \
            ("_any" if args.word == "plaque" else "")
    draw = render if getattr(args, "renderer", "matplotlib") == "pyvista" else render_mpl
    extra = {} if draw is render else {"frame": getattr(args, "frame", "segment"), "zoom": part}
    views = [draw(g, folder / f"{stem}_{n}.png", part if cbar else None, k, *(cbar or (None, None)), **extra)
             for g, k, n in zip(geos, kappas, ("high", "low"))]
    curves = [X[hi], X[lo]]
    return figure(views, curves, [Z[hi, comp], Z[lo, comp]], (mu, V, lam), comp, labels, part, helpers.ARTERY_LABEL[args.artery], folder, stem, cbar,
                  float(X.mean()))


# ---------------------------------------------------------------- check

def made_up(seed, bend):
    """A made-up LAD (0.5 mm steps) with a bend of the given sharpness near its start, its lumen tube, two side
    branches, and its profile row."""
    import pyvista as pv
    from helpers import curvature_profile

    rng = np.random.default_rng(seed)
    s = np.arange(0, 120, 0.5)
    turn = np.radians(70) / (1 + np.exp(-(s - 12) / bend)) + 0.004 * s + 0.002 * rng.normal(size=len(s)).cumsum()
    Y = np.c_[np.cumsum(np.cos(turn)) * 0.5, np.cumsum(np.sin(turn)) * 0.5, 0.08 * s]
    line = pv.Spline(Y, len(Y))
    line["r"] = np.linspace(1.8, 0.8, line.n_points)
    parts = [line.tube(scalars="r", absolute=True, n_sides=40)]
    branches = []
    for at, ang in ((30, 0.9), (60, -1.0)):
        i = int(at / 0.5)
        d = np.r_[np.cos(turn[i] + ang), np.sin(turn[i] + ang), 0.1]
        B = Y[i] + np.outer(np.arange(0, 25, 0.5), d)
        branches.append(B)
        parts.append(pv.Spline(B, len(B)).tube(radius=0.7, n_sides=24))
    mesh = parts[0].merge(parts[1:]).triangulate()
    faces = mesh.faces.reshape(-1, 4)[:, 1:]
    pm, md = 35.0, 75.0
    pos, kappa = curvature_profile(Y, s=s)
    geo = {"verts": mesh.points, "tris": faces, "Y": Y, "s": s, "pm": pm, "md": md, "others": np.concatenate(branches),
           "tree": [(Y, ["lad"] * len(Y))] + [(B, ["d1"] * len(B)) for B in branches]}
    return geo, (pos, kappa, pm, md, str(seed))


def check_extremes(renderer="matplotlib"):
    import tempfile
    assert choose(np.array([0.1, 2.1, -1.9, 3.5, -4.0])) == (1, 2)
    assert choose(np.array([0.1, 2.1, -1.9, 3.5, -4.0]), "extreme") == (3, 4)
    zg, yg = np.array([2.1, 1.0, -0.5, -2.2, -1.9, 2.0]), np.array([0, 0, 1, 1, 1, 1])
    assert choose_groups(zg, yg) == (0, 4, True) or choose_groups(zg, yg) == (0, 3, True)
    hi_, lo_, low_ = choose_groups(-zg, yg)
    assert not low_ and yg[hi_] == 1 and yg[lo_] == 0, "plaque group leaning high: the sick one is shown high"
    s = np.array([0.0, 10.0, 20.0, 30.0])
    assert list(segment_of(s, 10.0, 25.0)) == [0, 1, 1, 2]
    Y = np.c_[np.arange(10.0), np.zeros(10), np.zeros(10)]
    rgb = vertex_colours(np.array([[0.0, 1, 0], [9.0, 1, 0], [5.0, 5, 0]]), Y, np.arange(10.0), 3.0, 6.0,
                         np.array([[5.0, 4.0, 0.0]]))
    assert np.allclose(rgb[0], helpers.darken(SERIES[0], 0.05)) and np.allclose(rgb[1], helpers.darken(SERIES[2], 0.05))
    assert np.allclose(rgb[2], OTHER), "nearest to another branch: grey"
    Yc = np.c_[np.zeros(5), -np.arange(5.0), 0.1 * np.arange(5.0) ** 2]
    position, focal, up = map(np.asarray, camera(Yc))
    view = (focal - position) / np.linalg.norm(focal - position)
    assert abs(view[0]) > 0.99, "looks along the normal of the plane the artery lies in"
    assert abs(up @ view) < 1e-9 and up @ (Yc[0] - Yc[-1]) > 0, "ostium at the top"

    made = {}
    rng = np.random.default_rng(3)
    for i in range(40):
        geo, row = made_up(i, rng.uniform(1.0, 8.0))
        made[row[4]] = (geo, row)
    P = [row for _, row in made.values()]
    ids, X = helpers.segment_grids(P, 0, 0.0)
    Xf, _ = helpers.curves([p[:4] for p in P], 0, "ends", 0.0)
    assert np.allclose(X, Xf), "same curves as fpca_options"
    rest = [a for a in sys.argv[1:] if not a.startswith("--") and a not in ("pyvista", "matplotlib")]
    out = Path(rest[0]) if rest else Path(tempfile.mkdtemp())
    files = []
    for colour, segs, comps in (("segment", tuple(PARTS_EXTREMES), ("1",)), ("segment", ("proximal",), ("2", "3")),
                                ("curvature", ("proximal",), ("1",))):
        for seg, k in [(a, b) for a in segs for b in comps]:
            args = argparse.Namespace(segment=seg, component=k, smooth=0.0, pick="sd", sd=2.0, colour=colour,
                                      artery="LAD", renderer=renderer, frame="segment")
            files += run(P, lambda pid: made[pid][0], args, out / colour)
    flag = {pid: float(i % 3 == 0) for i, pid in enumerate(made)}  # a made-up group split
    args = argparse.Namespace(segment="proximal", component="1", smooth=0.0, pick="sd", sd=2.0, colour="segment",
                              artery="LAD", renderer=renderer, frame="segment", word="obstructive",
                              group_of=lambda pid, s: flag[pid])
    files += run(P, lambda pid: made[pid][0], args, out / "groups")
    assert any("profile_groups_LAD_proximal_pc1" in f.name for f in files)
    assert choose_quantiles(np.arange(9.0)) == [7, 4, 1]
    ids_h, Xh = helpers.segment_grids(P, 0, 0.0, (0.0, 0.5))
    assert len(ids_h) and Xh.shape[1] == helpers.GRID_N
    rng = np.random.default_rng(5)
    Dm = pd.DataFrame({"age": rng.normal(57, 9, len(made)), "sbp": rng.normal(135, 18, len(made)),
                       "tc": rng.normal(5.6, 1, len(made)), "hdl": rng.normal(1.6, 0.4, len(made)),
                       "male": rng.integers(0, 2, len(made)).astype(float), "smoking": rng.integers(0, 2, len(made)).astype(float)},
                      index=list(made))
    args = argparse.Namespace(segment="proximal", artery="LAD", smooth=0.0, portion=(0.0, 0.5), word="obstructive",
                              renderer=renderer, frame="segment")
    files += run_quantiles(P, lambda pid: made[pid][0], args, out / "quantiles", lambda pid, s: flag[pid], Dm)
    assert any("profile_quantiles_LAD_proximal_0-0.5_pc1" in f.name for f in files)
    assert all(f.stat().st_size > 0 for f in files)
    print(f"profile_extremes_3d: all checks passed ({out})")


# ---------------------------------------------------------------- main

def main_extremes():
    ap = argparse.ArgumentParser(description=DOC_EXTREMES, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="made-up arteries; optional output folder after it")
    ap.add_argument("--rows", default=None, help="the fpca_options folder (profiles.csv, boundaries.csv); figures here")
    ap.add_argument("--artery", default=None, choices=("all",) + tuple(helpers.ARTERIES),
                    help="default LAD; with --groups default all")
    ap.add_argument("--segment", default="all", choices=("all",) + tuple(PARTS_EXTREMES),
                    help="all (default): one FPCA and one figure for each of the three segments")
    ap.add_argument("--component", default="all", choices=("all", "1", "2", "3"),
                    help="all (default): one figure for each of components 1-3")
    ap.add_argument("--smooth", type=float, default=0.0, choices=SMOOTH, help="Gaussian SD in mm, as fpca_options")
    ap.add_argument("--pick", default="sd", choices=("sd", "extreme"))
    ap.add_argument("--sd", type=float, default=2.0, help="--pick sd: the scores closest to +SD and -SD")
    ap.add_argument("--colour", default="segment", choices=("segment", "curvature"))
    ap.add_argument("--frame", default="segment", choices=("segment", "artery", "tree"),
                    help="the view frames the segment of the FPCA (default), the artery, or the whole tree")
    ap.add_argument("--groups", default=None, choices=("obstructive", "any"),
                    help="exaggerated group pair from baseline_plaque_geometry (its rows in --rows)")
    ap.add_argument("--alpha", type=float, default=0.05, help="--groups: draw the segments with score-test p below it")
    ap.add_argument("--quantiles", action="store_true",
                    help="with --groups, --artery and --segment: three participants per group at score quantiles")
    ap.add_argument("--portion", type=float, nargs=2, default=(0.0, 1.0), metavar=("A", "B"),
                    help="--quantiles: the fraction A..B of the segment's arc length (0 0.5: the first half)")
    ap.add_argument("--renderer", default="matplotlib", choices=("matplotlib", "pyvista"),
                    help="matplotlib: the renderer and view of Figure 1.1 (default); pyvista: off-screen OpenGL")
    args, _ = ap.parse_known_args()
    if args.check:
        check_extremes(args.renderer if "--renderer" in sys.argv else "matplotlib")
        return
    from helpers import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / ("baseline_plaque_geometry" if args.groups else "fpca_options"))
    prof = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
    meta = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    by_art = helpers.by_artery(prof, meta)
    files = []
    cache = {}

    def geo_of_artery(artery):
        def geo_of(pid):  # a participant can be picked for several components
            if (pid, artery) not in cache:
                cache[(pid, artery)] = geometry(pid, artery)
            return cache[(pid, artery)]
        return geo_of

    if not args.groups:
        artery = args.artery if args.artery not in (None, "all") else "LAD"
        for seg in (PARTS_EXTREMES if args.segment == "all" else (args.segment,)):
            for k in (("1", "2", "3") if args.component == "all" else (args.component,)):
                print(f"{seg} {helpers.ARTERY_LABEL[artery]}, component {k}:")
                files += run(by_art[artery], geo_of_artery(artery),
                             argparse.Namespace(**{**vars(args), "artery": artery, "segment": seg, "component": k}),
                             rows / "profile_extremes")
        print("written:", ", ".join(str(f) for f in files))
        return

    kind = helpers.KINDS[args.groups]
    bl, _ = helpers.cohort_sheets()
    _, D = helpers.groups(bl, helpers.tracer_ids(), kind["min_rank"], kind["sick"])
    flags = {s: helpers.group_of(D, (s,)) for s in helpers.SEGS}
    group_of = lambda pid, s: flags[s].get(str(pid), np.nan)  # noqa: E731
    if args.quantiles:
        if args.artery in (None, "all") or args.segment == "all":
            raise SystemExit("--quantiles needs one --artery and one --segment")
        files = run_quantiles(by_art[args.artery], geo_of_artery(args.artery),
                              argparse.Namespace(**{**vars(args), "word": kind["sick"], "portion": tuple(args.portion)}),
                              rows / "profile_extremes", group_of, D)
        print("written:", ", ".join(str(f) for f in files))
        return
    arteries = helpers.ARTERIES if args.artery in (None, "all") else (args.artery,)
    for artery in arteries:
        for seg in (PARTS_EXTREMES if args.segment == "all" else (args.segment,)):
            part, name = PARTS_EXTREMES[seg], helpers.NAMES[artery][PARTS_EXTREMES[seg]]
            ids, X = helpers.segment_grids(by_art[artery], part, args.smooth)
            y = np.array([group_of(pid, name) for pid in ids], float)
            keep = ~np.isnan(y)
            n = (int((y[keep] == 0).sum()), int((y[keep] == 1).sum()))
            if min(n) < helpers.FPCA_MIN:
                print(f"{helpers.SEG_SHORT[name]}: not tested (n {n[0]} / {n[1]})")
                continue
            p = helpers.score_test(X[keep], y[keep], D.loc[[i for i, k in zip(ids, keep) if k]], k=1)["p"]
            print(f"{helpers.SEG_SHORT[name]}: first-score test p = {p:.4f} (n {n[0]} / {n[1]})")
            if p >= args.alpha:
                continue
            files += run(by_art[artery], geo_of_artery(artery),
                         argparse.Namespace(**{**vars(args), "artery": artery, "segment": seg, "component": "1",
                                               "group_of": group_of, "word": kind["sick"]}),
                         rows / "profile_extremes")
    print("written:", ", ".join(str(f) for f in files) if files else "nothing: no segment below --alpha")


# ====================================================================================================
# registration: was CGPS_data/thesis_final/registration.py
# ====================================================================================================

DOC_REGISTRATION = """Registration of the coronary centerlines following Sangalli et al. (2009, JASA, Section 3), then FPCA of the
registered curvature profiles and their relation to plaque at baseline.

    python CGPS_data/thesis_final/s05_curvature_profile.py registration                                          # = collect (if not done) +
                                                                                           #   diagnose (with rotation)
    python CGPS_data/thesis_final/s05_curvature_profile.py registration --collect [--workers 8] [--limit N]      # server: read the trees
    python CGPS_data/thesis_final/s05_curvature_profile.py registration --diagnose [--no-rotate]                 # no group data read
    python CGPS_data/thesis_final/s05_curvature_profile.py registration --analyse --window a,b [--k 3]            # the LAD window
    python CGPS_data/thesis_final/s05_curvature_profile.py registration --check                                  # synthetic, needs no data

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
  1  --collect: every participant of helpers.groups for either definition (plaque-free, or plaque
     of any grade in the nine segments; tracer files and the six risk factors), the artery from helpers.split on
     the tracer tree (points Y, arc length s from the ostium, boundaries pm, md) and the cohort's curvature profile
     (helpers.curvature_profile, Methods 02c). Saved in --rows (individual data, server only).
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
  9  plaque-free against plaque in any segment of the artery (helpers.group_of), for both
     definitions (obstructive, any): amplitude, logistic plaque ~ six risk factors [+ the window's average curvature
     in B] + the K scores per SD, LR test q = K, OR per SD each; phase, plaque ~ risk factors + m + p per SD, LR test
     q = 2. Group means with t 95% CI.
  10 not code: --diagnose prints the lines to record.

Outputs in results/ (aggregates only, counts 1-4 as <5): registration_diagnostics.md, registration_analysis.md
and registration_analysis_any.md; figures (PDF) in --rows: registration_derivatives_<artery>, registration_similarity,
registration_warps, registration_modes_<artery>[_any], registration_scores[_any]. Warps in --rows/warps.csv
(individual, server only).
"""


STEP = 0.5


BW, DEGREE = 3.0, 4


SPAN = 0.20


MAX_SHIFT, MAX_STRETCH = 5.0, 0.10


TOL = 0.01


ITERATIONS = 5


M_RANGE, P_MAX = (0.8, 1.25), 5.0


MIN_SHARE = 0.80


ARTERIES = ("LAD",)


LENGTH = 65.0


PARTS_REGISTRATION = {"pLAD": ("plad",), "mLAD": ("mlad",)}


PROFILE_LENGTH = (LENGTH + P_MAX) / M_RANGE[0]


MIN_OVERLAP = 10.0


MIN_REF = 5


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
    fit = fpca_mean(X, k) if variant == "A" else helpers.fpca(X, k)
    Z = fit[4] / fit[4].std(axis=0, ddof=1)
    R = helpers.risk_matrix(d)
    base = np.column_stack([np.ones(len(y)), R])
    if variant == "B":
        avg = X.mean(axis=1)
        base = np.column_stack([base, (avg - avg.mean()) / avg.std(ddof=1)])
    f0, f1 = helpers.fit_glm(base, y), helpers.fit_glm(np.column_stack([base, Z]), y)
    amp = {"b": f1["beta"][-k:], "se": f1["se"][-k:], "p": helpers.lr_test(f0, f1, k)[1],
           "means": [[helpers.mean_ci(Z[y == g, j]) for j in range(k)] for g in (0, 1)], "fve": fit[3], "fit": fit}
    W = (warps - warps.mean(axis=0)) / warps.std(axis=0, ddof=1)
    g0 = helpers.fit_glm(np.column_stack([np.ones(len(y)), R]), y)
    g1 = helpers.fit_glm(np.column_stack([np.ones(len(y)), R, W]), y)
    phase = {"b": g1["beta"][-2:], "se": g1["se"][-2:], "p": helpers.lr_test(g0, g1, 2)[1],
             "means": [[helpers.mean_ci(warps[y == g, j]) for j in range(2)] for g in (0, 1)],
             "means_z": [[helpers.mean_ci(W[y == g, j]) for j in range(2)] for g in (0, 1)]}
    return amp, phase


# ---------------------------------------------------------------- server: collect (step 1)

def collect_one(pid):
    from helpers import curvature_profile
    from helpers import graph, split
    try:
        arts = split(*graph(helpers.tracer_tree(pid)), roots=helpers.tracer_ostia(pid))
    except Exception:  # noqa: BLE001 - no curves; counted as missing
        return [], [], []
    cl, pr, bd = [], [], []
    for a in helpers.ARTERIES:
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
        if cut.sum() < helpers.MIN_POINTS:
            continue
        grid, G = smooth_derivatives(g["s"].to_numpy(float), g[["x", "y", "z"]].to_numpy(float))
        out.append({"id": pid, "grid": grid, "G": G, "prof": (pos[cut], kappa[cut]), "pm": B.at[pid, "pm"],
                    "md": B.at[pid, "md"]})
    return out


# ---------------------------------------------------------------- reports and figures

def label_registration(a):
    return helpers.ARTERY_LABEL.get(a, a)


def fmt_ms(x):
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    return "" if not len(x) else f"{np.mean(x):.3f} ({np.std(x, ddof=1):.3f}); median {np.median(x):.3f}"


def diagnostics_report(res, rotate):
    from helpers import count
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
        rows.append((label_registration(a), count(len(w)), len(h) - 1, fmt_ms(h[0]), fmt_ms(h[-1]),
                     f"{w[:, 0].mean():.3f} ({w[:, 0].std(ddof=1):.3f}), {w[:, 0].min():.2f} to {w[:, 0].max():.2f}",
                     f"{w[:, 1].mean():.2f} ({w[:, 1].std(ddof=1):.2f}), {w[:, 1].min():.1f} to {w[:, 1].max():.1f}"))
    L += ["## Similarity and warps\n"]
    L += [f"Still gaining >= {TOL} in the last iteration: " + ", ".join(
        f"{label_registration(a)} {100 * np.nanmean((r['reg']['history'][-1] - r['reg']['history'][-2]) >= TOL):.1f}% of curves"
        for a, r in res.items() if len(r["reg"]["history"]) > 1) + ".\n"]
    L += helpers.md_table(["artery", "curves", "iterations", "similarity before, mean (SD)", "similarity after, mean (SD)",
                      "m, mean (SD), range", "p mm, mean (SD), range"], rows)
    L += ["## Window (registered mm from the ostium) by coverage, from lengths only\n"]
    trows = []
    for a, r in res.items():
        for cov, s0, s1, n in r["windows"]:
            trows.append((label_registration(a), f"{100 * cov:.0f}%", f"{s0:.1f}" if s1 > s0 else "-",
                          f"{s1:.1f}" if s1 > s0 else "-", f"{max(s1 - s0, 0):.1f}", count(n),
                          f"{100 * n / len(r['curves']):.0f}%"))
    L += helpers.md_table(["artery", "aimed share", "start", "end", "length mm", "curves kept", "share kept"], trows)
    L += ["## Mean registered segment boundaries (mm from the ostium)\n"]
    L += helpers.md_table(["artery", "proximal/mid", "mid/distal"],
                     [(label_registration(a), f"{np.mean(r['pm_reg']):.1f}", f"{np.mean(r['md_reg']):.1f}")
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
    helpers.setup_mpl()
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
                helpers.style(ax)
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
                    ax.set_title(f"{label_registration(a)}, {lab} registration (median, 10-90%; dashed: reference)",
                                 fontsize=7.5, color=INK, loc="left")
            axes[2, col].set_xlabel("mm from the ostium", fontsize=8, color=INK2)
        fig.tight_layout()
        files += save_pdf(fig, folder, f"registration_derivatives_{label_registration(a)}{tag}")
        plt.close(fig)
    fig, axes = plt.subplots(1, len(res), figsize=(7.2, 2.8), squeeze=False)
    for ax, (a, r) in zip(axes[0], res.items()):
        helpers.style(ax)
        h = [x[~np.isnan(x)] for x in r["reg"]["history"]]
        ax.boxplot(h, showfliers=False, widths=0.6)
        ax.set_xticks(range(1, len(h) + 1), ["before"] + [str(i) for i in range(1, len(h))], fontsize=6.5)
        ax.set_title(label_registration(a), fontsize=8.5, color=INK, loc="left")
        ax.set_xlabel("iteration", fontsize=8, color=INK2)
    axes[0, 0].set_ylabel("similarity to the reference", fontsize=8, color=INK2)
    fig.tight_layout()
    files += save_pdf(fig, folder, f"registration_similarity{tag}")
    plt.close(fig)
    fig, axes = plt.subplots(2, len(res), figsize=(7.2, 4.4), squeeze=False)
    for j, (a, r) in enumerate(res.items()):
        for k, lab in enumerate(("stretch m", "shift p (mm)")):
            ax = axes[k, j]
            helpers.style(ax)
            x = r["reg"]["warps"][:, k]
            cnt, edges = np.histogram(x, bins=15)
            cnt = np.where(cnt >= 5, cnt, 0)  # bins with 1-4 curves are not drawn (disclosure)
            ax.bar(edges[:-1], cnt, width=np.diff(edges), align="edge", color=SERIES[j], alpha=0.8)
            ax.set_xlabel(lab, fontsize=8, color=INK2)
            if k == 0:
                ax.set_title(label_registration(a), fontsize=8.5, color=INK, loc="left")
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
            helpers.style(ax)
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
            ax.set_title(f"{label_registration(a)}, {lab}", fontsize=7.5, color=INK, loc="left")
            ax.set_xlabel("mm", fontsize=8, color=INK2)
            axes[2].plot(G[ok], mu[ok], color=SERIES[j], lw=1.4, label=("before", "after")[j])
        axes[0].set_ylabel("curvature (degrees/mm)", fontsize=8, color=INK2)
        axes[0].legend(fontsize=6.5, frameon=False)
        helpers.style(axes[2])
        axes[2].set_title("mean curvature, before and after", fontsize=7.5, color=INK, loc="left")
        axes[2].set_xlabel("mm", fontsize=8, color=INK2)
        axes[2].legend(fontsize=6.5, frameon=False)
        fig.suptitle("Segment boundaries dotted (mean). Sharper peaks after = bends lined up across people.",
                     fontsize=7, color=INK2, x=0.02, ha="left")
        fig.tight_layout()
        files += save_pdf(fig, folder, f"registration_curvature_{label_registration(a)}{tag}")
        plt.close(fig)
    return files


def analysis_report(out, k):
    from helpers import count
    L = [f"# Registered curvature: plaque-free vs {helpers.W['title']}\n",
         "Registration following Sangalli et al. (2009) Section 3 (registration.py), first "
         f"{LENGTH:g} mm of the LAD. The window is split at the mean registered pLAD/mLAD boundary; each part is its own "
         f"model, plaque in that segment against plaque-free; BL data only. FPCA (A) around the sample mean (Sangalli), (B) each curve minus its own "
         f"mean with the window's average curvature in the base. K = {k}. Phase: the warp's stretch m and shift p.\n"]
    for a, r in out.items():
        L.append(f"## {label_registration(a)}: window {r['window'][0]:.1f}-{r['window'][1]:.1f} mm, plaque-free "
                 f"{count(r['n'][0])}, {helpers.W['sick']} {count(r['n'][1])}\n")
        if "A" not in r:
            L.append(f"Not tested: fewer than {helpers.FPCA_MIN} curves in a group.\n")
            continue
        for v in ("A", "B"):
            amp = r[v][0]
            L.append(f"### Amplitude, variant {v}: LR p = {helpers.fmt_p(amp['p'])} (q = {k})\n")
            L += helpers.md_table(["component", "FVE, %", "plaque-free, mean score (95% CI)",
                              f"{helpers.W['sick']}, mean score (95% CI)", "OR per SD (95% CI)"],
                             [(j + 1, f"{100 * amp['fve'][j]:.1f}",
                               *(f"{m_:.2f} ({lo:.2f} to {hi:.2f})" for _, m_, lo, hi in
                                 (amp["means"][0][j], amp["means"][1][j])),
                               helpers.or_ci(amp["b"][j], amp["se"][j])) for j in range(k)])
        ph = r["A"][1]
        L.append(f"### Phase: LR p = {helpers.fmt_p(ph['p'])} (q = 2)\n")
        L += helpers.md_table(["warp", "plaque-free, mean (95% CI)", f"{helpers.W['sick']}, mean (95% CI)",
                          "OR per SD (95% CI)"],
                         [(nm, *(f"{m_:.3f} ({lo:.3f} to {hi:.3f})" for _, m_, lo, hi in
                                 (ph["means"][0][j], ph["means"][1][j])), helpers.or_ci(ph["b"][j], ph["se"][j]))
                          for j, nm in enumerate(("stretch m", "shift p (mm)"))])
    return "\n".join(L)


def plot_analysis(out, k, folder):
    import matplotlib.pyplot as plt
    helpers.setup_mpl()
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
                helpers.style(ax)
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
        fig.suptitle(f"{label_registration(a)}: mean (grey) +- 2 sqrt(lambda) phi (dotted +, dashed -); boundaries dotted",
                     fontsize=7.5, color=INK2, x=0.02, ha="left")
        fig.tight_layout()
        files += save_pdf(fig, folder, f"registration_modes_{label_registration(a)}{helpers.W['suffix']}")
        plt.close(fig)
    arts = [a for a in out if "A" in out[a]]
    if arts:
        cols = helpers.group_colours(2)
        fig, axes = plt.subplots(len(arts), 3, figsize=(7.2, 2.4 * len(arts)), squeeze=False)
        for i, a in enumerate(arts):
            r = out[a]
            for c, (v, title) in enumerate((("A", "scores, A"), ("B", "scores, B"), ("phase", "warp"))):
                ax = axes[i, c]
                helpers.style(ax)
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
                ax.set_title(f"{label_registration(a)}, {title}", fontsize=7.5, color=INK, loc="left")
        fig.suptitle(f"Light: plaque-free, dark: {helpers.W['sick']} in the segment; mean with 95% CI", fontsize=7.5,
                     color=INK2, x=0.02, ha="left")
        fig.tight_layout()
        files += save_pdf(fig, folder, f"registration_scores{helpers.W['suffix']}")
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
            print(f"{label_registration(a)}: {len(cv)} curves")
        reg = register(cv, rotate, max_iter, verbose)
        res[a] = {"curves": cv, "reg": reg, "windows": window_table([c["prof"] for c in cv], reg["warps"]),
                  "pm_reg": [m * c["pm"] + p for c, (m, p) in zip(cv, reg["warps"])],
                  "md_reg": [m * c["md"] + p for c, (m, p) in zip(cv, reg["warps"])]}
    return res


def analyse_registration(res, D, windows, k):
    out = {}
    r = res.get("LAD")
    if r is None or "LAD" not in windows:
        return out
    cv, W = r["curves"], r["reg"]["warps"]
    w0, w1 = windows["LAD"]
    pm = float(np.mean(r["pm_reg"]))
    for part, segs, win in (("pLAD", PARTS_REGISTRATION["pLAD"], (w0, min(pm, w1))), ("mLAD", PARTS_REGISTRATION["mLAD"], (max(pm, w0), w1))):
        if win[1] - win[0] < 5:
            continue
        keep, X, grid = registered_curvature([c["prof"] for c in cv], W, win)
        ids = [cv[i]["id"] for i in keep]
        y = helpers.group_of(D, segs).reindex(ids).to_numpy(float)
        ok = ~np.isnan(y)
        n = (int((y[ok] == 0).sum()), int((y[ok] == 1).sum()))
        o = {"window": win, "n": n, "grid": grid,
             "boundaries": (pm, float(np.mean(r["md_reg"])))}
        if min(n) >= helpers.FPCA_MIN:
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
    from helpers import curvature_profile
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
    for s_ in helpers.SEGS:
        D[f"obs_{s_}"] = g if s_ in helpers.NAMES["LAD"] else 0.0
    D["clean"] = 1 - g
    return (pd.DataFrame(cl, columns=["id", "artery", "s", "x", "y", "z"]),
            pd.DataFrame(pr, columns=["id", "artery", "pos", "kappa"]),
            pd.DataFrame(bd, columns=["id", "artery", "pm", "md", "end"]), D, np.array(truth))


def check_registration():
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
        out = analyse_registration(res, D_a, {"LAD": (win[1], win[2])}, 3)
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
        for kind in helpers.KINDS:
            helpers.use(kind)
            out = analyse_registration(res, D, {"LAD": (win[1], win[2])}, 3)
            files += plot_analysis(out, 3, tmp)
            assert "Phase" in analysis_report(out, 3)
        assert all(f.exists() for f in files)
    helpers.use("obstructive")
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


def main_registration():
    ap = argparse.ArgumentParser(description=DOC_REGISTRATION, formatter_class=argparse.RawDescriptionHelpFormatter)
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
        check_registration()
        return
    from helpers import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "registration")
    here = Path(__file__).resolve().parent / "results"
    play = not (args.collect or args.diagnose or args.analyse)  # no flags: collect if needed, then diagnose
    if args.collect or (play and not (rows / "centerlines.csv").exists()):
        bl, _ = helpers.cohort_sheets()
        have = helpers.tracer_ids()
        _, D = helpers.groups(bl, have, helpers.KINDS["any"]["min_rank"], "plaque")  # the widest set: either definition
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
            bl, _ = helpers.cohort_sheets()
            have = helpers.tracer_ids()
            for kind, kk in helpers.KINDS.items():
                helpers.use(kind)
                _, D = helpers.groups(bl, have, kk["min_rank"], kk["sick"])
                out = analyse_registration(res, D, windows, args.k)
                text = analysis_report(out, args.k)
                (here / f"registration_analysis{tag}{helpers.W['suffix']}.md").write_text(text, encoding="utf-8")
                files = plot_analysis(out, args.k, rows)
                print(text)
                print("figures:", ", ".join(str(f) for f in files))


# ====================================================================================================
# registration_explained: was CGPS_data/thesis_final/registration_explained.py
# ====================================================================================================

DOC_REGISTRATION_EXPLAINED = """A visual walk-through of s05_curvature_profile.py (registration) on made-up arteries: one page per step, drawn with the script's own
functions, so the pictures show what the code does. Needs no data.

    python CGPS_data/thesis_final/s05_curvature_profile.py registration_explained     # -> registration_explained.pdf in results/

Written 2026-12-05 (user: "make a pdf explaining visually what the code does"). The arteries are the synthetic LADs of
s05_curvature_profile.check_registration (one template seen through random warps h(s) = m s + p); the groups in the last page are planted.
"""


HERE = Path(__file__).resolve().parent


MUTED_REGISTRATION_EXPLAINED = "#8a8984"


GREY = "#c9c8c3"


XYZ = (SERIES[0], SERIES[1], SERIES[2])


GROUPS = (SERIES[0], SERIES[1])


def page(plt, title, text, rows=1, cols=3, height=7.4, **kw):
    fig = plt.figure(figsize=(10.5, height))
    fig.text(0.04, 0.965, title, fontsize=14, color=INK, va="top", weight="bold")
    fig.text(0.04, 0.915, "\n".join(textwrap.wrap(text, 150)), fontsize=8.8, color=INK2, va="top", linespacing=1.45)
    gs = fig.add_gridspec(rows, cols, left=0.07, right=0.97, bottom=0.08, top=kw.pop("top", 0.74), **kw)
    return fig, gs


def ax_of(fig, spec, title, **kw):
    ax = fig.add_subplot(spec, **kw)
    if kw.get("projection") != "3d":
        helpers.style(ax)
    ax.set_title(title, fontsize=9.5, color=INK, loc="left")
    return ax


def box(ax, x, y, w, h, head, body, colour):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02", fc="white",
                                ec=colour, lw=1.6))
    ax.text(x + 0.015, y + h - 0.03, head, fontsize=10, color=INK, va="top", weight="bold")
    ax.text(x + 0.015, y + h - 0.09, body, fontsize=8.2, color=INK2, va="top", linespacing=1.5)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1.2))


# ---------------------------------------------------------------- pages

def p_overview(plt):
    fig = plt.figure(figsize=(10.5, 7.4))
    fig.text(0.04, 0.965, "registration.py: what it does", fontsize=15, color=INK, va="top", weight="bold")
    fig.text(0.04, 0.915, "\n".join(textwrap.wrap(
        "Sangalli et al. (2009), Section 3, applied to the LAD, LCx and RCA. Bends sit at different distances from "
        "the ostium in different people (phase). Registration lines the arteries up first, so the FPCA afterwards "
        "describes how much the aligned arteries bend (amplitude), and the warps themselves describe where. Three "
        "runs; the choices are made in the middle run, which reads no plaque data. Every picture on the next pages "
        "is drawn with the script's own functions on made-up arteries.", 150)),
        fontsize=9, color=INK2, va="top", linespacing=1.45)
    ax = fig.add_axes([0.03, 0.05, 0.94, 0.72])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    w, h = 0.29, 0.62
    box(ax, 0.01, 0.3, w, h, "1  --collect  (slow, once)",
        "Step 1. For every participant\n(plaque-free or plaque at baseline):\n\n"
        "the tracer tree  $\\rightarrow$  split_trunks.split\n  $\\rightarrow$ each artery's points x, y, z\n  $\\rightarrow$ arc length s from the "
        "ostium\n  $\\rightarrow$ segment boundaries\n  $\\rightarrow$ the cohort's curvature profile\n\nSaved as csv on the server\n"
        "(individual data, stays there).", SERIES[0])
    box(ax, 0.355, 0.3, w, h, "2  --diagnose  (no plaque data)",
        "LAD only, its first 65 mm (pLAD, mLAD)\n"
        "Step 2  position = s, mm from the ostium\n           (no stretch to [0, 1])\n"
        "Step 3  smooth x, y, z $\\rightarrow$ x', y', z'\n           (local polynomial, degree 4, 3 mm)\n"
        "Step 4  register on x', y', z':\n           rotation + warps h(s) = m s + p,\n"
        "           5 rounds (Sangalli)\n"
        "Step 5  report: similarity before/after,\n           m and p, share still gaining\n"
        "Step 7  window table from lengths only\n\n"
        "Pressing play = collect (if needed) +\ndiagnose (with rotation).", SERIES[1])
    box(ax, 0.70, 0.3, w, h, "3  --analyse --window ...",
        "Step 6  registered curvature\n           C(s) = kappa((s - p) / m)\n"
        "Step 8  FPCA inside the window\n           A: around the sample mean (Sangalli)\n"
        "           B: each curve's own mean removed\n"
        "Step 9  pLAD and mLAD part, each: plaque-\n           free vs plaque in that segment,\n           adjusted for the six risk factors:\n"
        "           amplitude: K scores, LR q = K\n           phase: m and p, LR q = 2\n\n"
        "Both definitions: obstructive and any.", SERIES[2])
    arrow(ax, 0.30 + 0.012, 0.61, 0.355 - 0.012, 0.61)
    arrow(ax, 0.645 + 0.012, 0.61, 0.70 - 0.012, 0.61)
    ax.text(0.5, 0.17, "Step 10, between run 2 and run 3: you read registration_diagnostics.md, choose the LAD "
            "window and rotation yes/no,\nand record them (dated, in CLAUDE.md) before any follow-up outcome is "
            "linked.", ha="center", fontsize=9, color=INK, linespacing=1.5,
            bbox=dict(boxstyle="round,pad=0.6", fc="#f4f3ef", ec=GREY))
    return fig


def p_smoothing(plt, rng):
    s, Y = made_curve(1.0, 0.0, 85, rng, noise=0.08)
    grid, G = smooth_derivatives(s, Y)
    fig, gs = page(plt, "Steps 1-3: one artery, its position from the ostium, and its derivatives",
                   "Each artery comes as points x, y, z with s = the distance along the centerline from the ostium "
                   "(mm). Nothing is stretched: a 70 mm artery stays 70 mm long. Each coordinate is then smoothed "
                   "against s with a local polynomial of degree 4: around every grid point (each 0.5 mm) a "
                   "polynomial is fitted by weighted least squares, the weights a Gaussian bell of SD 3 mm, and its "
                   "slope at the point is the derivative. x', y', z' say which way the artery heads at each mm; they "
                   "are what the registration aligns.", wspace=0.32, width_ratios=(1.3, 1, 1))
    ax = ax_of(fig, gs[0, 0], "a  the centerline (made-up LAD)", projection="3d")
    sc = ax.scatter(*Y.T, c=s, cmap="viridis", s=3)
    ax.scatter(*Y[0], color=INK, s=30)
    ax.text(*Y[0], "  ostium, s = 0", fontsize=8, color=INK)
    for b, lab in ((25, "pm"), (50, "md")):
        i = np.searchsorted(s, b)
        ax.scatter(*Y[i], color=PALETTE[6], s=25, marker="D")
        ax.text(*Y[i], f"  {lab} boundary", fontsize=7.5, color=PALETTE[6])
    ax.set_xticklabels([]), ax.set_yticklabels([]), ax.set_zticklabels([])
    cb = fig.colorbar(sc, ax=ax, shrink=0.55, pad=0.02)
    cb.set_label("s (mm from the ostium)", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    ax = ax_of(fig, gs[0, 1], "b  x against s, and the smoothing window at s = 30")
    ax.plot(s, Y[:, 0], ".", ms=2, color=MUTED_REGISTRATION_EXPLAINED, label="points")
    ax.plot(s, Y[:, 0] - Y[0, 0] + Y[0, 0], lw=0)
    s0 = 30
    w = np.exp(-0.5 * ((s - s0) / BW) ** 2)
    near = np.abs(s - s0) <= 4 * BW
    V = (s[near] - s0)[:, None] ** np.arange(DEGREE + 1)
    beta = np.linalg.lstsq(V * np.sqrt(w[near])[:, None], Y[near, 0] * np.sqrt(w[near]), rcond=None)[0]
    xx = np.linspace(s0 - 8, s0 + 8, 60)
    ax.plot(xx, ((xx - s0)[:, None] ** np.arange(DEGREE + 1)) @ beta, color=SERIES[2], lw=1.8,
            label="local polynomial at s = 30")
    ax.plot(xx, beta[0] + beta[1] * (xx - s0), "--", color=INK, lw=1, label=f"its slope = x'(30) = {beta[1]:.2f}")
    lo = ax.get_ylim()[0]
    ax.fill_between(s, lo, lo + w * 4, color=SERIES[1], alpha=0.35, lw=0, label="Gaussian weights, SD 3 mm")
    ax.set_xlabel("s (mm)", fontsize=8.5)
    ax.set_ylabel("x (mm)", fontsize=8.5)
    ax.legend(fontsize=7, frameon=False, loc="upper right")
    ax = ax_of(fig, gs[0, 2], "c  the derivatives x', y', z' on a 0.5 mm grid")
    for c, lab in enumerate("xyz"):
        ax.plot(grid, G[:, c], color=XYZ[c], lw=1.5, label=f"{lab}'")
    ax.axhline(0, color=GREY, lw=0.6)
    ax.set_xlabel("s (mm)", fontsize=8.5)
    ax.set_ylabel("change in mm per mm of artery", fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, ncol=3)
    return fig


def p_similarity(plt, rng):
    s, Y = made_curve(1.0, 0.0, 85, rng)
    s2, Y2 = made_curve(1.07, 4.0, 75, rng)
    A = dict(zip(("grid", "G"), smooth_derivatives(s, Y)))
    B = dict(zip(("grid", "G"), smooth_derivatives(s2, Y2)))
    S = np.arange(-20, 120, STEP)
    GA, okA = warped(A, 1.0, 0.0, S)
    GB, okB = warped(B, 1.0, 0.0, S)
    r0 = similarity(GB, okB, GA, okA)
    a, b, r1 = best_step(B, 1.0, 0.0, S, np.nan_to_num(GA), okA)
    GBw, okBw = warped(B, a, b, S)
    fig, gs = page(plt, "Step 4a: how alike two arteries are (the similarity) and the warp h(s) = m s + p",
                   "The similarity compares two arteries' derivatives on the stretch both cover: per coordinate the "
                   "cosine of the two curves, sum(g1' g0') / sqrt(sum g1'^2 sum g0'^2), then the mean over x, y, z "
                   "(Sangalli's index (2)). 1 = the same shape along s. The warp h(s) = m s + p moves a curve along "
                   "the common axis: p shifts it (mm), m stretches it (m = 1.05 is 5% longer). Here curve B is the "
                   "same artery as A seen 4 mm later and 7% stretched; the best warp within one step (at most "
                   "5 mm and 10%) finds it.", wspace=0.3)
    for j, (title, G, ok, r) in enumerate((("a  before: B as measured", GB, okB, r0),
                                            (f"b  after: B warped, m = {a:.3f}, p = {b:.1f} mm", GBw, okBw, r1))):
        ax = ax_of(fig, gs[0, j], title)
        ov = ok & okA
        ax.axvspan(S[ov][0], S[ov][-1], color="#f4f3ef", lw=0)
        ax.plot(S[okA], GA[okA, 0], color=INK, lw=1.4, label="A, x'")
        ax.plot(S[ok], G[ok, 0], color=SERIES[1], lw=1.6, label="B, x'")
        ax.text(0.03, 0.04, f"similarity = {r:.3f}", transform=ax.transAxes, fontsize=9, color=INK,
                bbox=dict(fc="white", ec=GREY, boxstyle="round"))
        ax.set_xlabel("common axis (mm)", fontsize=8.5)
        ax.legend(fontsize=7.5, frameon=False, loc="upper right")
        if j == 0:
            ax.text(S[ov][0] + 1, ax.get_ylim()[1] * 0.92, "overlap (shaded)", fontsize=7, color=INK2)
    ax = ax_of(fig, gs[0, 2], "c  warps: where s on the artery lands")
    u = np.linspace(0, 80, 50)
    for (m, p, lab, col) in ((1, 0, "identity", MUTED_REGISTRATION_EXPLAINED), (1, 5, "shift p = 5 mm", SERIES[0]),
                             (1.1, 0, "stretch m = 1.10", SERIES[1]), (0.92, -4, "m = 0.92, p = -4", SERIES[2])):
        ax.plot(u, m * u + p, color=col, lw=1.6, label=lab)
    ax.set_xlabel("s on the artery (mm from its ostium)", fontsize=8.5)
    ax.set_ylabel("h(s), position on the common axis", fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False)
    return fig


def p_iteration(plt, cv, reg):
    S = reg["S"]
    n = len(cv)
    ref0 = reference(cv, np.tile([1.0, 0.0], (n, 1)), S)
    fig, gs = page(plt, "Step 4b: the loop that registers all arteries together (Procrustes)",
                   "Start with no warps. Then repeat: (E) the reference = a loess smooth (span 20%) of all curves' "
                   "current x', y', z' together; (M) for each curve, the warp step (at most +-5 mm, +-10%) that makes "
                   "it most similar to the reference, added onto its warp so far, the whole warp kept within m 0.8-1.25 and "
                   "p between -5 and 5 mm and at least 80% of the curve overlapping the reference; (normalise) one common map so the "
                   "mean m = 1 and mean p = 0, so the common axis keeps the cohort's average scale. Five rounds, as "
                   "Sangalli. (On the real data each curve is also turned onto the reference; not drawn here.) "
                   f"Below: {n} made-up LADs, x' only.", rows=1, cols=3, wspace=0.3)
    for j, (title, warps, ref) in enumerate((("a  before: as measured from the ostium", np.tile([1.0, 0.0], (n, 1)),
                                              ref0),
                                             ("b  after registration", reg["warps"], reg["ref"]))):
        ax = ax_of(fig, gs[0, j], title)
        for i, c in enumerate(cv):
            G, ok = warped(c, *warps[i], S)
            ax.plot(S[ok], G[ok, 0], color=GREY, lw=0.6)
        ok = ~np.isnan(ref[:, 0])
        ax.plot(S[ok], ref[ok, 0], color=SERIES[2], lw=2, label="reference (loess)")
        ax.set_xlabel("common axis (mm)", fontsize=8.5)
        ax.set_ylabel("x'", fontsize=8.5)
        ax.set_xlim(-5, 95)
        ax.legend(fontsize=7.5, frameon=False, loc="lower left")
    ax = ax_of(fig, gs[0, 2], "c  similarity per round")
    h = [x[~np.isnan(x)] for x in reg["history"]]
    ax.boxplot(h, showfliers=False, widths=0.55, medianprops=dict(color=SERIES[1]))
    ax.set_xticks(range(1, len(h) + 1), ["before"] + [str(i) for i in range(1, len(h))], fontsize=7.5)
    gain = np.nanmedian(reg["history"][-1] - reg["history"][-2])
    ax.text(0.97, 0.05, f"mean {np.mean(h[0]):.3f} $\\rightarrow$ {np.mean(h[-1]):.3f}\nlast round: median gain "
            f"{gain:.4f}", transform=ax.transAxes, ha="right", fontsize=8, color=INK,
            bbox=dict(fc="white", ec=GREY, boxstyle="round"))
    ax.set_xlabel("round", fontsize=8.5)
    ax.set_ylabel("similarity to the reference", fontsize=8.5)
    return fig


def p_window(plt, cv, reg, win):
    W = reg["warps"]
    dom = np.array([registered_domain(c["prof"], *w) for c, w in zip(cv, W)])
    fig, gs = page(plt, "Steps 5 and 7: the warps and the window",
                   "The warps are reported as they are: m (stretch) and p (shift, mm) per artery. The window is the "
                   "stretch of the common axis that the analysis uses. Every artery covers a different stretch after "
                   "warping (its start m*0 + p, its end m*L + p), and the FPCA needs one shared grid, so the window "
                   "table lists the stretch covered completely by 100%, 95% and 90% of the arteries, and how many "
                   "that keeps. It uses lengths only. Arteries that do not cover the chosen window are left out of "
                   "the FPCA.", cols=3, wspace=0.32, width_ratios=(1, 1, 1.6))
    for j, (k, lab, unit) in enumerate(((0, "a  stretch m", ""), (1, "b  shift p", " (mm)"))):
        ax = ax_of(fig, gs[0, j], lab)
        ax.hist(W[:, k], bins=12, color=SERIES[j], ec="white")
        ax.axvline(W[:, k].mean(), color=INK, lw=1, ls="--")
        ax.set_xlabel(("m" if k == 0 else "p") + unit, fontsize=8.5)
        ax.set_ylabel("arteries", fontsize=8.5)
    ax = ax_of(fig, gs[0, 2], "c  the stretch each artery covers after warping, and the windows")
    o = np.argsort(dom[:, 1])
    for r, i in enumerate(o):
        ax.plot(dom[i], [r, r], color=GREY, lw=1.2)
    cols = (SERIES[2], SERIES[1], SERIES[0])
    for (cov, a, b, n), col, y in zip(win, cols, (1.08, 1.03, 0.98)):
        ax.axvspan(a, b, color=col, alpha=0.12, lw=0)
        ax.plot([a, b], [len(o) * y] * 2, color=col, lw=3, solid_capstyle="butt",
                label=f"{100 * cov:.0f}% cover it: {a:.1f} to {b:.1f} mm, {n} arteries kept")
    ax.set_ylim(-1, len(o) * 1.13)
    ax.set_xlim(dom[:, 0].min() - 5, dom[:, 1].max() + 5)
    ax.legend(fontsize=7.5, frameon=True, framealpha=0.95, edgecolor=GREY, loc="lower left")
    ax.set_yticks([])
    ax.set_xlabel("common axis (mm)", fontsize=8.5)
    ax.set_ylabel("arteries, by where they end", fontsize=8.5)
    return fig


def p_curvature(plt, cv, reg, window):
    W = reg["warps"]
    keep, X, grid = registered_curvature([c["prof"] for c in cv], W, window)
    fig, gs = page(plt, "Step 6: the curvature profile, before and after registration",
                   "The warps were found on the derivatives; they are then applied to the cohort's curvature profile "
                   "(Methods 02c), unchanged in value: C(s) = kappa((s - p) / m), the curvature the artery had at the "
                   "spot that h moves to s. Before, each bend sits at a different distance from the ostium and the "
                   "mean smears it out; after, the bends line up and the mean keeps them. The FPCA is run on the "
                   "right panel, inside the window.", cols=2, wspace=0.22)
    for j, (title, warp) in enumerate((("a  before: curvature against s from the ostium", False),
                                       (f"b  after: registered, window {window[0]:.0f} to {window[1]:.0f} mm",
                                        True))):
        ax = ax_of(fig, gs[0, j], title)
        if warp:
            for x in X:
                ax.plot(grid, x, color=GREY, lw=0.6)
            ax.plot(grid, X.mean(0), color=SERIES[1], lw=2.2, label="mean")
        else:
            G = np.arange(window[0], window[1] + 1e-9, STEP)
            Xr = np.array([np.degrees(np.interp(G, *c["prof"])) for c in cv])
            for x in Xr:
                ax.plot(G, x, color=GREY, lw=0.6)
            ax.plot(G, Xr.mean(0), color=SERIES[1], lw=2.2, label="mean")
        ax.set_xlabel("mm" + (" on the common axis" if warp else " from the ostium"), fontsize=8.5)
        ax.set_ylabel("curvature (degrees/mm)", fontsize=8.5)
        ax.legend(fontsize=8, frameon=False)
    return fig, X, grid, keep


def p_fpca(plt, X, grid):
    fig, gs = page(plt, "Step 8: FPCA of the registered curvature, two variants",
                   "Both variants find the main ways the registered profiles differ from each other. A (Sangalli): "
                   "around the sample mean, so component 1 often says 'more or less curvature overall'. B (as in the "
                   "rest of the thesis): each profile's own mean is removed first, so the components describe where "
                   "along the window it bends more, and the average curvature enters the test model as its own term. "
                   "Each panel: the mean (black) and the mean +- 2 SD of that component's score (coloured).",
                   rows=2, cols=3, wspace=0.3, hspace=0.55)
    for r, (v, fit) in enumerate((("A", fpca_mean(X, 3)), ("B", helpers.fpca(X, 3)))):
        mu, V, lam, fve = fit[:4]
        for k in range(3):
            ax = ax_of(fig, gs[r, k], f"{v}  component {k + 1}  ({100 * fve[k]:.0f}% of the variation)")
            d = 2 * np.sqrt(lam[k]) * V[k]
            ax.plot(grid, mu, color=INK, lw=1.4)
            ax.plot(grid, mu + d, color=COMP_COLOURS[k], lw=1.6, label="+2 SD")
            ax.plot(grid, mu - d, color=COMP_COLOURS[k], lw=1.6, ls="--", label="-2 SD")
            ax.set_xlabel("common axis (mm)", fontsize=8)
            if k == 0:
                ax.set_ylabel("degrees/mm" + (" (own mean removed)" if v == "B" else ""), fontsize=8)
                ax.legend(fontsize=7, frameon=False)
    return fig


def p_tests(plt):
    fig, gs = page(plt, "Step 9: plaque-free against plaque, adjusted for the six risk factors",
                   "Two questions per artery, each a logistic regression of plaque (1) against plaque-free (0) with the "
                   "six risk factors in both models. Amplitude: do the aligned arteries bend differently? The K "
                   "scores (per SD) are added, LR test with q = K. Phase: do the bends sit at different places? m and "
                   "p (per SD) are added, LR test with q = 2. Below, made-up cohorts with one difference planted "
                   "each: on the left the plaque group's bend sits 4 mm later (phase), on the right it is sharper "
                   "(amplitude). Each test finds its own and leaves the other.", cols=2, wspace=0.25)
    for j, (kw, title) in enumerate((({"shift_group": 4.0}, "a  planted: the bend sits 4 mm later (phase)"),
                                     ({"bend_group": 1.0}, "b  planted: the bend is sharper (amplitude)"))):
        cl, pr, bd, D, _ = synthetic_rows(n=160, seed=5, **kw)
        res = diagnose(cl, pr, bd, False, 20, verbose=False)
        r = res["LAD"]
        win = r["windows"][0]
        cv, W = r["curves"], r["reg"]["warps"]
        keep, X, grid = registered_curvature([c["prof"] for c in cv], W, (win[1], win[2]))
        y = helpers.group_of(D, helpers.NAMES["LAD"]).reindex([cv[i]["id"] for i in keep]).to_numpy(float)
        amp, ph = tests(X, y, D.loc[[cv[i]["id"] for i in keep]], W[keep], 3, "A")
        Z = amp["fit"][4] / amp["fit"][4].std(axis=0, ddof=1)
        Wz = (W[keep] - W[keep].mean(0)) / W[keep].std(0, ddof=1)
        ax = ax_of(fig, gs[0, j], title)
        cols = [("p (shift)", Wz[:, 1]), ("m (stretch)", Wz[:, 0]),
                ("score 1", Z[:, 0]), ("score 2", Z[:, 1]), ("score 3", Z[:, 2])]
        for x, (lab, v) in enumerate(cols):
            for g in (0, 1):
                vv = v[y == g]
                xs = x + (g - 0.5) * 0.36 + rng_j.uniform(-0.07, 0.07, len(vv))
                ax.scatter(xs, vv, s=5, color=GROUPS[g], alpha=0.5, lw=0,
                           label=(("plaque-free", "plaque")[g] if x == 0 else None))
                ax.plot([x + (g - 0.5) * 0.36 - 0.13, x + (g - 0.5) * 0.36 + 0.13], [vv.mean()] * 2, color=INK, lw=1.6)
        ax.axvline(1.5, color=GREY, lw=0.8)
        ax.set_xticks(range(len(cols)), [c[0] for c in cols], fontsize=8)
        ax.set_ylabel("per SD", fontsize=8.5)
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi + 1.2)
        ax.text(0.5, hi + 0.6, f"phase test (m, p), q = 2:\n$p$ {helpers.fmt_p_tex(ph['p'])}", ha="center", fontsize=8,
                color=INK)
        ax.text(3, hi + 0.6, f"amplitude test (3 scores), q = 3:\n$p$ {helpers.fmt_p_tex(amp['p'])}", ha="center", fontsize=8,
                color=INK)
        ax.legend(fontsize=7.5, frameon=False, loc="lower left", markerscale=2)
    return fig


rng_j = np.random.default_rng(7)


def main_registration_explained():
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    helpers.setup_mpl()
    rng = np.random.default_rng(3)
    cl, pr, bd, _, _ = synthetic_rows(n=60, seed=2)
    cv = curves_of(cl, pr, bd, "LAD")
    reg = register(cv, max_iter=30)
    win = window_table([c["prof"] for c in cv], reg["warps"])
    window = (np.ceil(win[1][1]), np.floor(win[1][2]))
    out = HERE / "results" / "registration_explained.pdf"
    with PdfPages(out) as pdf:
        figs = [p_overview(plt), p_smoothing(plt, rng), p_similarity(plt, rng), p_iteration(plt, cv, reg),
                p_window(plt, cv, reg, win)]
        f, X, grid, _ = p_curvature(plt, cv, reg, window)
        figs += [f, p_fpca(plt, X, grid), p_tests(plt)]
        for f in figs:
            pdf.savefig(f)
            plt.close(f)
    print(out)


# ====================================================================================================
# command line
# ====================================================================================================

COMMANDS = {
    "covariates": main_covariates,
    "fpca_options": main_fpca_options,
    "extremes": main_extremes,
    "registration": main_registration,
    "registration_explained": main_registration_explained,
}
CHECKS = ("covariates", "fpca_options", "extremes", "registration")  # the commands with a --check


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
