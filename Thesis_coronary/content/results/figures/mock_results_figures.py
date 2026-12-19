"""Mock versions of the Results figures, to set their style before the server run (2026-12-10, user: "show me the
result section with a mock version of the plots so we can edit the style before running on the server"; plan
flickering-swinging-robin).

    python Thesis_coronary/content/results/figures/mock_results_figures.py

EVERY VALUE IS MADE UP. The odds ratios, p-values and counts are the \\mock{} numbers of the Results text (blue);
the Bland-Altman pairs, the known-group dots, beta(t), the modes and the segment counts are simulated to roughly match
the reported n, bias and limits. No patient data are read.

The figures are drawn by the same functions the server scripts call, so a style change made here is made in the
server code too:
    association_forest       s06_association_prediction.draw_forest (one series)                 fig:results-association
    profile_beta             s06_association_prediction.draw_beta                                fig:results-beta
    profile_components       s06_association_prediction.draw_components                          fig:results-fpca-components
    profile_modes            s06_association_prediction.draw_modes                               (not in the thesis)
    bland_altman             s03_reliability.ba_panels -> draw_bland_altman                      fig:results-medis-ba
    dominance_scatter_clean  s03_reliability.plot_dominance                                      fig:results-known-groups (left)
    hypertension_curvature_* s03_reliability.plot_hypertension                                   fig:results-known-groups (right), app
    severity                 s07_secondary_plaque.draw_severity                                  fig:results-severity
    cross_sectional_severity s07_secondary_plaque.draw_severity (two designs)                    fig:results-cross-severity
    cross_sectional          s06_association_prediction.draw_forest (two series)                 fig:results-cross
    segment_grades_plaque_free  data_chapter.draw_grade_bars (the segment Sankey was left out, user 2026-12-10)  (not in the thesis since 2026-12-19)
    segment_grades_all_plaque_free  data_chapter.draw_grade_bars_all (all 17 segments, 2026-12-19)  fig:results-location
The 3D extremes figure (fig:results-fpca-extremes, s05 extremes) needs real lumens and is not mocked.
Writes <name>.pdf and .png to figures/mock/; the Results text shows them in a blue frame (\\resultfigure) until the
real file is copied from the server.
2026-12-10 (user: "fix all of them and show me the mock version"): the numbers agree across the figures (any plaque:
14 participants, 56 segments), the labels of the server functions are used.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "CGPS_data" / "thesis_final"))
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "setup"))
import data_chapter  # noqa: E402
import s03_reliability as s03  # noqa: E402
import s06_association_prediction as s06  # noqa: E402
import s07_secondary_plaque as s07  # noqa: E402

OUT = Path(__file__).resolve().parent / "mock"
rng = np.random.default_rng(2026)


def est(or_, lo, hi):
    """(log OR, SE) from an OR and its 95% CI."""
    return np.log(or_), (np.log(hi) - np.log(lo)) / 3.92


# ---------------------------------------------------------------- main result (tab:results-association values)
# Any plaque (minimal or worse) is the outcome, so the counts are those of the flow figure and the grade bars: 14
# participants with plaque in the pLAD or pLCx, 56 of the nine segments (2026-12-10: the severity and cross-sectional
# mocks below now agree with these).
BIF, CURV = "Bifurcation model", "Curvature model"
ANGLE, ASYM = "Bifurcation angle", "LAD/LCx asymmetry $|a|$"
MAIN = {
    BIF: ("796 participants, 14 with plaque", 0.082, [(ANGLE, (1.15, 0.68, 1.93)), (ASYM, (1.60, 1.07, 2.38))]),
    CURV: ("7,660 segments, 56 with plaque", 0.025, [("Curvature", (0.68, 0.47, 0.98))]),
    "Profile model, proximal LAD": ("601 participants, 12 with plaque", 0.71, []),
    "Profile model, mid LAD": ("782 participants, 12 with plaque", 0.38, []),
}


def forest_main():
    rows = [(m, t, "Longitudinal", *est(*v)) for m, (_, _, terms) in MAIN.items() for t, v in terms]
    heads = {m: (note, p) for m, (note, p, _) in MAIN.items()}  # score ORs only in profile_components (s06 forest_rows)
    return s06.draw_forest(rows, heads, OUT / "association_forest")


# ---------------------------------------------------------------- cross-sectional (tab:results-cross values)
CROSS = {"Longitudinal": {(BIF, ANGLE): (1.15, 0.68, 1.93), (BIF, ASYM): (1.60, 1.07, 2.38),
                          (CURV, "Curvature"): (0.68, 0.47, 0.98)},
         "Cross-sectional": {(BIF, ANGLE): (1.02, 0.90, 1.16), (BIF, ASYM): (1.24, 1.09, 1.41),
                             (CURV, "Curvature"): (1.03, 0.95, 1.11)}}
CROSS_HEADS = {BIF: {"Longitudinal": ("796 participants, 14 with plaque", 0.082),
                     "Cross-sectional": ("1,540 participants, 390 with plaque", 0.004)},
               CURV: {"Longitudinal": ("7,660 segments, 56 with plaque", 0.025),
                      "Cross-sectional": ("13,200 segments, 1,150 with plaque", 0.47)}}


def forest_cross():
    rows = [(m, t, w, *est(*v)) for w, d in CROSS.items() for (m, t), v in d.items()]
    return s06.draw_forest(rows, CROSS_HEADS, OUT / "cross_sectional")


# ---------------------------------------------------------------- severity (tab:results-severity values)
# cut points minimal, mild, moderate or worse, then the proportional odds OR; the first cut point is the main outcome,
# so its OR is the main one
SEVERITY = {ANGLE: [(1.15, 0.68, 1.93), (1.22, 0.62, 2.40), (1.30, 0.50, 3.38), (1.18, 0.72, 1.93)],
            ASYM: [(1.60, 1.07, 2.38), (1.75, 1.05, 2.92), (1.90, 0.95, 3.80), (1.65, 1.12, 2.43)],
            "Curvature": [(0.68, 0.47, 0.98), (0.62, 0.40, 0.96), (0.55, 0.30, 1.01), (0.66, 0.47, 0.93)]}


# participants (bifurcation) and segments (curvature) at or above each cut point, from the grade bars (nine segments:
# 56 any, 38 mild or worse, 11 moderate or worse); counts under 5 hidden as on the server; cross-sectional made up
SEVERITY_N = {"Bifurcation": {1: 14, 2: 8, 3: "<5"}, "Curvature": {1: 56, 2: 38, 3: 11}}
SEVERITY_N_CROSS = {"Bifurcation": {1: 390, 2: 150, 3: 40}, "Curvature": {1: 1150, 2: 420, 3: 110}}


def severity():
    rows = [("", t, k, *est(*v)) for t, vs in SEVERITY.items() for k, v in zip((1, 2, 3, "PO"), vs)]
    return s07.draw_severity(rows, OUT / "severity", None, {("", m): n for m, n in SEVERITY_N.items()})


# cross-sectional severity (2026-12-10, user: the partial proportional odds model of the cross-sectional design beside the
# longitudinal one); cut points 1-3 of the baseline grade, made up
SEVERITY_CROSS = {ANGLE: [(1.01, 0.88, 1.16), (1.03, 0.87, 1.22), (1.05, 0.80, 1.38)],
                  ASYM: [(1.20, 1.05, 1.37), (1.26, 1.07, 1.48), (1.31, 1.02, 1.68)],
                  "Curvature": [(1.03, 0.95, 1.11), (1.04, 0.94, 1.15), (1.06, 0.90, 1.25)]}


def severity_cross():
    rows = [("Longitudinal", t, k, *est(*v)) for t, vs in SEVERITY.items() for k, v in zip((1, 2, 3), vs)]
    rows += [("Cross-sectional", t, k, *est(*v)) for t, vs in SEVERITY_CROSS.items() for k, v in zip((1, 2, 3), vs)]
    events = {("Longitudinal", m): n for m, n in SEVERITY_N.items()}
    events |= {("Cross-sectional", m): n for m, n in SEVERITY_N_CROSS.items()}
    return s07.draw_severity(rows, OUT / "cross_sectional_severity", None, events)


# ---------------------------------------------------------------- curvature profile models
def profile_rows():
    """Made-up FPCA results of the pLAD and mLAD: smooth mean, three orthonormal components, the reported FVE."""
    t = np.linspace(0, 1, 50)
    rows = {}
    # the \mock odds ratios and 95% CI of Results sec:results-fpca-plaque
    ors = {"Proximal LAD": ((0.72, 0.34, 1.52), (0.90, 0.47, 1.71), (0.80, 0.43, 1.47)),
           "Mid LAD": ((0.69, 0.33, 1.43), (0.88, 0.45, 1.74), (0.64, 0.35, 1.18))}
    for lab, fve, shift in (("Proximal LAD", (0.351, 0.210, 0.121), 0.0), ("Mid LAD", (0.294, 0.159, 0.118), 0.3)):
        V = np.array([np.cos(np.pi * t + shift), np.sin(2 * np.pi * t + shift), np.cos(3 * np.pi * t)])
        V = np.linalg.qr(V.T)[0].T * np.sqrt(len(t))  # orthonormal on the grid, scaled as unit-norm functions
        lam = 1.8 * np.array(fve)
        mu = 0.6 * np.sin(1.5 * np.pi * t + shift)
        beta = 0.6 * np.sin(2 * np.pi * t + shift) - 0.2 * (lab == "Mid LAD")
        half = 0.9 + 0.3 * np.cos(np.pi * t)
        rows[lab] = {"mu": mu, "V": V, "lam": lam, "fve": np.array(fve), "beta": beta,
                     "band": (beta - half, beta + half)}
        psi = np.log([o for o, _, _ in ors[lab]])
        se = np.array([np.log(h / l) / (2 * 1.96) for _, l, h in ors[lab]])
        rows[lab] |= {"psi": psi, "se": se, "wald_p": 2 * norm.sf(np.abs(psi / se)),
                      "test": {"Proximal LAD": (1.39, 0.71, 3), "Mid LAD": (3.06, 0.38, 3)}[lab]}
    return rows


# ---------------------------------------------------------------- reliability
def bland_altman():
    arteries = []
    for a, n, bias, sd, mean in (("LAD", 424, 7.1, 6.07, 62), ("CX", 346, 4.9, 5.97, 75), ("RCA", 414, 3.7, 4.39, 55)):
        m = rng.normal(mean, 12, n) / 1e3  # mm^-1, as the server rows; drawn in degrees per mm
        d = rng.normal(bias, sd, n) / 1e3 * (0.6 + 0.8 * (m - m.min()) / np.ptp(m))  # larger where more curved
        arteries.append(pd.DataFrame({"artery": a, "T_shared_tracer": m + d / 2, "T_shared_medis": m - d / 2}))
    A = pd.concat(arteries, ignore_index=True)
    m, d = rng.normal(69, 28, 344).clip(20, 170), rng.normal(1.1, 10.1, 344)
    P = pd.DataFrame({"theta_tracer": m + d / 2, "theta_medis": m - d / 2, "asym_tracer": np.nan, "asym_medis": np.nan})
    m, d = rng.normal(0.05, 0.2, 39), rng.normal(0.021, 0.048, 39)
    P.loc[:38, "asym_tracer"], P.loc[:38, "asym_medis"] = m + d / 2, m - d / 2
    return s03.draw_bland_altman(s03.ba_panels(A, P), OUT / "bland_altman")


def dominance():
    R = pd.concat([pd.DataFrame({"group": g, "asym": rng.normal(mu, 0.2, n)})
                   for g, n, mu in (("right", 730, -0.09), ("co-dominant", 74, 0.0), ("left", 76, 0.09))],
                  ignore_index=True)
    return s03.plot_dominance(R, OUT / "dominance_scatter_clean", boot=200)


def hypertension():
    R = []
    for g, n, shift in (("normotensive", 91, -0.45), ("hypertension", 312, 0.15)):
        R.append(pd.DataFrame({"group": g, "scan_age": rng.normal(60, 8, n), "male": rng.integers(0, 2, n),
                               "clin_bsa": rng.normal(1.9, 0.2, n),
                               **{a: rng.normal(0.065 + 0.01 * shift, 0.015, n) for a in s03.ARTERIES}}))
    R = pd.concat(R, ignore_index=True)
    z = sum((R[a] - R[a].mean()) / R[a].std() for a in s03.ARTERIES) / 3
    R["avg"] = z + np.where(R["group"] == "hypertension", 0.3, -0.6)
    return s03.plot_hypertension(R, OUT)


# ---------------------------------------------------------------- where plaque developed
def grade_bars():
    by = {"plad": 14, "mlad": 12, "dlad": 12, "pcx": 2, "mcx": 1, "dcx": 3, "prca": 2, "mrca": 6, "drca": 4}
    n = {"plaque": sum(by.values()) + 20, "by segment": by, "other": 20,
         "by segment grade": {sg: {"Minimal": k - k // 2 - k // 4, "Mild": k // 2, "Moderate or worse": k // 4}
                              for sg, k in by.items()},
         "other grade": {"Minimal": 12, "Mild": 6, "Moderate or worse": 2}}
    return data_chapter.draw_grade_bars(n, OUT / "segment_grades_plaque_free")


def grade_bars_all():
    """The 17-segment version (2026-12-19, user: replaces the nine + other segments chart in fig:results-location)."""
    by = {"plad": 14, "mlad": 12, "dlad": 12, "pcx": 2, "mcx": 1, "dcx": 3, "prca": 2, "mrca": 6, "drca": 4}
    other = dict(zip(data_chapter.OTHER_SEGS, (2, 6, 3, 1, 4, 2, 1, 1)))
    split = lambda k: {"Minimal": k - k // 2 - k // 4, "Mild": k // 2, "Moderate or worse": k // 4}  # noqa: E731
    n = {"by segment grade": {sg: split(k) for sg, k in by.items()},
         "other by segment grade": {sg: split(k) for sg, k in other.items()}}
    return data_chapter.draw_grade_bars_all(n, OUT / "segment_grades_all_plaque_free")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    rows = profile_rows()
    files = (forest_main() + forest_cross() + severity() + severity_cross() + s06.draw_beta(rows, OUT / "profile_beta")
             + s06.draw_modes(rows, OUT / "profile_modes") + s06.draw_components(rows, OUT / "profile_components")
             + bland_altman() + dominance() + hypertension() + grade_bars() + grade_bars_all())
    print("mock figures (made-up values):", ", ".join(f.name for f in files if f.suffix == ".pdf"))
