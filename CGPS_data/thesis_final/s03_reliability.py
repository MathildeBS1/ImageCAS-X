"""Reliability of the Geometric Features (sec:method-validity): comparison with Medis and known groups.

    python CGPS_data/thesis_final/s03_reliability.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/s03_reliability.py --check               # every check of this section, no data

Commands (each was a script of its own until 2026-12-06; its docstring is DOC_<COMMAND> below):
  medis                  Agreement of the geometric features between the in-house tracer and Medis (sec:method-medis-agreement).
  curvature_view         Overlay the tracer and Medis centerlines of the compared artery for the --n artery pairs whose curvature over the
  bifurcation_view       Draw the LM bifurcation of the tracer and of Medis side by side for the --n participants whose angles
  asymmetry_view         Draw the lumen cross-sections behind the daughter asymmetry, tracer and Medis side by side, for the --n
  medis_figures          One appendix figure per feature: the largest difference (a) above the closest agreement (b), so three files
  hypertension           Known-groups check of the curvature: is the tracer curvature higher with long-standing hypertension?
  dominance              Known-groups check of the daughter asymmetry: does a = ln(D_LCx / D_LAD) differ by coronary dominance as anatomy

Shared functions are in helpers.py.
"""


import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))  # figure_colours
from figure_colours import GRID, INK, INK2, MUTED, PALETTE, SERIES  # noqa: E402  (the thesis colour scheme)
import helpers  # noqa: E402
from helpers import (angle_with_reason, artery_curvature, artery_direction, CHORD, contour_diameter, curvature_profile,
    DEPTHS, merge, point_at_depth, section, SECTION_DEPTHS, segment_mean, surface, tree_asymmetry)  # noqa: E402


# ====================================================================================================
# medis: was CGPS_data/thesis_final/medis_compare.py
# ====================================================================================================

DOC_MEDIS = """Agreement of the geometric features between the in-house tracer and Medis (sec:method-medis-agreement).

    python CGPS_data/thesis_final/s03_reliability.py medis [--limit N] [--boot 2000] [--out MD] [--rows DIR]
    python CGPS_data/thesis_final/s03_reliability.py medis --check   # synthetic shapes, needs no data

Baseline only, every Medis tree, each paired with the participant's BL CoronaryExplorer tree (helpers.TRACER_DIR,
Kit's centerlines). 2026-12-16 (user: "assume that all medis contains plaque and use all trees available"): no
visual-analysis sheet is read. Until then the participants without plaque in the BL sheet were left out
(2026-11-29: the one plaque-free participant of the old sheets); on the 2,103-row sheets of 2026-12-07 that also
dropped the about 196 Medis participants no longer in the sheets, leaving 403 of 600. Tracer and Medis points are
both in LPS mm (tracer_probe.md), so no mapping is applied.

The rule (2026-11-19, replaces the comparison over the stretch both centerlines cover, 2026-11-18): every tracer
value is the value the plaque-free cohort gets. tree_features computes it with the cohort's own functions from the
tracer tree and the tracer's own lumen surface alone; no start, end, stretch, cut or check on the tracer side comes
from Medis. The same functions run unchanged on the Medis tree and the Medis lumen meshes. Until 2026-11-19 the
curvature was averaged over the stretch both centerlines cover (ends projected onto Medis), and pairs whose two
traces were more than MAX_OFFSET mm apart were left out of the main rows. Neither can be done without Medis, so the
limits described traces the cohort cannot pick out, over stretches the cohort does not use.

A pair is compared when both trees give a value. For curvature the Medis artery must also be full
(helpers.full_artery, 2026-11-19, set after curvature_view.png showed 14-27 mm Medis fragments compared with
whole tracer arteries, before the outcome was linked): along its path, the first label of the artery is its
proximal segment, the last its distal segment, and all its segments occur. It must also be at least as long as the
shortest tracer artery of the same kind with a curvature value in the run (reference_rows; the tracer sets the
minimum, decided 2026-11-19 with the user). This is a rule
on the reference only: a Medis artery that is not full is no reference for a whole-artery average, and the tracer
side is unchanged. A missing Medis value (an artery missing in the Medis tree, Medis
lumen that reaches none of the cuts) only means there is no reference there. A missing tracer value where Medis has one is
the tracer's own missingness, as in the cohort, and is reported next to the limits.

Features, each tree on its own (tree_features):
  curvature   per artery (LAD with LAD, LCx with LCx, RCA with RCA): the profile of the cohort feature
              (helpers.artery_curvature, Menger, CHORD mm) on the tree's own artery, averaged over the
              whole artery, from its start to its end in helpers.split (the three segments together; the
              tracer from its own ostia, helpers.tracer_ostia). Each tree keeps its own start and end, so a
              difference in where the two traces stop is part of the difference.
  angle       helpers.angle_with_reason.
  asymmetry   helpers.tree_asymmetry on the tree's own lumen surface: the tracer's
              lumen_surface_ostium_pruned.vtk (helpers.tracer_lumen) and the participant's BL Medis lumen meshes
              of the left tree, merged. Medis contoured almost only diseased segments, so every participant compared
              has plaque at the bifurcation.
A feature whose computation raises is missing with the reason error:<type> (guarded); the others are kept.

Same-vessel check, a condition of the main rows (2026-11-19, with the user: compare the same centerline, but
without cutting the features to the stretch both cover; before, the check was only descriptive, since the cohort
cannot apply it). The pairs that fail it are kept in one sensitivity row per feature, which is the closer estimate
of the error in the cohort, where every trace is used. Per artery, the stretch both centerlines cover (each line's ends projected onto the other at the closest point,
from the later start to the earlier end, at least MIN_SHARED mm), both stretches resampled every DENSE mm, the 90th
percentile of the distances from each to the other, the larger of the two, at most MAX_OFFSET mm (artery_offset).
For the angle and the asymmetry also near_o on the LAD and the LCx: the same distance from each tree's first
DEPTHS[-1] mm of the daughter from its own O to the other tree's left main and whole daughter. o_dist, the distance
between the two bifurcation points O, is reported. Curvature needs the artery to pass; the angle and the
asymmetry need the LAD and the LCx to pass and to pass near_o (aligned). The check only selects pairs: every
feature value is still the whole-artery value of each tree on its own.
Curvature over the shared stretch (shared_curvature): T_shared_tracer and T_shared_medis, each tree's curvature
profile averaged over only the stretch both lines cover, less CHORD mm at each end. Since 2026-11-25 (user) this is
the curvature comparison the thesis reports: the first curvature table, the first reliability rows and
bland_altman_curvature.png. The whole-artery rows follow it in the report, for comparison: their difference also
holds the stretches only one line covers. The Bland-Altman figures use the pairs of the main rows (main_rows).

Agreement per feature: difference tracer - Medis in the feature's own unit, bias, SD of the differences, 95% limits
of agreement (bias +- 1.96 SD) and 95% intervals from a bootstrap over participants. Reliability per feature, on the
same pairs: mean and SD of each method, SD of the differences, consistency ICC(C,1) and absolute agreement ICC(A,1) (McGraw
and Wong 1996), with bootstrap intervals over participants; for the asymmetry also abs(a), the model feature.

Writes medis_compare.md in results/ (aggregates only: counts 1-4 hidden, statistics only from MIN_CELL
pairs) and, in --rows (server only, contains study ids), the per-pair CSVs and Bland-Altman plots.
"""


MAX_OFFSET = 2.0


MIN_SHARED = 10.0


DENSE = 0.25


O_FAR = 5.0


ARTERIES = ("LAD", "CX", "RCA")


RIGHT = {"prca", "mrca", "drca", "rca", "pda", "pla"}


NAME = {"LAD": "LAD", "CX": "LCx", "RCA": "RCA"}


NAN_ASYM = {"asym": np.nan, "D_LAD": np.nan, "D_CX": np.nan}


# ---------------------------------------------------------------- features: one tree, nothing from the other

def guarded(fn, *args):
    """(fn(*args), None), or (None, "error:<type>") when it raises: counted in the report, not a stopped run."""
    try:
        return fn(*args), None
    except Exception as ex:  # noqa: BLE001 - counted
        return None, f"error:{type(ex).__name__}"


def tree_features(tree, roots=None, surf=None):
    """Every feature of one tree from the cohort's functions, on this tree and its own lumen surface alone:
    {"arteries": split_trunks.split, "T": {artery: 1/mm}, "theta", "reason_theta", "asym": {...}}.
    roots: the tree's own ostia (tracer_io.tracer_ostia), None for Medis. surf: a callable that loads the tree's
    lumen surface (V, F), None when the tree has none. Raises only when the tree cannot be divided."""
    from helpers import graph, split

    info = {}
    arts = split(*graph(tree), info=info, roots=roots)
    T, err = guarded(lambda: {a: artery_curvature(Y, s, (0.0, end), CHORD)[0]
                              for a, (_, _, end, _, Y, s) in arts.items()})
    out = {"arteries": arts, "info": info, "T": T or {}, "T_reason": err or "ok"}
    res, err = guarded(angle_with_reason, tree, arts)
    out["theta"], out["reason_theta"] = res or (np.nan, err)
    if surf is None:
        out["asym"] = NAN_ASYM | {"reason": "no lumen surface"}
    else:
        res, err = guarded(lambda: tree_asymmetry(tree, surf(), roots, arts))
        out["asym"] = res or NAN_ASYM | {"reason": err}
    return out


# ---------------------------------------------------------------- same-vessel check (descriptive)

def arc(Y):
    return np.r_[0, np.cumsum(np.linalg.norm(np.diff(Y, axis=0), axis=1))]


def stretch(Y, s, lo, hi, step=DENSE):
    """The part of the polyline (Y, s) from arc length lo to hi, resampled linearly every step mm (ends kept)."""
    q = np.r_[np.arange(lo, hi, step), hi]
    return np.column_stack([np.interp(q, s, Y[:, k]) for k in range(Y.shape[1])])


def p90(A, B, nearest):
    """(90th percentile, median) of the distances from each point of A to the nearest point of B (resampled lines)."""
    d = np.ravel(nearest(A, B)[0])
    return float(np.percentile(d, 90)), float(np.median(d))


def project(Y, s, q):
    """Arc length along the polyline (Y, s) of its point closest to q (on the line pieces, not only the points)."""
    A, AB = Y[:-1], np.diff(Y, axis=0)
    L2 = (AB ** 2).sum(1)
    t = np.clip(((q - A) * AB).sum(1) / np.where(L2 > 0, L2, 1), 0, 1)
    k = int(np.argmin(((A + t[:, None] * AB - q) ** 2).sum(1)))
    return float(s[k] + t[k] * (s[k + 1] - s[k]))


def shared_stretch(Ya, sa, Yb, sb):
    """(lo, hi) in arc length on line a and on line b of the stretch both lines cover: each line's first and
    last point projected onto the other, from the later start to the earlier end."""
    a = (max(sa[0], project(Ya, sa, Yb[0])), min(sa[-1], project(Ya, sa, Yb[-1])))
    b = (max(sb[0], project(Yb, sb, Ya[0])), min(sb[-1], project(Yb, sb, Ya[-1])))
    return a, b


def artery_offset(Yt, st, Ym, sm, nearest):
    """Same-vessel check of one artery, tracer (Yt, st) against Medis (Ym, sm): the larger 90th percentile of the
    distances between the two shared stretches, with the reason. Changes no feature value."""
    (t0, t1), (m0, m1) = shared_stretch(Yt, st, Ym, sm)
    row = {"shared_tracer": t1 - t0, "shared_medis": m1 - m0}
    if min(t1 - t0, m1 - m0) < MIN_SHARED:
        return row | {"reason": f"shared stretch < {MIN_SHARED:g} mm"}
    A, B = stretch(Yt, st, t0, t1), stretch(Ym, sm, m0, m1)
    (p_t, med_t), (p_m, _) = p90(A, B, nearest), p90(B, A, nearest)
    off = max(p_t, p_m)
    return row | {"offset": off, "offset_median": med_t, "reason": "ok" if off <= MAX_OFFSET else f"offset > {MAX_OFFSET:g} mm"}


def shared_curvature(Yt, st, Ym, sm):
    """Average curvature of the tracer (Yt, st) and of Medis (Ym, sm) over only the stretch both cover (descriptive;
    the compared values stay the whole-artery averages). The profile is the cohort's (curvature_profile on each
    whole artery); the average is taken over the shared stretch less CHORD mm at each end on both lines, since a
    profile has no values within CHORD of its own line's ends, and only when at least MIN_SHARED mm remain."""
    (t0, t1), (m0, m1) = shared_stretch(Yt, st, Ym, sm)
    if min(t1 - t0, m1 - m0) - 2 * CHORD < MIN_SHARED:
        return {"T_shared_tracer": np.nan, "T_shared_medis": np.nan}
    return {"T_shared_tracer": segment_mean(*curvature_profile(Yt, CHORD, st), t0 + CHORD, t1 - CHORD),
            "T_shared_medis": segment_mean(*curvature_profile(Ym, CHORD, sm), m0 + CHORD, m1 - CHORD)}


def near_o(Yt, st, Ym, sm, lm_t, lm_m, nearest, depth=DEPTHS[-1]):
    """Same-vessel check of one daughter at the bifurcation: the larger 90th percentile of the distances from each
    tree's first depth mm from its own O to the other tree's left main (lm_t, lm_m: ostium to O) and whole
    daughter. The left main is in the reference so that O placed further along the same vessel in one tree does
    not fail the check; nan when either daughter is shorter than depth."""
    if min(st[-1] - st[0], sm[-1] - sm[0]) < depth:
        return np.nan
    whole = lambda Y: stretch(Y, arc(Y), 0, arc(Y)[-1]) if len(Y) > 1 else Y  # noqa: E731
    ref_t, ref_m = np.r_[whole(lm_t), whole(Yt)], np.r_[whole(lm_m), whole(Ym)]
    return max(p90(stretch(Yt, st, st[0], st[0] + depth), ref_m, nearest)[0],
               p90(stretch(Ym, sm, sm[0], sm[0] + depth), ref_t, nearest)[0])


def medis_lumen_files(medis=None):
    """{id: [the participant's BL Medis lumen files of the left tree]} (split_check.contour_files)."""
    from helpers import contour_files

    out = {}
    for (i, seg), fs in contour_files(medis or Path(helpers.ROOT) / helpers.MEDIS_DIR).items():
        if "lumen" in fs and seg not in RIGHT:
            out.setdefault(i, []).append(fs["lumen"])
    return out


# ---------------------------------------------------------------- agreement

def agreement(diff, pid, boot=2000, seed=0):
    """Bias, SD, limits of agreement and their 95% intervals from a bootstrap over participants."""
    diff, pid = np.asarray(diff, float), np.asarray(pid)
    bias, sd = diff.mean(), diff.std(ddof=1)
    out = {"n": len(diff), "bias": bias, "sd": sd, "loa_lo": bias - 1.96 * sd, "loa_hi": bias + 1.96 * sd}
    groups = [g.to_numpy() for _, g in pd.Series(diff).groupby(pid, sort=False)]
    rng = np.random.default_rng(seed)
    stats = []
    for _ in range(boot):
        d = np.concatenate([groups[k] for k in rng.integers(0, len(groups), len(groups))])
        b, s = d.mean(), d.std(ddof=1)
        stats.append((b, b - 1.96 * s, b + 1.96 * s))
    if boot:
        q = np.percentile(np.array(stats), [2.5, 97.5], axis=0)
        out |= {"bias_ci": q[:, 0], "lo_ci": q[:, 1], "hi_ci": q[:, 2]}
    return out


def icc(x, y):
    """(consistency, absolute agreement) ICC of two methods measuring the same n subjects: ICC(C,1) and ICC(A,1)
    of McGraw and Wong 1996, from the two-way ANOVA mean squares (rows = pairs, columns = tracer, Medis)."""
    X = np.c_[x, y]
    n, k = X.shape
    g, r, c = X.mean(), X.mean(axis=1), X.mean(axis=0)
    msr = k * ((r - g) ** 2).sum() / (n - 1)
    msc = n * ((c - g) ** 2).sum() / (k - 1)
    mse = ((X - r[:, None] - c[None] + g) ** 2).sum() / ((n - 1) * (k - 1))
    return (msr - mse) / (msr + (k - 1) * mse), (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n)


def reliability(x, y, pid, boot=2000, seed=0):
    """Mean and SD of each method, SD of the differences and both ICCs, with 95% intervals from a bootstrap over
    participants (all pairs of a participant together, as in agreement)."""
    x, y, pid = np.asarray(x, float), np.asarray(y, float), np.asarray(pid)
    out = {"n": len(x), "mean_t": x.mean(), "mean_m": y.mean(), "sd_t": x.std(ddof=1), "sd_m": y.std(ddof=1),
           "sd_d": (x - y).std(ddof=1)}
    out["icc_c"], out["icc_a"] = icc(x, y)
    idx = [g.to_numpy() for _, g in pd.Series(np.arange(len(x))).groupby(pid, sort=False)]
    rng = np.random.default_rng(seed)
    stats = []
    for _ in range(boot):
        k = np.concatenate([idx[j] for j in rng.integers(0, len(idx), len(idx))])
        stats.append(icc(x[k], y[k]))
    if boot:
        q = np.percentile(np.array(stats), [2.5, 97.5], axis=0)
        out |= {"icc_c_ci": q[:, 0], "icc_a_ci": q[:, 1]}
    return out


# ---------------------------------------------------------------- data run (server)

def run_medis(limit=None, src=None, lumen=None, medis=None):
    from helpers import full_artery, graph, left_main

    src, lumen = src or helpers.TRACER_DIR, lumen or helpers.LUMEN_DIR
    med_lumen = medis_lumen_files(medis)
    trees = {helpers.id_from_name(p.name): p for p in helpers.MEDIS_TREES.rglob("*.vtk")}
    helpers.read_label_codes((f, f) for f in trees.values())
    have = helpers.tracer_ids(src)
    flow, A, P = Counter(), [], []
    flow["Medis trees"] = len(trees)
    ids = sorted(trees, key=int)[:limit]
    for pid in ids:
        if pid not in have:
            flow["no tracer pair"] += 1
            continue
        flow["with a tracer pair"] += 1
        f_lumen = Path(helpers.tracer_lumen(pid, lumen))
        try:
            med_tree, trc_tree = helpers.tree_points(trees[pid]), helpers.tracer_tree(pid, src)
            roots = helpers.tracer_ostia(pid, src)
            trc = tree_features(trc_tree, roots, (lambda: surface(f_lumen)) if f_lumen.exists() else None)
            med = tree_features(med_tree, None, (lambda: merge([surface(f) for f in med_lumen[pid]]))
                                if pid in med_lumen else None)
        except Exception:  # noqa: BLE001 - counted
            flow["tree not divided"] += 1
            continue
        flow["both trees divided"] += 1

        ta, ma = trc["arteries"], med["arteries"]
        same = set()
        for a in ARTERIES:
            row = {"id": pid, "artery": a, "T_tracer": trc["T"].get(a, np.nan), "T_medis": med["T"].get(a, np.nan)}
            row["medis_full"], row["medis_full_reason"] = (
                full_artery(a, med["info"][a]["path_labels"]) if a in ma else (False, "missing in Medis"))
            row["L_tracer"] = float(ta[a][5][-1]) if a in ta else np.nan  # artery length (mm), from its own start
            row["L_medis"] = float(ma[a][5][-1]) if a in ma else np.nan
            if a in ta and a in ma:
                res, err = guarded(artery_offset, *ta[a][4:], *ma[a][4:], helpers.nearest)
                row |= res or {"reason": err}
                res, _ = guarded(shared_curvature, *ta[a][4:], *ma[a][4:])
                row |= res or {"T_shared_tracer": np.nan, "T_shared_medis": np.nan}
            else:
                row["reason"] = "missing in " + " and ".join(n for n, t in (("Medis", ma), ("tracer", ta)) if a not in t)
            A.append(row)
            same |= {a} if row["reason"] == "ok" else set()

        row = {"id": pid, "theta_tracer": trc["theta"], "reason_tracer": trc["reason_theta"],
               "theta_medis": med["theta"], "reason_medis": med["reason_theta"], "aligned_whole": {"LAD", "CX"} <= same}
        if row["aligned_whole"]:  # near_o is checked only then
            lms, err = guarded(lambda: (left_main(*graph(trc_tree), roots), left_main(*graph(med_tree))))
            for a in ("LAD", "CX"):
                res, err_a = (None, err) if err else guarded(near_o, *ta[a][4:], *ma[a][4:], *lms, helpers.nearest)
                row[f"near_o_{a}"], row[f"near_o_reason_{a}"] = (np.nan, err_a) if err_a else (res, "ok")
        row["o_dist"] = float(np.linalg.norm(ta["LAD"][4][0] - ma["LAD"][4][0])) if "LAD" in ta and "LAD" in ma else np.nan
        row["aligned"] = row["aligned_whole"] and all(row[f"near_o_{a}"] <= MAX_OFFSET for a in ("LAD", "CX"))
        for name, f in (("tracer", trc), ("medis", med)):
            row |= {f"{k}_{name}": v for k, v in f["asym"].items() if k != "reason"}
            row[f"asym_reason_{name}"] = f["asym"]["reason"]
        rm, rt = row["asym_reason_medis"], row["asym_reason_tracer"]
        row["asym_reason"] = "ok" if rm == rt == "ok" else f"Medis: {rm}" if rm != "ok" else f"tracer: {rt}"
        P.append(row)
    return flow, pd.DataFrame(A), pd.DataFrame(P)


# ---------------------------------------------------------------- report

def fmt(x, nd=3):
    return "-" if x is None or not np.isfinite(x) else f"{x:.{nd}g}"


def stat_row(label, diff, pid, boot, unit):
    from helpers import MIN_CELL, count

    ok = np.isfinite(diff)
    if ok.sum() < MIN_CELL:
        return f"| {label} | {count(ok.sum())} | | | | | |"
    g = agreement(diff[ok], pid[ok], boot)
    ci = (lambda k: f" ({fmt(g[k][0])} to {fmt(g[k][1])})") if boot else (lambda _: "")
    return (f"| {label} | {g['n']} | {fmt(g['bias'])}{ci('bias_ci')} | {fmt(g['sd'])} | "
            f"{fmt(g['loa_lo'])}{ci('lo_ci')} | {fmt(g['loa_hi'])}{ci('hi_ci')} | {unit} |")


def reference_rows(A):
    """(rows whose Medis artery is a reference for curvature, {artery: minimum length in mm}). A reference is full
    (split_trunks.full_artery) and at least as long as the shortest tracer artery of the same kind that has a
    curvature value in A (decided 2026-11-19 with the user: the tracer sets the minimum length Medis must reach).
    Rules on the Medis side only; the tracer values are those of the cohort."""
    if not len(A) or "medis_full" not in A:
        return A.iloc[:0], {}
    min_len = {a: float(A.loc[(A["artery"] == a) & A["T_tracer"].notna(), "L_tracer"].min()) for a in ARTERIES}
    keep = A["medis_full"].astype(bool) & (A["L_medis"] >= A["artery"].map(min_len))
    return A[keep], min_len


def shared_pairs(S):
    """The rows of S that also have a shared-stretch curvature on both lines."""
    if not len(S) or "T_shared_tracer" not in S:
        return S.iloc[:0]
    return S[S["T_shared_tracer"].notna() & S["T_shared_medis"].notna()]


def main_rows(A, P):
    """The pairs of the main rows: curvature where the Medis artery is a reference (reference_rows) and the artery
    passes the same-vessel check; the angle and asymmetry where the participant is aligned."""
    F = reference_rows(A)[0]
    return F[F["reason"] == "ok"] if len(F) else F, P[P["aligned"].astype(bool)] if len(P) else P


def coverage(t, m):
    """Pairs with a Medis value, and how many of them also have a tracer value: the tracer's own missingness
    where there is a reference."""
    from helpers import count

    t, m = np.isfinite(np.asarray(t, float)), np.isfinite(np.asarray(m, float))
    n, both = int(m.sum()), int((t & m).sum())
    return f"{count(n)} | {count(both)} ({100 * both / n:.0f}%)" if n else "0 | -"


def report_medis(flow, A, P, boot):
    from helpers import MIN_CELL, QUARTILE_MIN, TAIL_MIN, count

    def med(x):
        x = np.asarray(x, float)
        x = x[np.isfinite(x)]
        return np.median(x) if len(x) >= QUARTILE_MIN else None

    def both(d, col):
        return d[np.isfinite(d[f"{col}_tracer"].astype(float)) & np.isfinite(d[f"{col}_medis"].astype(float))]

    def diff(d, col):
        return d[f"{col}_tracer"].to_numpy(float) - d[f"{col}_medis"].to_numpy(float)

    head = ("| | pairs | bias (95% CI) | SD of differences | lower limit (95% CI) | upper limit (95% CI) | unit |\n"
            "|---|---|---|---|---|---|---|")
    L = ["# Tracer against Medis: agreement of the geometric features (medis_compare.py)\n",
         (f"Baseline. Differences are tracer - Medis. Every value is computed on its own tree by the cohort's "
          f"functions (tree_features), so the tracer values are those the plaque-free cohort gets; nothing on the "
          f"tracer side comes from Medis. A pair is compared when both trees give a value. Limits of agreement = "
          f"bias +- 1.96 SD; 95% intervals from {boot} bootstrap samples of participants. Counts 1-4 shown as <5; "
          f"statistics only from 5 pairs.\n"),
         "## Flow\n", "| step | participants |", "|---|---|"]
    L += [f"| {k} | {count(v)} |" for k, v in flow.items()]

    F, min_len = reference_rows(A)
    L += ["\n## Curvature per artery (average over the stretch both centerlines cover)\n",
          ("Compared only where the Medis artery is full (split_trunks.full_artery, 2026-11-19): along its path the "
           "first label of the artery is its proximal segment, the last its distal segment, and the proximal, mid and "
           "distal segments all occur. It must also be at least as long as the shortest tracer artery of the same kind "
           "with a curvature value in this run (reference_rows): "
           + ", ".join(f"{NAME[a]} {fmt(min_len.get(a), 3)} mm" for a in ARTERIES)
           + ". Rules on the reference only; the tracer side is unchanged.\n"),
          "| artery | Medis artery | reference (full, long enough) | left out, by reason |", "|---|---|---|---|"]
    if len(A):
        for a in ARTERIES:
            d = A[(A["artery"] == a) & A["T_medis"].notna()]
            nf = d[~d["medis_full"].astype(bool)]["medis_full_reason"].value_counts()
            short = int((d["medis_full"].astype(bool) & ~d["id"].isin(F[F["artery"] == a]["id"])).sum())
            L.append(f"| {NAME[a]} | {count(len(d))} | {count(int(d['medis_full'].astype(bool).sum()) - short)} | "
                     + "; ".join([f"{r} {count(n)}" for r, n in nf.items()]
                                 + ([f"full but shorter than the shortest tracer {NAME[a]} {count(short)}"] if short else []))
                     + " |")
        L += ["", "| artery | full Medis artery with a value | tracer value too (share) |", "|---|---|---|"]
        for a in ARTERIES:
            d = F[F["artery"] == a]
            L.append(f"| {NAME[a]} | {coverage(d['T_tracer'], d['T_medis'])} |")
        B = both(F, "T")
        S = B[B["reason"] == "ok"]  # same vessel
        SS = shared_pairs(S)
        L += [f"\nThe reported comparison (2026-11-25, user): each tree's curvature averaged over the stretch both lines "
              f"cover, less {CHORD:g} mm at each end, at least {MIN_SHARED:g} mm (shared_curvature).\n", head]
        for a in ARTERIES:
            d = SS[SS["artery"] == a]
            L.append(stat_row(f"{NAME[a]}, shared stretch", diff(d, "T_shared"), d["id"].to_numpy(), boot, "1/mm"))
        L.append(stat_row("all arteries, shared stretch", diff(SS, "T_shared"), SS["id"].to_numpy(), boot, "1/mm"))
        SB = shared_pairs(B)
        L.append(stat_row("all arteries, shared stretch, also pairs failing the same-vessel check (sensitivity)",
                          diff(SB, "T_shared"), SB["id"].to_numpy(), boot, "1/mm"))
        L += ["\nFor comparison, each tree's whole artery (its own start to its own end, the value the cohort gets). "
              "The last row is on exactly the shared-stretch pairs, so its difference to the shared-stretch row comes "
              "from the stretch alone.\n", head]
        for a in ARTERIES:
            d = S[S["artery"] == a]
            L.append(stat_row(f"{NAME[a]}, whole artery", diff(d, "T"), d["id"].to_numpy(), boot, "1/mm"))
        L.append(stat_row("all arteries, whole artery", diff(S, "T"), S["id"].to_numpy(), boot, "1/mm"))
        L.append(stat_row("all arteries, whole artery, also pairs failing the same-vessel check (sensitivity)",
                          diff(B, "T"), B["id"].to_numpy(), boot, "1/mm"))
        L.append(stat_row("all arteries, whole artery, the shared-stretch pairs", diff(SS, "T"), SS["id"].to_numpy(),
                          boot, "1/mm"))
        L += ["\nCompared pairs: the same-vessel distance (per pair, the larger 90th percentile of the distances "
              "between the two centerlines, both ways) and the stretch both lines cover, in mm and as a share of each "
              f"tree's whole artery. Median (90th percentile over pairs from {TAIL_MIN} pairs).\n",
              "| artery | pairs | same-vessel distance (mm) | shared stretch, tracer (mm) | shared stretch, Medis (mm) | "
              "share of the tracer artery | share of the Medis artery |", "|---|---|---|---|---|---|---|"]

        def spread(x, form="{:.2f}"):
            x = np.asarray(x, float)
            x = x[np.isfinite(x)]
            m = med(x)
            if m is None:
                return "-"
            return form.format(m) + (f" ({form.format(np.percentile(x, 90))})" if len(x) >= TAIL_MIN else "")

        for a, d in [(NAME[a], S[S["artery"] == a]) for a in ARTERIES] + [("all arteries", S)]:
            L.append(f"| {a} | {count(len(d))} | {spread(d['offset'])} | {spread(d['shared_tracer'], '{:.0f}')} | "
                     f"{spread(d['shared_medis'], '{:.0f}')} | {spread(100 * d['shared_tracer'] / d['L_tracer'], '{:.0f}%')} | "
                     f"{spread(100 * d['shared_medis'] / d['L_medis'], '{:.0f}%')} |")

    L += ["\n## Bifurcation angle (bifurcation_angle.angle_with_reason on each tree)\n", head]
    if len(P):
        B = both(P, "theta")
        d = B[B["aligned"].astype(bool)]
        L.append(stat_row("LAD-LCx angle", diff(d, "theta"), d["id"].to_numpy(), boot, "degrees"))
        L.append(stat_row("LAD-LCx angle, also pairs failing the same-vessel check (sensitivity)", diff(B, "theta"),
                          B["id"].to_numpy(), boot, "degrees"))
        L.append(f"\nParticipants with both trees divided {count(len(P))}; Medis angle "
                 f"{coverage(P['theta_tracer'], P['theta_medis']).replace(' | ', ', tracer angle too ')}. "
                 f"Angle missing, by reason (all divided participants):")
        L += ["\n| reason | tracer | Medis |", "|---|---|---|"]
        for r in sorted(set(P["reason_tracer"]) | set(P["reason_medis"])):
            if r != "ok":
                L.append(f"| {r} | {count((P['reason_tracer'] == r).sum())} | {count((P['reason_medis'] == r).sum())} |")
        o = B["o_dist"].to_numpy(float)
        o = o[np.isfinite(o)]
        if len(o) >= MIN_CELL:
            p90_ = np.percentile(o, 90) if len(o) >= TAIL_MIN else None
            L.append(f"\nDistance between the tracer's and Medis' bifurcation point O, angles compared: median "
                     f"{fmt(med(o), 2)} mm, 90th percentile {fmt(p90_, 2)} mm, {count(int((o > O_FAR).sum()))} "
                     f"({100 * (o > O_FAR).mean():.0f}%) above {O_FAR:g} mm.")

    L += ["\n## Daughter asymmetry ln(D_LCx / D_LAD) (daughter_ratio.tree_asymmetry on each tree)\n", head]
    if len(P) and "asym_tracer" in P:
        B = both(P, "asym")
        B = B.assign(absasym_tracer=B["asym_tracer"].abs(), absasym_medis=B["asym_medis"].abs())
        d = B[B["aligned"].astype(bool)]
        for col, label, unit in (("asym", "asymmetry", "ln ratio"), ("absasym", "abs(a), the model feature", "ln ratio"),
                                 ("D_LAD", "LAD diameter", "mm"), ("D_CX", "LCx diameter", "mm")):
            L.append(stat_row(label, diff(d, col), d["id"].to_numpy(), boot, unit))
        L.append(stat_row("asymmetry, also pairs failing the same-vessel check (sensitivity)", diff(B, "asym"),
                          B["id"].to_numpy(), boot, "ln ratio"))
        L.append(f"\nPlane cuts of each tree's own lumen surface at {len(SECTION_DEPTHS)} depths, {SECTION_DEPTHS[0]:g} "
                 f"to {SECTION_DEPTHS[-1]:g} mm from its own O; a daughter's diameter is the median of its cuts that have one, at least {helpers.MIN_CUTS} of them. "
                 f"Medis asymmetry {coverage(P['asym_tracer'], P['asym_medis']).replace(' | ', ', tracer asymmetry too ')}. "
                 f"Asymmetry missing, by reason (all divided participants):")
        L += ["\n| reason | tracer | Medis |", "|---|---|---|"]
        for r in sorted(set(P["asym_reason_tracer"]) | set(P["asym_reason_medis"])):
            if r != "ok":
                L.append(f"| {r} | {count((P['asym_reason_tracer'] == r).sum())} | "
                         f"{count((P['asym_reason_medis'] == r).sum())} |")
        L.append("\nMedis lumen exists only where Medis contoured, almost always diseased segments: every participant "
                 "compared here has plaque at the bifurcation, unlike the plaque-free cohort.")

    if len(A):
        reasons = sorted(A["reason"].unique())
        L += ["\n## Same-vessel check (a condition of the main rows above)\n",
              (f"Per artery: 90th percentile of the distances between the two centerlines over the stretch both cover, "
               f"both ways, at most {MAX_OFFSET:g} mm, the stretch at least {MIN_SHARED:g} mm. Pairs by reason (share "
               f"of the artery's pairs):\n"),
              "| artery | " + " | ".join(reasons) + " |", "|---|" + "---|" * len(reasons)]
        for a in ARTERIES:
            c = A[A["artery"] == a]["reason"].value_counts()
            L.append(f"| {NAME[a]} | " + " | ".join(f"{count(c.get(r, 0))} ({100 * c.get(r, 0) / c.sum():.0f}%)"
                                                    for r in reasons) + " |")
        if "offset" in A:
            ok = A[A["reason"] == "ok"]
            L.append(f"\nSame-vessel pairs, distance (mm), median over pairs of the per-pair median (tracer to Medis) / "
                     f"of the per-pair 90th percentile (both ways), from {QUARTILE_MIN} pairs: "
                     + ", ".join(f"{NAME[a]} {fmt(med(ok[ok['artery'] == a]['offset_median']), 2)} / "
                                 f"{fmt(med(ok[ok['artery'] == a]['offset']), 2)}" for a in ARTERIES))
        if len(P):
            L.append(f"\nAngle and asymmetry: LAD and LCx both same vessel {count(int(P['aligned_whole'].sum()))} "
                     f"({100 * P['aligned_whole'].mean():.0f}%), and within the first {DEPTHS[-1]:g} mm from O (near_o) "
                     f"{count(int(P['aligned'].sum()))} ({100 * P['aligned'].mean():.0f}%) of {count(len(P))}.")

    L += ["\n## Reliability: measurement error against the spread between people\n",
          ("Same pairs as the main agreement rows above. ICC(C,1) (consistency) ignores a constant bias, which does "
           "not change a per-SD odds ratio; ICC(A,1) (absolute agreement) also counts the bias (McGraw and Wong "
           "1996). With no ground truth, Medis is a second error-prone measurement, not the truth; the ICC is the "
           "share of the variance between pairs that the two methods agree on.\n"),
          "| | pairs | mean tracer | mean Medis | SD tracer | SD Medis | SD of differences | ICC(C,1) (95% CI) | "
          "ICC(A,1) (95% CI) | unit |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    sets = []
    S = F[F["reason"] == "ok"] if len(F) else F
    if len(S):
        SS = shared_pairs(S)  # the reported curvature rows first (2026-11-25), the whole artery for comparison
        sets += [(f"curvature over the shared stretch, {NAME[a]}", SS[SS["artery"] == a], "T_shared", "1/mm")
                 for a in ARTERIES]
        sets.append(("curvature over the shared stretch, all arteries", SS, "T_shared", "1/mm"))
        sets += [(f"curvature, whole artery, {NAME[a]}", S[S["artery"] == a], "T", "1/mm") for a in ARTERIES]
        sets.append(("curvature, whole artery, all arteries", S, "T", "1/mm"))
    if len(P):
        sets.append(("LAD-LCx angle", P[P["aligned"].astype(bool)], "theta", "degrees"))
    if len(P) and "asym_tracer" in P:
        Q = P[P["aligned"].astype(bool)]
        Q = Q.assign(absasym_tracer=Q["asym_tracer"].abs(), absasym_medis=Q["asym_medis"].abs())
        sets += [("asymmetry a", Q, "asym", "ln ratio"), ("abs(a), the model feature", Q, "absasym", "ln ratio"),
                 ("LAD diameter", Q, "D_LAD", "mm"), ("LCx diameter", Q, "D_CX", "mm")]
    for label, d, col, unit in sets:
        x, y = d[f"{col}_tracer"].to_numpy(float), d[f"{col}_medis"].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() < MIN_CELL:
            L.append(f"| {label} | {count(ok.sum())} | | | | | | | | {unit} |")
            continue
        g = reliability(x[ok], y[ok], d["id"].to_numpy()[ok], boot)
        ci = (lambda k: f" ({fmt(g[k][0], 2)} to {fmt(g[k][1], 2)})") if boot else (lambda _: "")
        L.append(f"| {label} | {g['n']} | {fmt(g['mean_t'])} | {fmt(g['mean_m'])} | {fmt(g['sd_t'])} | "
                 f"{fmt(g['sd_m'])} | {fmt(g['sd_d'])} | "
                 f"{fmt(g['icc_c'], 2)}{ci('icc_c_ci')} | {fmt(g['icc_a'], 2)}{ci('icc_a_ci')} | {unit} |")
    return "\n".join(L) + "\n"


def darken(hex_, a=0.3):
    """A colour mixed towards INK (as Thesis_coronary/content/methodology/figures/angle_steps_figure.py)."""
    from matplotlib.colors import to_rgb
    return tuple((1 - a) * np.array(to_rgb(hex_)) + a * np.array(to_rgb(INK)))


# The fourth and fifth colours of the Results figures after the thesis yellow, pink and purple (2026-12-10, user: "the
# fourth color should be the green/blue from the feature models in methodology and use a pretty blue that goes
# together as the fifth"): the green of the angle in angle_steps_figure.py and a clear mid blue of the same strength.
GREEN, BLUE = PALETTE[2], "#3f8fdc"


def artery_colours():
    """LAD purple, LCx dark pink, LM grey: the colours of the Methods figures (angle_steps_figure.py); the RCA,
    which they do not show, dark yellow. Used by the Bland-Altman figure and the *_view.py scripts."""
    return {"LAD": PALETTE[3], "CX": darken(PALETTE[1]), "RCA": darken(PALETTE[0]), "LM": INK2}


def thesis_rc_medis():
    """Fonts of the thesis figures (as dominance_check.thesis_rc)."""
    import matplotlib as mpl
    mpl.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                         "axes.unicode_minus": False, "axes.formatter.use_mathtext": True, "font.size": 9,
                         "text.color": INK, "pdf.fonttype": 42})


def ba_panel(ax, title, D, ct, cm, unit, scale=1.0, colour=None):
    """One Bland-Altman panel: difference tracer - Medis against the mean of the two, bias solid, limits of agreement
    (bias +- 1.96 SD) dashed, zero dotted. Dots coloured by artery when D has one (artery_colours), else in colour. Values
    are multiplied by scale (curvature in degrees per mm since 2026-12-10, DEG_PER_MM). Dot size, fonts and
    the n box as in the Results figures (hypertension_curvature.panel, dominance_check.plot), 2026-11-25."""
    helpers.style(ax)  # 2026-12-10 (user: results figures restyled): no title or grid; the caption names the panels
    if not len(D) or ct not in D or cm not in D:
        return
    D = D[np.isfinite(D[ct].astype(float)) & np.isfinite(D[cm].astype(float))]
    if len(D) < 3:
        return
    t, m = scale * D[ct].to_numpy(float), scale * D[cm].to_numpy(float)
    d, mu = t - m, (t + m) / 2
    if "artery" in D:
        colour = artery_colours()
        for a in ARTERIES:
            k = (D["artery"] == a).to_numpy()
            ax.scatter(mu[k], d[k], s=6, alpha=0.6, linewidths=0, color=colour[a], label=NAME[a])
    else:
        ax.scatter(mu, d, s=6, alpha=0.6, linewidths=0, color=colour or helpers.ONE)
    b, sd = d.mean(), d.std(ddof=1)
    for y, ls in ((b, "-"), (b - 1.96 * sd, "--"), (b + 1.96 * sd, "--")):
        ax.axhline(y, ls=ls, lw=0.8, color=INK)
    ax.axhline(0, lw=0.7, color=MUTED, ls=":")
    # y range set here: when no dot lies beyond a limit, autoscale ended the axis on that dashed line (|a|, 2026-11-25)
    lo, hi = min(d.min(), b - 1.96 * sd, 0), max(d.max(), b + 1.96 * sd, 0)
    ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.18 * (hi - lo))  # more room on top for the n box
    ax.text(0.97, 0.97, f"{title}, $n$ = {len(d)}", transform=ax.transAxes, ha="right", va="top", fontsize=7.5,
            color=INK, bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.0))
    u = f" ({unit})" if unit else ""
    ax.set_xlabel("Mean" + u, fontsize=8, color=INK2)
    ax.set_ylabel("Difference" + u, fontsize=8, color=INK2)  # CoronaryExplorer - Medis: the caption says so


DEG_PER_MM = 180 / np.pi  # curvature in degrees per mm in the Results figures, as tab:results-features (2026-12-10)


def ba_panels(A, P):
    """The panels of bland_altman: the angle and |a| (the model feature), then curvature over the shared stretch, one
    panel per artery, in degrees per mm. Angle, asymmetry, curvature: the order of the features in Methods (2026-12-10,
    user). Later that day (user: "fix all of them"): one panel per artery in place of one panel coloured by artery,
    whose dots hid each other, and degrees per mm in place of 10^-3 mm^-1."""
    absa = P.assign(abs_t=P["asym_tracer"].abs(), abs_m=P["asym_medis"].abs()) if "asym_tracer" in P else P
    S = shared_pairs(A)
    colour = artery_colours()  # 2026-12-10 (user: "a couple more colours"): angle green as angle_steps_figure.py,
    # |a| blue, each artery in its colour of the Methods figures, in place of every dot purple
    return [("Angle", P, "theta_tracer", "theta_medis", "degrees", 1.0, GREEN),
            (r"$|a|$", absa, "abs_t", "abs_m", "", 1.0, BLUE)] + \
        [(f"Curvature, {NAME[a]}", S[S["artery"] == a].drop(columns="artery") if len(S) else S, "T_shared_tracer",
          "T_shared_medis", "degrees/mm", DEG_PER_MM, colour[a]) for a in ARTERIES]


def plots(A, P, out):
    """bland_altman.pdf/png (Results fig:results-medis-ba): one dot per pair, no ids (ba_panels -> draw_bland_altman)."""
    panels = ba_panels(A, P)
    draw_ba_slides(panels, Path(out))
    return draw_bland_altman(panels, Path(out) / "bland_altman")


def draw_ba_slides(panels, out):
    """The same panels one per file for the presentation (2026-12-24, user: "make them show up one at a time"):
    bland_altman_slide_{angle,asymmetry,LAD,LCx,RCA}.png, small figures at high dpi so the text is large on a slide;
    the curvature panels smaller and on one y scale, as the three stand together on the slide."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    drawn = []
    for name, panel in zip(("angle", "asymmetry", "LAD", "LCx", "RCA"), panels):
        fig, ax = plt.subplots(figsize=(3.4, 2.5) if name in ("angle", "asymmetry") else (2.7, 2.04))
        ba_panel(ax, *panel)
        drawn.append((name, fig, ax))
    if len(drawn) > 3:
        lims = [ax.get_ylim() for _, _, ax in drawn[2:]]
        for _, _, ax in drawn[2:]:
            ax.set_ylim(min(v[0] for v in lims), max(v[1] for v in lims))
    for name, fig, _ in drawn:
        fig.tight_layout()
        fig.savefig(out / f"bland_altman_slide_{name}.png", dpi=450, facecolor="white")
        plt.close(fig)


def draw_bland_altman(panels, stem):
    """One figure: until 2026-12-10 one 4.8 in PNG per feature; then (user: one clean style, purple for one colour)
    one 6.3 in PDF; later that day (user: "fix all of them") two rows, the first two panels (angle and |a|) on top and
    the rest (curvature per artery) underneath, every dot purple; since 2026-12-10 one colour per panel (ba_panels)."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    top, bottom = panels[:2], panels[2:]
    if not bottom:
        fig, axes = plt.subplots(1, len(top), figsize=(helpers.FIG_W, 2.5), squeeze=False)
        axes = list(axes[0])
    else:
        n = len(bottom)
        fig = plt.figure(figsize=(helpers.FIG_W, 4.9))
        gs = fig.add_gridspec(2, 2 * n)
        w = 2 * n // len(top)
        axes = [fig.add_subplot(gs[0, i * w:(i + 1) * w]) for i in range(len(top))] + \
            [fig.add_subplot(gs[1, 2 * i:2 * i + 2]) for i in range(n)]
    for ax, panel in zip(axes, panels):
        ba_panel(ax, *panel)
    if len(bottom) > 1:  # one y scale for the arteries, so their limits of agreement compare at a glance
        lo = min(ax.get_ylim()[0] for ax in axes[len(top):])
        hi = max(ax.get_ylim()[1] for ax in axes[len(top):])
        for ax in axes[len(top):]:
            ax.set_ylim(lo, hi)
    fig.tight_layout(w_pad=1.0, h_pad=1.2)
    return helpers.save(fig, stem)


# ---------------------------------------------------------------- checks on synthetic shapes (no data)

def _nearest(q, ref):
    d = np.linalg.norm(np.asarray(q)[:, None] - np.asarray(ref)[None], axis=2)
    return d.min(1), d.argmin(1)


def _wavy(x):
    return np.c_[x, 4 * np.sin(2 * np.pi * x / 25), 3 * np.cos(x / 9)]


def _left_tree(shift=0.0, cx_turn=0.6):
    """A made-up left tree in the structure of hoe10y_qc.tree_points: an LM of 10 mm, then a wavy LAD and an LCx
    that leaves at cx_turn rad. shift moves the whole tree."""
    lm = np.c_[np.linspace(-10, 0, 21), np.zeros(21), np.zeros(21)]
    lad = _wavy(np.linspace(0, 90, 361)) - _wavy(np.zeros(1))
    t = np.linspace(0, 60, 241)
    cx = np.c_[t * np.cos(cx_turn), -t * np.sin(cx_turn), 2 * np.sin(t / 8)]
    labs = lambda n, a: [f"p{a}"] * (n // 3) + [f"m{a}"] * (n // 3) + [f"d{a}"] * (n - 2 * (n // 3))  # noqa: E731
    return [(np.r_[lm, lad[1:]] + shift, ["lm"] * 21 + labs(360, "lad")),
            (cx + shift, ["lm"] + labs(240, "cx"))]


def check_medis():
    """Known answers."""
    from helpers import tree_angle

    rng = np.random.default_rng(0)
    # the features of a tree depend on that tree only: the cohort's functions give the same values
    tree = _left_tree()
    f = tree_features(tree)
    from helpers import graph, split
    arts = split(*graph(tree))
    assert set(f["T"]) == {"LAD", "CX"} and all(
        f["T"][a] == artery_curvature(Y, s, (0.0, end))[0] for a, (_, _, end, _, Y, s) in arts.items()), f["T"]
    pm, md, end, _, Y, s = arts["LAD"]
    parts = artery_curvature(Y, s, (0.0, pm, md, end))
    assert min(parts) <= f["T"]["LAD"] <= max(parts), "the artery mean lies among its segment means"
    assert f["theta"] == tree_angle(tree) and f["reason_theta"] == "ok", (f["theta"], f["reason_theta"])
    assert f["asym"]["reason"] == "no lumen surface" and np.isnan(f["asym"]["asym"]), f["asym"]
    g = tree_features(_left_tree(shift=np.array([3.0, -2.0, 1.0])))
    assert np.allclose([f["T"][k] for k in sorted(f["T"])], [g["T"][k] for k in sorted(g["T"])]), "moved tree"
    assert abs(f["theta"] - g["theta"]) < 1e-9, "moved tree: same angle"
    f = tree_features(tree, surf=lambda: (_ for _ in ()).throw(OSError("unreadable")))
    assert f["asym"]["reason"] == "error:OSError" and np.isfinite(f["theta"]), "a failed surface hides nothing else"
    print(f"made-up left tree: angle {f['theta']:.1f} deg, curvature LAD {f['T']['LAD']:.4f} 1/mm")

    # shared stretch of two straight lines that overlap from x = 10 to x = 50
    a = np.c_[np.linspace(0, 50, 101), np.zeros(101), np.zeros(101)]
    b = np.c_[np.linspace(10, 70, 121), np.full(121, 0.3), np.zeros(121)]
    (a0, a1), (b0, b1) = shared_stretch(a, arc(a), b, arc(b))
    assert np.allclose((a0, a1, b0, b1), (10, 50, 0, 40)), (a0, a1, b0, b1)
    assert np.isclose(project(a, arc(a), np.array([12.3, 5.0, 0])), 12.3), "projection onto a piece"

    # same-vessel check
    Y = _wavy(np.linspace(0, 90, 400))
    s = arc(Y)
    assert artery_offset(Y, s, Y, s, _nearest)["reason"] == "ok", "identical lines"
    Ym = _wavy(np.sort(rng.uniform(8, 80, 600)))  # Medis: starts later, ends earlier, uneven points
    row = artery_offset(Y, s, Ym, arc(Ym), _nearest)
    assert row["reason"] == "ok" and row["offset"] < 0.2, row
    assert artery_offset(Y + [0, 0, 3.0], s, Y, s, _nearest)["reason"].startswith("offset"), "3 mm moved copy"
    short = Y[s <= 8]
    assert artery_offset(short, arc(short), Y, s, _nearest)["reason"].startswith("shared stretch"), "under 10 mm"
    branch = Y + np.c_[np.zeros(len(Y)), np.zeros(len(Y)), np.clip(s - 0.6 * s[-1], 0, None)]  # leaves after 60%
    row = artery_offset(branch, arc(branch), Y, s, _nearest)
    assert row["offset_median"] < MAX_OFFSET and row["reason"].startswith("offset"), row
    print(f"branch leaving over the last 40%: median {row['offset_median']:.2f} mm, 90th percentile "
          f"{row['offset']:.1f} mm -> not the same vessel")
    # the offset does not depend on how unevenly Medis is sampled
    x = np.r_[np.linspace(0, 54, 1500), np.linspace(54.5, 90, 8)]  # dense first 60%, 8 points over the rest
    Ye, Yu = _wavy(np.linspace(0, 90, 300)) + [0, 1.0, 0], _wavy(x) + [0, 1.0, 0]
    oe, ou = (artery_offset(Y, s, Z, arc(Z), _nearest)["offset"] for Z in (Ye, Yu))
    assert abs(oe - ou) < 0.15, (oe, ou)
    # a tracer end that turns back along the line: the end projects onto Medis 25 mm early
    m = np.c_[np.linspace(0, 50, 101), np.zeros(101), np.zeros(101)]
    back = np.c_[np.linspace(49.5, 25, 50), np.full(50, 1.5), np.zeros(50)]
    t = np.r_[m, [[50.5, 0.4, 0], [50.8, 0.75, 0], [50.5, 1.1, 0]], back]
    assert artery_offset(t, arc(t), m, arc(m), _nearest)["reason"].startswith("offset"), "turning back"
    # near O: left main along x up to O, daughter on along x
    line = lambda a, b: np.c_[np.linspace(a, b, int(2 * (b - a)) + 1), np.zeros(int(2 * (b - a)) + 1), np.zeros(int(2 * (b - a)) + 1)]  # noqa: E731
    lm_t, lad_t = line(-8, 0), line(0, 30)
    assert near_o(lad_t, arc(lad_t), lad_t, arc(lad_t), lm_t, lm_t, _nearest) < 1e-9, "same daughter"
    lm_m, lad_m = line(-8, -4), line(-4, 30)  # Medis O 4 mm further up the same vessel: passes
    assert near_o(lad_t, arc(lad_t), lad_m, arc(lad_m), lm_t, lm_m, _nearest) < 0.2, "O shifted along the vessel"
    d = np.linspace(0, 30, 61)
    other = np.c_[d * np.cos(0.8), d * np.sin(0.8), 0 * d]  # the tracer daughter enters a vessel 46 deg off
    assert near_o(other, arc(other), lad_t, arc(lad_t), lm_t, lm_t, _nearest) > MAX_OFFSET, "other vessel"
    assert np.isnan(near_o(lad_t[:10], arc(lad_t[:10]), lad_t, arc(lad_t), lm_t, lm_t, _nearest)), "under 10 mm"
    # a raising computation is counted, not a stopped run
    assert guarded(artery_offset, Y[:1], arc(Y[:1]), Y, s, _nearest)[1].startswith("error:")
    assert guarded(near_o, lad_t, arc(lad_t), lad_t, arc(lad_t), lm_t, np.zeros((2, 2)), _nearest)[1].startswith("error:")

    # ICC on simulated pairs: true SD 1, error SD 0.5 in each method, tracer shifted by 0.3
    truth = rng.normal(size=4000)
    xs, ys = truth + 0.3 + rng.normal(0, 0.5, 4000), truth + rng.normal(0, 0.5, 4000)
    c, a = icc(xs, ys)
    assert abs(c - 0.8) < 0.02 and a < c, (c, a)  # 1 / (1 + 0.25)
    print(f"ICC of simulated pairs (true 0.8): consistency {c:.3f}, absolute agreement {a:.3f}")

    # curvature over the shared stretch only: a Medis piece of the same artery gives the same average there
    Yw = _wavy(np.linspace(0, 90, 400))
    piece = Yw[(arc(Yw) > 20) & (arc(Yw) < 70)]
    r = shared_curvature(Yw, arc(Yw), piece, arc(piece))
    assert abs(r["T_shared_tracer"] / r["T_shared_medis"] - 1) < 0.02, r
    assert np.isnan(shared_curvature(Yw, arc(Yw), Yw[:40], arc(Yw[:40]))["T_shared_medis"]), "overlap too short"

    # agreement on simulated pairs: bias 0.2, SD 1, three pairs per participant
    pid = np.repeat(np.arange(700), 3)
    g = agreement(0.2 + rng.normal(size=len(pid)), pid, boot=300)
    assert abs(g["bias"] - 0.2) < 0.08 and abs(g["sd"] - 1) < 0.05, g
    assert g["bias_ci"][0] < 0.2 < g["bias_ci"][1], g
    print(f"simulated bias 0.2, SD 1: bias {g['bias']:.3f} ({g['bias_ci'][0]:.3f} to {g['bias_ci'][1]:.3f}), "
          f"limits {g['loa_lo']:.2f} to {g['loa_hi']:.2f}")
    print("all checks passed")


def main_medis():
    ap = argparse.ArgumentParser(description=DOC_MEDIS, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic-shape checks")
    ap.add_argument("--limit", type=int, default=None, help="only the first N Medis participants")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--src", default=None, help="tracer folder (default tracer_io.TRACER_DIR)")
    ap.add_argument("--lumen", default=None, help="lumen prediction folder (default tracer_io.LUMEN_DIR)")
    ap.add_argument("--medis", default=None, help="Medis contour folder (default <ROOT>/<MEDIS_DIR>)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "medis_compare.md"))
    ap.add_argument("--rows", default=None, help="folder for the per-pair CSVs and plots (server only)")
    ap.add_argument("--replot", action="store_true",
                    help="only redraw the Bland-Altman figures from the CSVs already in --rows (no tracer run)")
    args = ap.parse_args()
    if args.check:
        check_medis()
        return
    from helpers import OUT_DIR

    if args.replot:
        import pandas as pd
        rows = Path(args.rows or Path(OUT_DIR) / "medis_compare")
        A = pd.read_csv(rows / "medis_compare_arteries.csv")
        P = pd.read_csv(rows / "medis_compare_participants.csv")
        A["medis_full"] = A["medis_full"].fillna(False).astype(bool)  # NaN would read as True
        P["aligned"] = P["aligned"].fillna(False).astype(bool)
        plots(*main_rows(A, P), rows)
        print(f"Bland-Altman figures redrawn in {rows}")
        return

    flow, A, P = run_medis(args.limit, args.src, args.lumen, args.medis)
    rows = Path(args.rows or Path(OUT_DIR) / "medis_compare")
    rows.mkdir(parents=True, exist_ok=True)
    A.to_csv(rows / "medis_compare_arteries.csv", index=False)
    P.to_csv(rows / "medis_compare_participants.csv", index=False)
    plots(*main_rows(A, P), rows)  # the pairs of the main rows
    text = report_medis(flow, A, P, args.boot)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    print(f"written to {args.out}; per-pair rows and plots (with ids, keep on the server) in {rows}")


# ====================================================================================================
# curvature_view: was CGPS_data/thesis_final/curvature_view.py
# ====================================================================================================

DOC_CURVATURE_VIEW = """Overlay the tracer and Medis centerlines of the compared artery for the --n artery pairs whose curvature over the
shared stretch differs most (largest |T_shared_tracer - T_shared_medis|, either sign, the comparison reported since
2026-11-25), and below them the pair where the two agree best, as a reference (server only: the figure shows single
participants).

    python CGPS_data/thesis_final/s03_reliability.py curvature_view [--n 6] [--artery LAD|CX|RCA] [--rows DIR]

Reuses medis_compare_arteries.csv that s03_reliability.py (medis) saved in --rows and chooses among every artery pair with a
value in both trees whose Medis artery is a reference and which pass the same-vessel check, as in the main
curvature rows of medis_compare (reference_rows, reason ok, shared_pairs). Both trees are read again and divided
with helpers.split (the tracer from its own ostia), as in s03_reliability.tree_features.

Each row: left, the artery of both trees in one projection (the plane through both lines that shows them best),
tracer solid and Medis dashed, the whole artery faint and the compared stretch (s03_reliability.shared_stretch less
CHORD mm at each end) strong, with the compared stretch's start (circle) and end (square). Right, the curvature
profile of each (helpers.curvature_profile, CHORD mm) along its own arc length from its own start, faint
outside the compared stretch, and its average over the compared stretch (the compared value,
s03_reliability.shared_curvature) as a thin line over that stretch. The row title gives the rank, the artery, the two
averages and their difference, the two artery lengths, the same-vessel check (reason and the same-vessel distance)
and the stretch both lines cover on each.
Figure: curvature_view.png in --rows. The study ids are printed to the terminal with each row's numbers, not in the
figure.

--examples (2026-11-25, user: Bland-Altman, a bad and a good example per feature in the thesis): the largest
difference and the closest agreement, one row each, as curvature_bad.png and curvature_good.png in --rows.
"""


STYLE = {"tracer": {"color": PALETTE[3], "ls": "-"}, "Medis": {"color": PALETTE[2], "ls": "--"}}


# printed name of each extraction in the figures (2026-12-26, user: the thesis says CoronaryExplorer); the keys stay
SHOWN = {"tracer": "CoronaryExplorer", "Medis": "Medis"}


def artery(tree, a, roots=None):
    """(points, arc length, end, average curvature) of artery a of one tree, the value medis_compare compares;
    None when the tree has no such artery."""
    from helpers import graph, split

    arts = split(*graph(tree), roots=roots)
    if a not in arts:
        return None
    _, _, end, _, Y, s = arts[a]
    return Y, s, end, artery_curvature(Y, s, (0.0, end), CHORD)[0]


def compared(lines):
    """{method: (start, end, average)} of the compared stretch on each line: the shared stretch less CHORD mm at each
    end and its average curvature, as medis_compare.shared_curvature."""
    (Yt, st, *_), (Ym, sm, *_) = lines["tracer"], lines["Medis"]
    (t0, t1), (m0, m1) = shared_stretch(Yt, st, Ym, sm)
    T = shared_curvature(Yt, st, Ym, sm)
    return {"tracer": (t0 + CHORD, t1 - CHORD, T["T_shared_tracer"]),
            "Medis": (m0 + CHORD, m1 - CHORD, T["T_shared_medis"])}


def row(axl, axr, lines, k=1.0):
    """lines: {"tracer": artery(...), "Medis": artery(...)}. k scales lines and markers (thesis figure 0.6)."""
    part = compared(lines)
    pts = np.concatenate([Y[s <= end] for Y, s, end, _ in lines.values()])
    c = pts.mean(axis=0)
    axes = np.linalg.svd(pts - c)[2][:2]
    for m, (Y, s, end, _) in lines.items():
        lo, hi, T = part[m]
        q = (Y - c) @ axes.T
        whole, inside = s <= end, (s >= lo) & (s <= hi)
        axl.plot(q[whole, 0], q[whole, 1], lw=0.8 * k, alpha=0.35, color=STYLE[m]["color"], ls=STYLE[m]["ls"])
        axl.plot(q[inside, 0], q[inside, 1], lw=1.6 * k, label=f"{SHOWN[m]}, {hi - lo:.0f} mm", **STYLE[m])
        if inside.any():
            axl.plot(*q[inside][0], marker="o", ms=8 * k, color=STYLE[m]["color"], ls="none")
            axl.plot(*q[inside][-1], marker="s", ms=8 * k, mfc="none", mew=2 * k, color=STYLE[m]["color"], ls="none")
        pos, kappa = curvature_profile(Y, CHORD, s)
        kappa, T = DEG_PER_MM * kappa, DEG_PER_MM * T  # degrees per mm, as tab:results-medis (2026-12-26)
        whole, inside = pos < end, (pos >= lo) & (pos <= hi)
        axr.plot(pos[whole], kappa[whole], lw=0.8 * k, alpha=0.35, color=STYLE[m]["color"], ls=STYLE[m]["ls"])
        axr.plot(pos[inside], kappa[inside], lw=1.2 * k, label=f"{SHOWN[m]}, average {T:.2f}", **STYLE[m])
        axr.plot([lo, hi], [T, T], lw=0.8 * k, color=STYLE[m]["color"])
    axl.plot([], [], marker="o", ms=8 * k, color=INK2, ls="none", label="Start")
    axl.plot([], [], marker="s", ms=8 * k, mfc="none", mew=2 * k, color=INK2, ls="none", label="End")
    axl.set_aspect("equal", adjustable="datalim")  # same scale on both axes, the panel keeps its size
    axl.set_xlabel("Position (mm)")
    axl.set_ylabel("Position (mm)")
    axl.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0, -0.14), ncol=4, frameon=False)
    axr.set_xlabel("Arc length from the artery's own start (mm)")
    axr.set_ylabel("Curvature (degrees/mm)")
    axr.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0, -0.14), ncol=2, frameon=False)
    for ax in (axl, axr):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(colors=INK2, labelsize=8)
        ax.grid(color=GRID, lw=0.5)


def one_legend_curvature_view(fig, axes, ncol):
    """Thesis figure: the legends of all panels as one row below the figure, each label once."""
    seen = {}
    for ax in axes:
        for h, l in zip(*ax.get_legend_handles_labels()):
            seen.setdefault(l, h)
        if ax.get_legend():
            ax.get_legend().remove()
    fig.legend(list(seen.values()), list(seen), loc="lower center", ncol=ncol, frameon=False, fontsize=7.5)


def figure_curvature_view(cases, out, name=None, thesis=False):
    """cases: [(row title, {"tracer": artery(...), "Medis": artery(...)}), ...], one row each. thesis: one case at the
    thesis text width, no row title (the caption gives the numbers), one legend below (--examples)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    thesis_rc_medis()

    if thesis:
        fig, (axl, axr) = plt.subplots(1, 2, figsize=(6.3, 2.9), width_ratios=[1, 1.3])
        row(axl, axr, cases[0][1], k=0.6)
        one_legend_curvature_view(fig, (axl, axr), ncol=3)
        fig.tight_layout(rect=(0, 0.12, 1, 1))
        path = out / name
        fig.savefig(path, dpi=300)
        plt.close(fig)
        return path
    fig = plt.figure(figsize=(12, 5.6 * len(cases)), layout="constrained")
    for sub, (title, lines) in zip(np.atleast_1d(fig.subfigures(len(cases), 1, hspace=0.06)), cases):
        axl, axr = sub.subplots(1, 2, width_ratios=[1, 1.3])
        row(axl, axr, lines)
        sub.suptitle(title, fontsize=9, x=0.02, ha="left")
    path = out / (name or "curvature_view.png")
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def main_curvature_view():
    from helpers import OUT_DIR

    ap = argparse.ArgumentParser(description=DOC_CURVATURE_VIEW, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=6, help="number of worst cases (largest |shared-stretch difference|)")
    ap.add_argument("--artery", choices=("LAD", "CX", "RCA"), default=None, help="only this artery (default all)")
    ap.add_argument("--examples", action="store_true",
                    help="for the thesis: one bad and one good example, each its own figure (see the docstring)")
    ap.add_argument("--rows", default=str(Path(OUT_DIR) / "medis_compare"), help="medis_compare --rows folder")
    ap.add_argument("--src", default=helpers.TRACER_DIR)
    args = ap.parse_args()
    if args.examples:
        args.n = 1
    rows = Path(args.rows)
    A = pd.read_csv(rows / "medis_compare_arteries.csv", dtype={"id": str})
    if "T_shared_tracer" not in A:
        ap.error("the CSV has no shared-stretch curvature columns: rerun medis_compare.py")
    if "medis_full" in A:  # only where the Medis artery is a reference, the rule of medis_compare
        A = reference_rows(A)[0]
        A = A[A["reason"] == "ok"]  # the same vessel, as in the main rows of medis_compare
    A = A.assign(diff=A["T_shared_tracer"] - A["T_shared_medis"]).dropna(subset=["diff"])  # shared_pairs
    if args.artery:
        A = A[A["artery"] == args.artery]
    worst = A.loc[A["diff"].abs().sort_values(ascending=False).index[:args.n]]
    picks = [(f"worst {k} of {len(A)}", r) for k, (_, r) in enumerate(worst.iterrows(), 1)]
    picks.append(("closest agreement (reference)", A.loc[A["diff"].abs().idxmin()]))

    medis = {helpers.id_from_name(p.name): p for p in helpers.MEDIS_TREES.rglob("*.vtk")}
    helpers.read_label_codes((f, f) for f in medis.values())  # as in medis_compare, so the Medis labels match
    cases = []
    for label, r in picks:
        pid, a = r["id"], r["artery"]
        lines = {"tracer": artery(helpers.tracer_tree(pid, args.src), a, helpers.tracer_ostia(pid, args.src)),
                 "Medis": artery(helpers.tree_points(medis[pid]), a)}
        (_, _, lt, _), (_, _, lm, _) = lines["tracer"], lines["Medis"]
        part = compared(lines)
        tt, tm = part["tracer"][2], part["Medis"][2]
        off = f" ({r['offset']:.1f} mm)" if pd.notna(r.get("offset", np.nan)) else ""
        shared = (f"; shared stretch tracer {r['shared_tracer']:.0f} mm, Medis {r['shared_medis']:.0f} mm"
                  if pd.notna(r.get("shared_tracer", np.nan)) else "")
        text = (f"{label}: {NAME[a]}, curvature over the shared stretch tracer {tt:.3f}, Medis {tm:.3f} 1/mm, difference {tt - tm:+.3f}\n"
                f"length tracer {lt:.0f} mm, Medis {lm:.0f} mm; same-vessel check: {r['reason']}{off}{shared}")
        cases.append((text, lines))
        print(f"id {pid}: {text.replace(chr(10), '; ')}")
    if args.examples:  # the largest difference and the closest agreement, one figure each
        print(f"-> {figure_curvature_view(cases[:1], rows, 'curvature_bad.png', thesis=True)}")
        print(f"-> {figure_curvature_view(cases[-1:], rows, 'curvature_good.png', thesis=True)}")
    else:
        print(f"-> {figure_curvature_view(cases, rows)}")


# ====================================================================================================
# bifurcation_view: was CGPS_data/thesis_final/bifurcation_view.py
# ====================================================================================================

DOC_BIFURCATION_VIEW = """Draw the LM bifurcation of the tracer and of Medis side by side for the --n participants whose angles
differ most (largest |theta_tracer - theta_medis|, either sign), and below them the one where the two angles
agree best, as a reference (server only: the figure shows single participants).

    python CGPS_data/thesis_final/s03_reliability.py bifurcation_view [--n 6] [--all] [--rows DIR]

Reuses the per-pair CSVs that s03_reliability.py (medis) saved in --rows (medis_compare_participants.csv and
medis_compare_arteries.csv), so nothing is recomputed for the other participants. Only participants whose
LAD and LCx both passed the alignment check are chosen (column aligned), as in the angle comparison;
--all chooses among every participant. Rows 1 to n: the n largest |theta_tracer - theta_medis|, largest
first (the N worst cases, 2026-11-19; before, only the largest tracer - Medis). Last row: the smallest
|theta_tracer - theta_medis|. Both trees are read again and divided with helpers.split.

Each row has the tracer left and Medis right, with: the LM from the ostium to the bifurcation point O
(grey), O, the LAD (purple) and LCx (dark pink) up to ZOOM mm from O, the side branches near O in grey (so a trifurcation or a
misplaced O shows), the points 5 to 10 mm along each daughter (helpers.DEPTHS), the fitted line
through them (artery_direction, drawn through the points' centre over their extent), the same direction drawn
dashed from O, and the angle between the two directions as an arc between the dashed rays. The feature is the
angle between the directions: the two fitted lines need not meet or pass through O (in 3D they are usually
skew), so the angle is shown at O with the directions moved there. The two panels of a row use
the same projection (the plane through that participant's zoom points that shows them best) and the same
scale; the angle printed in each panel is the 3D angle. Each row title gives the rank, the difference, the
distance between the two O, the near-O check of the LAD and LCx (s03_reliability.near_o) and the
whole-artery alignment check (reason and offset).
Figure: bifurcation_view.png in --rows. The study ids are printed to the terminal with each row's numbers,
not in the figure.

--examples (2026-11-25, user: Bland-Altman, a bad and a good example per feature in the thesis): the largest
difference and the closest agreement, one row each, as bifurcation_bad.png and bifurcation_good.png in --rows.
"""


COLOUR = artery_colours()


ZOOM = 15.0


ARC = 4.0


def plane(points):
    """Centre and the first two principal axes of the points: the projection of one row."""
    c = points.mean(axis=0)
    return c, np.linalg.svd(points - c)[2][:2]


def draw(ax, P, c, axes, **kw):
    q = (np.asarray(P) - c) @ axes.T
    ax.plot(q[:, 0], q[:, 1], **kw)


def bifurcation(tree, roots=None):
    """{"O", "LM", "LAD", "CX", "theta", "ostium"} of one tree; LAD and LCx as (Y, s, depth points, fitted
    direction). None when the LAD or LCx is missing. roots: the tracer's ostia (tracer_io.tracer_ostia)."""
    from helpers import graph, left_main, split

    X, lab, G = graph(tree)
    arteries = split(X, lab, G, roots=roots)
    if "LAD" not in arteries or "CX" not in arteries:
        return None
    O, lm = arteries["LAD"][4][0], left_main(X, lab, G, roots)
    out = {"O": O, "LM": lm, "ostium": lm[0] if len(lm) else O, "theta": angle_with_reason(tree, arteries)[0]}
    for a in ("LAD", "CX"):
        *_, Y, s = arteries[a]
        pts = [point_at_depth(Y, s, d) for d in DEPTHS]
        out[a] = (Y, s, np.array([p for p in pts if p is not None]), artery_direction(Y, s))
    return out


def panel_bifurcation_view(ax, m, b, tree, c, axes, k=1.0):
    """One tree; k scales lines and markers (thesis figure 0.6)."""
    if b is None:
        ax.set_title(f"{SHOWN[m]}: no LAD and LCx")
        return
    O = b["O"]
    for P, _ in tree:
        near = np.linalg.norm(P - O, axis=1) <= ZOOM
        if near.sum() > 1:
            draw(ax, P[near], c, axes, color=MUTED, lw=1 * k)
    if len(b["LM"]) > 1:
        draw(ax, b["LM"], c, axes, color=COLOUR["LM"], lw=1.8 * k, label="LM")
    for a in ("LAD", "CX"):
        Y, s, pts, u = b[a]
        draw(ax, Y[s <= ZOOM], c, axes, color=COLOUR[a], lw=1.6 * k, label="LCx" if a == "CX" else a)
        if len(pts):
            draw(ax, pts, c, axes, marker="o", ms=4 * k, color=COLOUR[a], ls="none")
        if u is not None:
            mid, t = pts.mean(axis=0), (pts - pts.mean(axis=0)) @ u  # the fitted line passes through the points' centre
            draw(ax, [mid + (t.min() - 1) * u, mid + (t.max() + 1) * u], c, axes, color=COLOUR[a], lw=3 * k, alpha=0.4)
            draw(ax, [O, O + (ARC + 3) * u], c, axes, color=COLOUR[a], lw=1.2 * k, ls="--")  # the same direction from O
    draw(ax, [O], c, axes, marker="o", ms=9 * k, color=INK, ls="none", label="O")
    draw(ax, [b["ostium"]], c, axes, marker="x", ms=9 * k, mew=2 * k, color=COLOUR["LM"], ls="none", label="Ostium")
    ul, uc = b["LAD"][3], b["CX"][3]
    if ul is not None and uc is not None:
        w = np.linspace(0, 1, 50)[:, None]
        arc = ul * (1 - w) + uc * w
        draw(ax, O + ARC * arc / np.linalg.norm(arc, axis=1, keepdims=True), c, axes, color=PALETTE[2], lw=1.2 * k)  # the angle in green, as angle_steps_figure.py
    ax.set_title(f"{SHOWN[m]}, angle {b['theta']:.0f}$^\\circ$" if np.isfinite(b["theta"])
                 else f"{SHOWN[m]}, no angle (no LM label)",
                 fontsize=10)
    ax.set_aspect("equal")
    ax.legend(fontsize=7, loc="best", frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(color=GRID, lw=0.5)


def one_legend_bifurcation_view(fig, axes, ncol, drop=()):
    """Thesis figure: the legends of all panels as one row below the figure, each label once, without the
    labels in drop."""
    seen = {}
    for ax in axes:
        for h, l in zip(*ax.get_legend_handles_labels()):
            if l not in drop:
                seen.setdefault(l, h)
        if ax.get_legend():
            ax.get_legend().remove()
    fig.legend(list(seen.values()), list(seen), loc="lower center", ncol=ncol, frameon=False, fontsize=7.5)


def figure_bifurcation_view(cases, out, name=None, thesis=False):
    """cases: [(row title, trees {"tracer": tree, "Medis": tree}, alignment text, tracer roots), ...], one row
    each. thesis: at the thesis text width, no row title (the caption gives the numbers), one legend below
    (--examples)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    thesis_rc_medis()

    size = (6.3, 3.0) if thesis else (11, 5.8 * len(cases))
    fig, grid = plt.subplots(len(cases), 2, figsize=size, squeeze=False)
    for row, (title, trees, check, roots) in zip(grid, cases):
        bif = {m: bifurcation(t, roots if m == "tracer" else None) for m, t in trees.items()}
        zoom = np.concatenate([np.r_[[b["O"]], b["LAD"][2], b["CX"][2]] for b in bif.values() if b])
        c, axes = plane(zoom)
        for ax, m in zip(row, ("tracer", "Medis")):
            panel_bifurcation_view(ax, m, bif[m], trees[m], c, axes, k=0.6 if thesis else 1.0)
            ax.set_xlabel("Position (mm)")
        row[0].set_ylabel("Position (mm)")
        lim = [(min(a.get_xlim()[0] for a in row), max(a.get_xlim()[1] for a in row)),
               (min(a.get_ylim()[0] for a in row), max(a.get_ylim()[1] for a in row))]
        for ax in row:
            ax.set_xlim(lim[0])
            ax.set_ylim(lim[1])
        if not thesis:
            row[0].annotate(f"{title}\nalignment check: {check}", xy=(0, 1.12), xycoords="axes fraction",
                            fontsize=9, va="bottom")
    if thesis:
        one_legend_bifurcation_view(fig, grid.flat, ncol=5)
        fig.tight_layout(rect=(0, 0.08, 1, 1))
    else:
        fig.tight_layout()
    path = out / (name or "bifurcation_view.png")
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def alignment(A, pid):
    rows = A[(A["id"] == pid) & A["artery"].isin(["LAD", "CX"])]
    return "; ".join(f"{'LCx' if r.artery == 'CX' else r.artery}: {r.reason}"
                     + (f" ({r.offset:.1f} mm)" if pd.notna(getattr(r, "offset", np.nan)) else "")
                     for r in rows.itertuples())


def main_bifurcation_view():
    from helpers import OUT_DIR

    ap = argparse.ArgumentParser(description=DOC_BIFURCATION_VIEW, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=6, help="number of worst cases (largest |angle difference|)")
    ap.add_argument("--all", action="store_true", help="choose among all participants, not only aligned ones")
    ap.add_argument("--examples", action="store_true",
                    help="for the thesis: one bad and one good example, each its own figure (see the docstring)")
    ap.add_argument("--rows", default=str(Path(OUT_DIR) / "medis_compare"), help="medis_compare --rows folder")
    ap.add_argument("--src", default=helpers.TRACER_DIR)
    args = ap.parse_args()
    if args.examples:
        args.n = 1
    rows = Path(args.rows)
    P = pd.read_csv(rows / "medis_compare_participants.csv", dtype={"id": str})
    A = pd.read_csv(rows / "medis_compare_arteries.csv", dtype={"id": str})
    if not args.all:
        if "aligned" not in P:
            ap.error("the CSV has no column aligned: rerun medis_compare.py, or use --all")
        P = P[P["aligned"]]
    P = P.assign(diff=P["theta_tracer"] - P["theta_medis"]).dropna(subset=["diff"])
    worst = P.loc[P["diff"].abs().sort_values(ascending=False).index[:args.n]]
    close = P.loc[P["diff"].abs().idxmin()]
    picks = [(f"worst {k} of {len(P)}", r) for k, (_, r) in enumerate(worst.iterrows(), 1)]
    picks.append(("closest agreement (reference)", close))

    medis = {helpers.id_from_name(p.name): p for p in helpers.MEDIS_TREES.rglob("*.vtk")}
    helpers.read_label_codes((f, f) for f in medis.values())  # as in medis_compare, so the Medis labels match
    cases = []
    for label, r in picks:
        trees = {"tracer": helpers.tracer_tree(r["id"], args.src), "Medis": helpers.tree_points(medis[r["id"]])}
        o = f", O {r['o_dist']:.1f} mm apart" if pd.notna(r.get("o_dist", np.nan)) else ""
        near = ", ".join(f"{'LCx' if a == 'CX' else a} {r[f'near_o_{a}']:.1f}" for a in ("LAD", "CX")
                         if pd.notna(r.get(f"near_o_{a}", np.nan)))
        near = f"\nnear-O check (90th pct, mm): {near}" if near else ""
        cases.append((f"{label}: tracer - Medis = {r['diff']:+.0f} deg{o}{near}", trees, alignment(A, r["id"]),
                      helpers.tracer_ostia(r["id"], args.src)))
        print(f"{label}: id {r['id']}, difference {r['diff']:+.1f} deg{o}{near.replace(chr(10), '; ')}")
    if args.examples:  # the largest difference and the closest agreement, one figure each
        print(f"-> {figure_bifurcation_view(cases[:1], rows, 'bifurcation_bad.png', thesis=True)}")
        print(f"-> {figure_bifurcation_view(cases[-1:], rows, 'bifurcation_good.png', thesis=True)}")
    else:
        print(f"-> {figure_bifurcation_view(cases, rows)}")


# ====================================================================================================
# asymmetry_view: was CGPS_data/thesis_final/asymmetry_view.py
# ====================================================================================================

DOC_ASYMMETRY_VIEW = """Draw the lumen cross-sections behind the daughter asymmetry, tracer and Medis side by side, for the --n
participants whose asymmetry differs most (largest ||a_tracer| - |a_medis||, the model feature) and, below them, the one where the
two agree best (server only: the figure shows single participants).

    python CGPS_data/thesis_final/s03_reliability.py asymmetry_view [--n 6] [--rows DIR]

Reuses the participants CSV of s03_reliability.py (medis) (--rows) and chooses among the participants whose asymmetry
was compared in the main rows (asym_reason ok and aligned). Both trees and both lumen surfaces are read again and divided as in
s03_reliability.py (medis) (helpers.split; the tracer's lumen_surface_ostium_pruned.vtk, the Medis lumen meshes of
the left tree merged), and the cross-sections are those of helpers.section, so the figure shows exactly
what was measured.

Each row has three panels. Tracer and Medis: the lumen surface near O (grey points: the mesh vertices within
ZOOM mm of O), the LM, the LAD and the LCx centerlines, O, and the cross-section loop at each of the 11 depths
(5 to 10 mm from that tree's own O) in the daughter's colour; a depth without a cross-section is a black x. Both
panels use the same projection (the plane through that participant's O and depth points that shows them best)
and the same scale; a loop perpendicular to the vessel shows as a rung across it. Third panel: the diameter
at each depth, tracer solid and Medis dashed, LAD purple and LCx dark pink, with each daughter's median (the D of
the asymmetry). Each row title gives a = ln(D_LCx / D_LAD) for both trees, the difference and abs(a).
Figure: asymmetry_view.png in --rows. The study ids are printed to the terminal, not in the figure.

--examples (2026-11-25, user: Bland-Altman, a bad and a good example per feature in the thesis): the largest
difference and the closest agreement, one row each, as asymmetry_bad.png and asymmetry_good.png in --rows.
"""


MAX_VERTICES = 6000


def sections(surf, b):
    """{artery: [(loop or None, p), ...] at SECTION_DEPTHS} of one tree's bifurcation b (bifurcation_view)."""
    out = {}
    for a, other in (("LAD", "CX"), ("CX", "LAD")):
        Y, s, *_ = b[a]
        out[a] = [section(*surf, Y, s, b[other][0], d)[:2] for d in SECTION_DEPTHS]
    return out


def panel_asymmetry_view(ax, name, b, surf, secs, c, axes, rng, k=1.0):
    """One tree; k scales lines and markers (thesis figure 0.6)."""
    O = b["O"]
    V = surf[0][np.linalg.norm(surf[0] - O, axis=1) <= ZOOM]
    if len(V) > MAX_VERTICES:
        V = V[rng.choice(len(V), MAX_VERTICES, replace=False)]
    if len(V):
        draw(ax, V, c, axes, marker=".", ms=1 * k, color=MUTED, alpha=0.25, ls="none")
    if len(b["LM"]) > 1:
        draw(ax, b["LM"], c, axes, color=COLOUR["LM"], lw=1.5 * k, label="LM")
    for a in ("LAD", "CX"):
        Y, s, *_ = b[a]
        draw(ax, Y[s <= ZOOM], c, axes, color=COLOUR[a], lw=1.2 * k, label="LCx" if a == "CX" else a)
        for loop, p in secs[a]:
            if loop is not None:
                draw(ax, np.r_[loop, loop[:1]], c, axes, color=COLOUR[a], lw=0.9 * k)
            elif p is not None:
                draw(ax, [p], c, axes, marker="x", ms=6 * k, mew=1.5 * k, color=INK, ls="none")
    draw(ax, [O], c, axes, marker="o", ms=7 * k, color=INK, ls="none", label="O")
    ax.set_title(SHOWN[name], fontsize=10)
    ax.set_aspect("equal")
    ax.set_xlabel("Position (mm)")
    ax.legend(fontsize=7, loc="best", frameon=False)
    style(ax)


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(color=GRID, lw=0.5)


def profile(ax, secs, k=1.0):
    """Diameter at each depth, both trees, with each daughter's median."""
    for name, ls, mk in (("tracer", "-", "o"), ("Medis", "--", "s")):
        for a in ("LAD", "CX"):
            D = np.array([np.nan if lp is None else contour_diameter(lp) for lp, _ in secs[name][a]])
            lab = f"{SHOWN[name]} {'LCx' if a == 'CX' else a}"
            ax.plot(SECTION_DEPTHS, D, ls=ls, lw=1.5 * k, marker=mk, ms=3 * k, color=COLOUR[a], label=lab)
            if np.isfinite(D).any():
                ax.axhline(helpers.free_median(D), ls=ls, lw=0.6, color=COLOUR[a], alpha=0.6)
    ax.set_xlabel("Depth from O (mm)")
    ax.set_ylabel("Lumen diameter (mm)")
    ax.set_title("Diameter per cut", fontsize=10)  # thin lines: the medians (caption)
    ax.legend(fontsize=7, loc="best", frameon=False)
    style(ax)


def figure_asymmetry_view(cases, out, name=None, thesis=False):
    """cases: [(row title, {"tracer": (bifurcation, surface), "Medis": (...)}), ...], one row each. thesis: at the
    thesis text width, no row title (the caption gives the numbers), one legend below (--examples)."""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.figure import Figure
    thesis_rc_medis()

    rng = np.random.default_rng(0)
    k = 0.6 if thesis else 1.0
    fig = Figure(figsize=(6.3, 2.8) if thesis else (16, 5.6 * len(cases)))
    grid = fig.subplots(len(cases), 3, squeeze=False)
    for row, (title, trees) in zip(grid, cases):
        secs = {m: sections(surf, b) for m, (b, surf) in trees.items()}
        pts = [p for m in secs for a in secs[m] for _, p in secs[m][a] if p is not None]
        c, axes = plane(np.r_[[b["O"] for b, _ in trees.values()], pts])
        for ax, m in zip(row[:2], ("tracer", "Medis")):
            panel_asymmetry_view(ax, m, *trees[m], secs[m], c, axes, rng, k)
        row[0].set_ylabel("Position (mm)")
        lim = [(min(a.get_xlim()[0] for a in row[:2]), max(a.get_xlim()[1] for a in row[:2])),
               (min(a.get_ylim()[0] for a in row[:2]), max(a.get_ylim()[1] for a in row[:2]))]
        for ax in row[:2]:
            ax.set_xlim(lim[0])
            ax.set_ylim(lim[1])
        profile(row[2], secs, k)
        if not thesis:
            row[0].annotate(title, xy=(0, 1.1), xycoords="axes fraction", fontsize=9, va="bottom")
    if thesis:
        # the LAD and LCx centrelines share their colour with the profile entries (CoronaryExplorer LAD, ...), so they go
        one_legend_bifurcation_view(fig, grid.flat, ncol=3, drop=("LAD", "LCx"))
        fig.tight_layout(rect=(0, 0.15, 1, 1))
    else:
        fig.tight_layout()
    path = out / (name or "asymmetry_view.png")
    fig.savefig(path, dpi=300)
    return path


def main_asymmetry_view():
    from helpers import OUT_DIR

    ap = argparse.ArgumentParser(description=DOC_ASYMMETRY_VIEW, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=6, help="number of worst cases (largest |asymmetry difference|)")
    ap.add_argument("--examples", action="store_true",
                    help="for the thesis: one bad and one good example, each its own figure (see the docstring)")
    ap.add_argument("--rows", default=str(Path(OUT_DIR) / "medis_compare"), help="medis_compare --rows folder")
    ap.add_argument("--src", default=helpers.TRACER_DIR)
    ap.add_argument("--lumen", default=helpers.LUMEN_DIR)
    ap.add_argument("--medis", default=None, help="Medis contour folder (default <ROOT>/<MEDIS_DIR>)")
    args = ap.parse_args()
    if args.examples:
        args.n = 1
    rows = Path(args.rows)
    P = pd.read_csv(rows / "medis_compare_participants.csv", dtype={"id": str})
    if "asym_reason" not in P:
        ap.error("the CSV has no asymmetry columns: rerun medis_compare.py")
    P = P[P["asym_reason"] == "ok"]
    if "aligned" in P:  # the pairs of the main asymmetry rows of medis_compare (main_rows), 2026-11-25
        P = P[P["aligned"].astype(bool)]
    # ranked by the difference in |a|, the model feature, as in the Bland-Altman figure (2026-11-25)
    P = P.assign(diff=P["asym_tracer"].abs() - P["asym_medis"].abs()).dropna(subset=["diff"])
    worst = P.loc[P["diff"].abs().sort_values(ascending=False).index[:args.n]]
    picks = [(f"worst {k} of {len(P)}", r) for k, (_, r) in enumerate(worst.iterrows(), 1)]
    picks.append(("closest agreement (reference)", P.loc[P["diff"].abs().idxmin()]))

    medis = {helpers.id_from_name(p.name): p for p in helpers.MEDIS_TREES.rglob("*.vtk")}
    helpers.read_label_codes((f, f) for f in medis.values())  # as in medis_compare, so the Medis labels match
    lumen = medis_lumen_files(args.medis)
    cases = []
    for label, r in picks:
        pid = r["id"]
        trees = {"tracer": (bifurcation(helpers.tracer_tree(pid, args.src), helpers.tracer_ostia(pid, args.src)),
                            surface(helpers.tracer_lumen(pid, args.lumen))),
                 "Medis": (bifurcation(helpers.tree_points(medis[pid])), merge([surface(f) for f in lumen[pid]]))}
        text = (f"{label}: a tracer {r['asym_tracer']:+.2f}, Medis {r['asym_medis']:+.2f}, difference in abs(a) {r['diff']:+.2f}; "
                f"abs(a) {abs(r['asym_tracer']):.2f} / {abs(r['asym_medis']):.2f}\n"
                f"D LAD {r['D_LAD_tracer']:.2f} / {r['D_LAD_medis']:.2f} mm, "
                f"D LCx {r['D_CX_tracer']:.2f} / {r['D_CX_medis']:.2f} mm (tracer / Medis)")
        cases.append((text, trees))
        print(f"id {pid}: {text.replace(chr(10), '; ')}")
    if args.examples:  # the largest difference and the closest agreement, one figure each
        print(f"-> {figure_asymmetry_view(cases[:1], rows, 'asymmetry_bad.png', thesis=True)}")
        print(f"-> {figure_asymmetry_view(cases[-1:], rows, 'asymmetry_good.png', thesis=True)}")
    else:
        print(f"-> {figure_asymmetry_view(cases, rows)}")


# ====================================================================================================
# medis_figures: was CGPS_data/thesis_final/medis_figures.py
# ====================================================================================================

DOC_MEDIS_FIGURES = """One appendix figure per feature: the largest difference (a) above the closest agreement (b), so three files
leave the server for the examples (user, 2026-11-25: the Bland-Altman plots in Results sec:results-medis, the
examples in an appendix).

    python CGPS_data/thesis_final/s03_reliability.py medis_figures [--rows DIR]

Run after the three *_view.py --examples. Reads the six *_bad.png and *_good.png from the medis_compare folder
and writes examples_curvature.png, examples_angle.png and examples_asymmetry.png next to them. Each part keeps its
own size (all are 300 dpi), so the text has the size of the other thesis figures.
"""


DPI = 300


LABEL = 0.22


FIGURES = {"examples_curvature.png": ("curvature_bad.png", "curvature_good.png"),
           "examples_angle.png": ("bifurcation_bad.png", "bifurcation_good.png"),
           "examples_asymmetry.png": ("asymmetry_bad.png", "asymmetry_good.png")}


def combine(paths, out):
    """Stack the PNGs at their own size, centred, each with its letter at the top left."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.image as mpimg
    from matplotlib.figure import Figure
    thesis_rc_medis()

    imgs = [mpimg.imread(p) for p in paths]
    sizes = [(im.shape[1] / DPI, im.shape[0] / DPI) for im in imgs]  # inches
    W = max(w for w, _ in sizes)
    H = sum(h + LABEL for _, h in sizes)
    fig = Figure(figsize=(W, H))
    top = H
    for i, (im, (w, h)) in enumerate(zip(imgs, sizes)):
        top -= LABEL
        left = (W - w) / 2
        ax = fig.add_axes((left / W, (top - h) / H, w / W, h / H))
        ax.imshow(im, interpolation="none")
        ax.axis("off")
        fig.text(left / W, (top + 0.04) / H, f"({'abc'[i]})", fontsize=10, ha="left", va="bottom")
        top -= h
    fig.savefig(out, dpi=DPI, facecolor="white")
    return out


def main_medis_figures():
    from helpers import OUT_DIR
    ap = argparse.ArgumentParser(description=DOC_MEDIS_FIGURES, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", default=str(Path(OUT_DIR) / "medis_compare"), help="the medis_compare folder")
    rows = Path(ap.parse_args().rows)
    for name, parts in FIGURES.items():
        missing = [p for p in parts if not (rows / p).exists()]
        if missing:
            print(f"skipped {name}: missing {', '.join(missing)}")
            continue
        print(f"-> {combine([rows / p for p in parts], rows / name)}")


# ====================================================================================================
# hypertension: was CGPS_data/thesis_final/hypertension_curvature.py
# ====================================================================================================

DOC_HYPERTENSION = """Known-groups check of the curvature: is the tracer curvature higher with long-standing hypertension?

    python CGPS_data/thesis_final/s03_reliability.py hypertension [--limit N] [--boot 2000] [--out MD]
    python CGPS_data/thesis_final/s03_reliability.py hypertension --check   # synthetic numbers, needs no data

Coronary tortuosity is reported to be higher with hypertension, so a curvature that measures the bending of the
artery should be higher in hypertensive people. Rerun of hypertension_tortuosity.py (git 449e6ae, Medis trees,
almost all with plaque: no separation) on the cohort's own curvature and the plaque-free cohort. Set 2026-11-25,
before the tracer cohort is linked to the outcome.

Design, fixed before the run so that the expected direction gets its best fair chance:
  cohort      plaque-free baseline (BL ct_cag_sis == 0 and ct_cag_sss == 0) with both pruned BL tracer files.
  groups      hypertension is recorded at each visit, so the two visits pick out the extremes. Both groups use
              the same rule at BL and FU (user, 2026-12-05; FU was demo_hypertension_deriv before), from
              clin_bp_sys_mean, clin_bp_dia_mean and med_antihypertensive_any of that visit.
              long-standing hypertension: sys >= 140 or dia >= 90 or antihypertensive, at both visits.
              normotensive: no antihypertensive and sys < 130 and dia < 85, at both visits.
              Everyone else (status changed, borderline pressure at a visit, missing) is left out and counted.
  curvature   per artery the cohort's whole-artery mean, helpers.artery_curvature over (0, end) as in
              s03_reliability.tree_features, on the BL trees only. The tree average is the mean of the LAD, LCx and
              RCA values after z-scoring each artery over the people in the check (people with all three values
              only).
  primary     one test: BL tree average, one-sided (higher with hypertension). OR per SD of curvature from a
              logistic regression of group on curvature, age, sex and BSA (Wald 95% CI, one-sided p), and the AUC
              with a bootstrap 95% CI. The single arteries are estimates beside it, not further tests.
No FU scans and no plaque outcome are used (2026-11-25): FU enters only through its blood pressure and treatment.

Plots (one dot per participant, allowed off the server: user, 2026-11-25), in the thesis colours, BL curvature by
group with each panel's one-sided p: the tree average alone (hypertension_curvature_combined.png, main text) and
the LAD, LCx and RCA side by side (hypertension_curvature_arteries.png, appendix), written to --rows (default <OUT_DIR>/hypertension_curvature). Writes
hypertension_curvature.md in results/: aggregates only, counts 1-4 shown as <5, statistics only from
groups of MIN_CELL, medians only from QUARTILE_MIN (cgps_stats).
"""


PANELS = {"LAD": "LAD", "CX": "LCx", "RCA": "RCA", "avg": "tree average"}


GROUPS_HYPERTENSION = ("normotensive", "hypertension")


GROUP_LABEL_HYPERTENSION = {"normotensive": "Normotensive", "hypertension": "Long-standing hypertension"}


TITLE = {"LAD": "LAD", "CX": "LCx", "RCA": "RCA", "avg": "LAD, LCx and RCA combined"}


# shades of the thesis purple, light to dark (2026-12-10, user: no faint yellow dots; later that day "fix all of them":
# pink only for a second series in the Results)
# 2026-12-10 (user: "a couple more colours"): blue and magenta in place of the two purples
COLOR_HYPERTENSION = dict(zip(GROUPS_HYPERTENSION, (GREEN, BLUE)))  # the fourth and fifth thesis colours (2026-12-10)


HTN_SYS, HTN_DIA = 140, 90


NORMO_SYS, NORMO_DIA = 130, 85


COVARIATES = ("scan_age", "male", "clin_bsa")


# ---------------------------------------------------------------- groups

def visit_status(sys_, dia, med):
    """Per person at one visit: "hypertension" (sys >= 140 or dia >= 90 or treated), "normotensive" (untreated,
    sys < 130 and dia < 85), "borderline" (untreated, all known, in between) or "missing" (none of these)."""
    h = (sys_ >= HTN_SYS) | (dia >= HTN_DIA) | (med == 1)
    n = (med == 0) & (sys_ < NORMO_SYS) & (dia < NORMO_DIA)  # nan compares False: all three must be known
    known = (med == 0) & sys_.notna() & dia.notna()
    return pd.Series(np.select([h, n, known], ["hypertension", "normotensive", "borderline"], "missing"),
                     index=sys_.index, dtype=object)


def hypertension_group(bl, fu):
    """(group, reason) per person: long-standing hypertension, normotensive, or None with why it is left out.
    bl, fu: (sys mmHg, dia mmHg, antihypertensive 0/1) at each visit; the same rule at both (user, 2026-12-05)."""
    sb, sf = visit_status(*bl), visit_status(*fu)
    group = pd.Series(None, index=sb.index, dtype=object)
    for g in GROUPS_HYPERTENSION:
        group[(sb == g) & (sf == g)] = g
    reason = pd.Series("missing", index=sb.index, dtype=object)
    reason[(sb == "borderline") | (sf == "borderline")] = "borderline pressure at a visit"
    reason[((sb == "hypertension") & (sf == "normotensive")) | ((sb == "normotensive") & (sf == "hypertension"))] = \
        "status changed between the visits"
    reason[group.notna()] = "ok"
    return group, reason


# ---------------------------------------------------------------- statistics

def auc(x, y):
    """P(a hypertensive value > a normotensive one), ties count half: x hypertensive, y normotensive."""
    r = rankdata(np.r_[x, y])
    return (r[:len(x)].sum() - len(x) * (len(x) + 1) / 2) / (len(x) * len(y))


def auc_ci(x, y, boot=2000, seed=0):
    """(AUC, 95% bootstrap interval, each group resampled on its own)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    rng = np.random.default_rng(seed)
    b = [auc(rng.choice(x, len(x)), rng.choice(y, len(y))) for _ in range(boot)]
    return auc(x, y), (np.percentile(b, [2.5, 97.5]) if boot else (np.nan, np.nan))


def logistic(X, y, iters=50):
    """(beta, SE) of a logistic regression by Newton-Raphson; X holds the intercept column."""
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-X @ beta))
        H = X.T @ (X * (p * (1 - p))[:, None])
        step = np.linalg.solve(H, X.T @ (y - p))
        beta += step
        if np.abs(step).max() < 1e-10:
            break
    p = 1 / (1 + np.exp(-X @ beta))
    return beta, np.sqrt(np.diag(np.linalg.inv(X.T @ (X * (p * (1 - p))[:, None]))))


def adjusted_or(d, col):
    """OR per SD of d[col] for hypertension, adjusted for age, sex and BSA: (OR, lo, hi, one-sided p, n)."""
    d = d.dropna(subset=[col, *COVARIATES])
    if d["group"].nunique() < 2:
        return None
    z = (d[col] - d[col].mean()) / d[col].std(ddof=1)
    cov = [(d[c] - d[c].mean()) / (d[c].std(ddof=1) or 1) for c in COVARIATES]
    X = np.column_stack([np.ones(len(d)), z, *cov])
    beta, se = logistic(X, (d["group"] == "hypertension").to_numpy(float))
    b, s = beta[1], se[1]
    return np.exp(b), np.exp(b - 1.96 * s), np.exp(b + 1.96 * s), norm.sf(b / s), len(d)


def tree_average(R):
    """Column avg: the mean of the three artery values, each z-scored over the rows."""
    R = R.copy()
    for a in ARTERIES:
        R[f"z_{a}"] = (R[a] - R[a].mean()) / R[a].std(ddof=1)
    R["avg"] = R[[f"z_{a}" for a in ARTERIES]].mean(axis=1, skipna=False)
    return R


# ---------------------------------------------------------------- data run (server)

def run_hypertension(limit=None):
    """(flow, one row per participant with BL curvature: id, group, covariates, LAD, CX, RCA)."""
    from helpers import BL_PATH, FU_PATH, load, num, yes
    from helpers import CHORD, artery_curvature
    from helpers import graph, split

    bl, fu = (load(p).pipe(lambda df: df.assign(id=df["study_id"].map(helpers.norm_id)))
              .drop_duplicates("id").set_index("id") for p in (BL_PATH, FU_PATH))
    fu = fu.reindex(bl.index)
    clean = (num(bl["ct_cag_sis"]) == 0) & (num(bl["ct_cag_sss"]) == 0)
    group, reason = hypertension_group(
        *[(num(v["clin_bp_sys_mean"]), num(v["clin_bp_dia_mean"]), yes(v["med_antihypertensive_any"])) for v in (bl, fu)])

    flow = Counter()
    flow["BL participants"] = len(bl)
    flow["plaque-free at BL"] = int(clean.sum())
    have = helpers.tracer_ids(visit="BL")
    ids = sorted((i for i in bl.index[clean] if i in have), key=int)[:limit]
    flow["with BL tracer centerlines"] = len(ids)
    for r, n in reason[ids].value_counts().items():
        flow[f"left out: {r}" if r != "ok" else "in a hypertension group"] = n
    ids = [i for i in ids if pd.notna(group[i])]  # pandas may store the missing group as None or nan
    for g in GROUPS_HYPERTENSION:
        flow[f"  {g}"] = sum(group[i] == g for i in ids)

    cov = {c: num(bl[helpers.AGE_FALLBACK if c == "scan_age" and c not in bl else c]) for c in COVARIATES}
    rows, fails = [], Counter()
    for pid in ids:
        row = {"id": pid, "group": group[pid], **{c: v.get(pid) for c, v in cov.items()}}
        try:
            arts = split(*graph(helpers.tracer_tree(pid, visit="BL")), roots=helpers.tracer_ostia(pid, visit="BL"))
            T = {a: artery_curvature(Y, s, (0.0, end), CHORD)[0] for a, (_, _, end, _, Y, s) in arts.items()}
        except Exception as ex:  # noqa: BLE001 - counted
            fails[f"error:{type(ex).__name__}"] += 1
            T = {}
        rows.append(row | {a: T.get(a, np.nan) for a in ARTERIES})
    for r, n in fails.items():
        flow[f"BL trees that could not be divided ({r})"] = n
    return flow, tree_average(pd.DataFrame(rows))


# ---------------------------------------------------------------- report

def report_hypertension(flow, R, boot=2000):
    from helpers import MIN_CELL, QUARTILE_MIN, count

    def fmt(x, nd=3):
        return "-" if x is None or not np.isfinite(x) else f"{x:.{nd}g}"

    def mediqr(x):
        return f"{fmt(np.median(x))} ({fmt(np.percentile(x, 25))}-{fmt(np.percentile(x, 75))})" \
            if len(x) >= QUARTILE_MIN else ""

    L = ["# Curvature by long-standing hypertension: known-groups check (hypertension_curvature.py)\n",
         ("Plaque-free baseline cohort, BL tracer curvature (whole-artery mean, 1/mm; tree average in z units). "
          f"Long-standing hypertension: sys >= {HTN_SYS} or dia >= {HTN_DIA} or antihypertensive, at both BL and "
          f"FU. Normotensive: no antihypertensive, sys < {NORMO_SYS} and dia < {NORMO_DIA}, at both BL and FU. "
          "Expected before the run: higher curvature with hypertension (OR > 1, "
          f"AUC > 0.5). Primary: BL tree average. Counts 1-4 shown as <5; statistics only from {MIN_CELL} per "
          "group.\n"),
         "## Flow\n", "| step | participants |", "|---|---|"]
    L += [f"| {k} | {count(v)} |" for k, v in flow.items()]

    L += ["\n## Curvature by group\n",
          "| panel | n normo | n hyp | median (IQR) normo | median (IQR) hyp | AUC (95% CI) | "
          "OR per SD, adj. (95% CI) | one-sided p |",
          "|---|---|---|---|---|---|---|---|"]
    for col, name in PANELS.items():
        x = R.loc[R["group"] == "hypertension", col].dropna().to_numpy(float)
        y = R.loc[R["group"] == "normotensive", col].dropna().to_numpy(float)
        lead = f"| {name}{' (primary)' if col == 'avg' else ''} | {count(len(y))} | {count(len(x))} |"
        if min(len(x), len(y)) < MIN_CELL:
            L.append(lead + " | | | | |")
            continue
        a, (lo, hi) = auc_ci(x, y, boot)
        o = adjusted_or(R, col)
        ors = f"{fmt(o[0])} ({fmt(o[1])}-{fmt(o[2])}) | {o[3]:.2g}" if o else " | "
        L.append(f"{lead} {mediqr(y)} | {mediqr(x)} | {fmt(a)} ({fmt(lo)}-{fmt(hi)}) | {ors} |")
    L += ["", "OR per SD of the panel's curvature over the people in the model, adjusted for age, sex and BSA; "
              "the p is one-sided (OR > 1) and is a test only in the primary row."]

    return "\n".join(L) + "\n"


# ---------------------------------------------------------------- plots

def p_text(p):
    """One-sided p for a figure: two significant digits, a power of ten below 0.001."""
    if p >= 0.001:
        return f"one-sided $p$ = {p:.2g}"
    m, e = f"{p:.1e}".split("e")
    return rf"one-sided $p$ = ${m} \times 10^{{{int(e)}}}$"


def thesis_rc_hypertension():
    """Fonts of the thesis figures (as Thesis_coronary/content/methodology/figures/curvature_steps_figure.py)."""
    import matplotlib as mpl
    mpl.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                         "axes.unicode_minus": False, "axes.formatter.use_mathtext": True, "font.size": 9,
                         "text.color": INK, "pdf.fonttype": 42})


def dot_alpha(n):
    """Lighter dots in a large group, so they do not merge into one block (2026-12-10, user: clearer figures)."""
    return 0.7 if n <= 500 else 0.5


def panel_hypertension(ax, R, col):
    """One panel: BL curvature by group, the median and IQR beside each group, the one-sided p of the adjusted OR."""
    d = R[R[col].notna()]
    rng = np.random.default_rng(0)
    scale = 1.0 if col == "avg" else DEG_PER_MM  # single arteries in degrees per mm (2026-12-26)
    for i, g in enumerate(GROUPS_HYPERTENSION):
        dg = d[d["group"] == g]
        v = scale * dg[col]
        x = i + rng.uniform(-0.18, 0.18, len(dg))
        ax.scatter(x, v, s=6, alpha=dot_alpha(len(dg)), color=COLOR_HYPERTENSION[g], linewidths=0)
        if len(dg) >= 2:
            q1, med, q3 = np.percentile(v, [25, 50, 75])
            ax.errorbar(i + 0.32, med, yerr=[[med - q1], [q3 - med]], fmt="o", color=INK, ms=4, capsize=2, lw=1.0)
    short = {"normotensive": "Normotensive", "hypertension": "Hypertension"}  # narrow panels; the caption says long-standing
    ax.set_xticks(range(len(GROUPS_HYPERTENSION)), [f"{short[g]}\n($n$ = {int((d['group'] == g).sum())})" for g in GROUPS_HYPERTENSION])
    ax.set_xlim(-0.6, len(GROUPS_HYPERTENSION) - 0.4)
    ax.set_ylabel("Mean curvature (SD units)" if col == "avg" else "Mean curvature (degrees/mm)", fontsize=8,
                  color=INK2)
    # 2026-12-10 (user: results figures restyled): no title or grid; the artery is named only in the per-artery figure
    o = adjusted_or(d, col)
    label = ("" if col == "avg" else TITLE[col] + ", ") + (p_text(o[3]) if o else "")
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.15 * (hi - lo))  # room for the label above the dots
    if label:
        ax.text(0.97, 0.97, label, transform=ax.transAxes, ha="right", va="top", fontsize=7.5,
                color=INK, bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.0))
    helpers.style(ax)


def plot_hypertension(R, folder):
    """hypertension_curvature_combined (main text, half the text width, beside the dominance panel) and
    hypertension_curvature_arteries (appendix, the LAD, LCx and RCA side by side), each .pdf and .png."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(helpers.FIG_W / 2, 2.6), constrained_layout=True)
    panel_hypertension(ax, R, "avg")
    out = helpers.save(fig, folder / "hypertension_curvature_combined")
    fig, axes = plt.subplots(1, len(ARTERIES), figsize=(helpers.FIG_W, 2.6), constrained_layout=True)
    for ax, col in zip(axes, ARTERIES):
        panel_hypertension(ax, R, col)
    return out + helpers.save(fig, folder / "hypertension_curvature_arteries")


# ---------------------------------------------------------------- checks

def check_hypertension():
    """Known answers on synthetic numbers."""
    st = visit_status(pd.Series([150, 120, 120, 135, 120, np.nan]), pd.Series([80, 95, 70, 70, 70, 70]),
                      pd.Series([0, 0, 0, 0, 1, 0]))
    assert list(st) == ["hypertension", "hypertension", "normotensive", "borderline", "hypertension", "missing"], list(st)
    S = lambda *x: pd.Series(x, dtype=float)  # noqa: E731
    bl = (S(150, 120, 135, 120, 120, np.nan, 125), S(80, 70, 80, 70, 95, np.nan, 80), S(0, 0, 0, 0, 0, np.nan, 0))
    fu = (S(145, 125, 120, 150, 120, 150, 125), S(80, 80, 70, 80, 70, 80, 80), S(0, 0, 0, 0, 0, 0, np.nan))
    g, r = hypertension_group(bl, fu)
    assert [None if pd.isna(v) else v for v in g] == ["hypertension", "normotensive", None, None, None, None, None], list(g)
    assert list(r) == ["ok", "ok", "borderline pressure at a visit", "status changed between the visits",
                       "status changed between the visits", "missing", "missing"], list(r)
    g, r = hypertension_group(bl, (S(145, 135, 120, 150, 120, 150, 125),) + fu[1:])
    assert pd.isna(g[1]) and r[1] == "borderline pressure at a visit", (g[1], r[1])  # normotensive needs < 130 at FU

    assert auc([2, 3], [0, 1]) == 1 and auc([1], [1]) == 0.5
    rng = np.random.default_rng(1)
    n = 1500
    age, male, bsa = rng.normal(60, 8, n), rng.integers(0, 2, n), rng.normal(1.9, 0.2, n)
    k = rng.normal(0, 1, n)
    p = 1 / (1 + np.exp(-(-0.3 + 0.5 * k + 0.04 * (age - 60))))
    D = pd.DataFrame({"group": np.where(rng.random(n) < p, "hypertension", "normotensive"), "k": k,
                      "scan_age": age, "male": male, "clin_bsa": bsa})
    o = adjusted_or(D, "k")
    assert o[1] < np.exp(0.5) < o[2] and o[3] < 0.001, o

    R = pd.DataFrame({"id": [str(i) for i in range(80)],
                      "group": ["hypertension"] * 30 + ["normotensive"] * 50,
                      "LAD": rng.normal(0.1, 0.02, 80), "CX": rng.normal(0.1, 0.02, 80),
                      "RCA": rng.normal(0.1, 0.02, 80), "scan_age": 60.0, "male": 1.0, "clin_bsa": 1.9})
    R.loc[3, "RCA"] = np.nan
    R = tree_average(R)
    assert np.isnan(R.loc[3, "avg"]) and abs(R["z_LAD"].mean()) < 1e-12
    R["scan_age"] += rng.normal(0, 5, 80)
    R["male"] = rng.integers(0, 2, 80).astype(float)
    R["clin_bsa"] += rng.normal(0, 0.2, 80)
    text = report_hypertension(Counter({"BL participants": 80, "small": 3}), R, 200)
    assert "| small | <5 |" in text and "| tree average (primary)" in text, text
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        files = plot_hypertension(R, tmp)
        assert len(files) == 4 and all(f.stat().st_size > 0 for f in files)
    print("hypertension_curvature: all checks passed")


def main_hypertension():
    ap = argparse.ArgumentParser(description=DOC_HYPERTENSION, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "hypertension_curvature.md"))
    ap.add_argument("--rows", default=None, help="folder for the plots")
    args = ap.parse_args()
    if args.check:
        check_hypertension()
        return
    from helpers import OUT_DIR

    flow, R = run_hypertension(args.limit)
    text = report_hypertension(flow, R, args.boot)
    Path(args.out).write_text(text, encoding="utf-8")
    files = plot_hypertension(R, args.rows or Path(OUT_DIR) / "hypertension_curvature")
    print(text)
    print(f"written to {args.out}; plots in {files[0].parent}")


# ====================================================================================================
# dominance: was CGPS_data/thesis_final/dominance_check.py
# ====================================================================================================

DOC_DOMINANCE = """Known-groups check of the daughter asymmetry: does a = ln(D_LCx / D_LAD) differ by coronary dominance as anatomy
says it should?

    python CGPS_data/thesis_final/s03_reliability.py dominance [--cohort clean|all] [--limit N] [--boot 2000] [--out MD]
                                                     [--workers 8] [--from-rows]
    python CGPS_data/thesis_final/s03_reliability.py dominance --check   # synthetic numbers, needs no data

Speed (2026-11-25): the participants run in parallel (--workers, 1 = no pool), and the rows of the run are saved
in --rows (dominance_rows_<cohort>.csv with ids, and the flow as .json; individual data, they stay on the server),
so --from-rows redoes the report and the plot without reading the meshes again.

The check needs no reference: it asks whether the cohort feature carries the one difference that is known in
advance. In a left-dominant heart the LCx supplies the inferior wall and the posterior descending artery, so it is
larger than in a right-dominant heart, and a is higher. Set 2026-11-20, before the tracer cohort is linked to the
outcome; it reads only baseline dominance and the sheet columns of the clean-baseline definition.

Expected (written before the run):
  primary    mean a is higher in left-dominant than in right-dominant hearts (difference left - right > 0).
  secondary  co-dominant hearts lie between the two; the difference comes mainly from D_LCx, not from D_LAD.
A difference in the expected direction supports that the tracer asymmetry measures the size of the daughters. It
does not show that it measures them accurately: an error that differs by dominance could give the same result.

Cohort: the plaque-free baseline (ct_cag_sis == 0 and ct_cag_sss == 0, CGPS_data/CLAUDE.md), the participants the
model uses, with the pruned tracer centerlines and the tracer lumen surface. --cohort all uses every participant
with tracer files and adds the primary row by baseline plaque (plaque narrows the lumen, so a diameter can
reflect disease as well as dominance). Every value is the cohort's own: helpers.tree_asymmetry on the tracer tree and its own
lumen surface, roots from helpers.tracer_ostia, as in s03_reliability.tree_features. Dominance is ct_cag_dominance
(BL), grouped by its first letter (r right, l left, c or b co-dominant); the raw levels are listed in the report.

Statistics: per group n, mean, SD and median of a, |a|, D_LAD and D_LCx, and how many in the group have no
asymmetry (the tracer's missingness may differ by dominance). Primary: mean a left - right, 95% interval from a
bootstrap over participants within each group, and a one-sided permutation test of left > right (group labels
shuffled; user, 2026-11-25, as in the plot). The difference is also given in
units of the SD of a over all participants with a value, the scale of the model feature.

Plot (one dot per participant, allowed off the server: user, 2026-11-25; thesis colours): a by dominance group
with each group's median and interquartile range, the line a = 0, and the one-sided permutation p of left - right
(expected > 0). One panel (2026-11-25); the D_LCx-against-D_LAD panel was dropped. With --cohort all the participants
with plaque at baseline are hollow. Written to --rows (default <OUT_DIR>/dominance_check).

Writes dominance_check.md in results/: aggregates only, counts 1-4 shown as <5, statistics only from groups
of MIN_CELL, medians only from QUARTILE_MIN (cgps_stats).
"""


GROUPS_DOMINANCE = ("right", "left", "co-dominant")


ORDER = ("right", "co-dominant", "left")


GROUP_LABEL_DOMINANCE = {"right": "Right-dominant", "co-dominant": "Co-dominant", "left": "Left-dominant"}


# right-dominant in the RCA colour, left-dominant in the LCx colour (artery_colours), co-dominant light blue
# (2026-12-10, user: "a couple more colours"; were three shades of purple)
# yellow, pink and purple of the thesis, darkened as for the arteries (2026-12-10, user: "use thesis color")
COLOR_DOMINANCE = dict(zip(ORDER, (artery_colours()["RCA"], artery_colours()["CX"], artery_colours()["LAD"])))


COLS = (("asym", "a = ln(D_LCx / D_LAD)", ""), ("abs", "abs(a)", ""), ("D_LAD", "D_LAD", "mm"), ("D_CX", "D_LCx", "mm"))


def diff_ci(x, y, boot=2000, seed=0):
    """(mean(x) - mean(y), 95% bootstrap interval with each group resampled on its own, one-sided permutation p for
    mean(x) > mean(y) from as many relabellings as bootstrap samples: (1 + #permuted difference >= d) / (1 + boot))."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    d = x.mean() - y.mean()
    rng = np.random.default_rng(seed)
    b = [rng.choice(x, len(x)).mean() - rng.choice(y, len(y)).mean() for _ in range(boot)]
    lo, hi = np.percentile(b, [2.5, 97.5]) if boot else (np.nan, np.nan)
    z, n = np.r_[x, y], len(x)
    perm = [(q := rng.permutation(z))[:n].mean() - q[n:].mean() for _ in range(boot)]
    return d, (lo, hi), (1 + sum(v >= d for v in perm)) / (1 + boot)


# ---------------------------------------------------------------- data run (server)

def participant(pid):
    """The asymmetry of one participant (dict of daughter_ratio.tree_asymmetry, or only a reason); one task of the pool."""
    from helpers import surface, tree_asymmetry

    f = helpers.tracer_lumen(pid)
    if not f.exists():
        return {"reason": "no lumen surface"}
    try:
        return tree_asymmetry(helpers.tracer_tree(pid), surface(f), helpers.tracer_ostia(pid))
    except Exception as ex:  # noqa: BLE001 - counted
        return {"reason": f"error:{type(ex).__name__}"}


def run_dominance(cohort="clean", limit=None, workers=1):
    """(flow, one row per participant with a tracer pair: id, dominance group, plaque_free, asym, D_LAD, D_CX, reason, raw levels)."""
    from helpers import BL_PATH, load, num

    bl = load(BL_PATH)
    bl = bl.assign(id=bl["study_id"].map(helpers.norm_id)).drop_duplicates("id").set_index("id")
    group, raw = helpers.dominance_group(bl["ct_cag_dominance"])
    clean = (num(bl["ct_cag_sis"]) == 0) & (num(bl["ct_cag_sss"]) == 0)
    keep = clean if cohort == "clean" else pd.Series(True, index=bl.index)

    flow = Counter()
    flow["BL participants"] = len(bl)
    flow["in the cohort" if cohort == "clean" else "all"] = int(keep.sum())
    have = helpers.tracer_ids()
    ids = sorted((i for i in bl.index[keep] if i in have), key=int)[:limit]
    flow["with tracer centerlines"] = len(ids)
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            results = pool.map(participant, ids, chunksize=4)  # in the order of ids
    else:
        results = [participant(pid) for pid in ids]
    rows = [{"id": pid, "group": group.get(pid), "raw": raw.get(pid), "plaque_free": bool(clean.get(pid))} | res
            for pid, res in zip(ids, results)]
    return flow, pd.DataFrame(rows)


def save_rows(flow, R, folder, cohort):
    """The rows and flow of a run, for --from-rows (individual data: only on the server)."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    R.to_csv(folder / f"dominance_rows_{cohort}.csv", index=False)
    (folder / f"dominance_flow_{cohort}.json").write_text(json.dumps(dict(flow)), encoding="utf-8")


def load_rows(folder, cohort):
    """(flow, rows) saved by save_rows."""
    folder = Path(folder)
    R = pd.read_csv(folder / f"dominance_rows_{cohort}.csv", dtype={"id": str, "raw": str})
    return Counter(json.loads((folder / f"dominance_flow_{cohort}.json").read_text(encoding="utf-8"))), R


# ---------------------------------------------------------------- report

def report_dominance(flow, R, cohort, boot):
    from helpers import MIN_CELL, QUARTILE_MIN, count, count_of

    def fmt(x, nd=3):
        return "-" if x is None or not np.isfinite(x) else f"{x:.{nd}g}"

    R = R.copy()
    for c in ("asym", "D_LAD", "D_CX"):
        R[c] = pd.to_numeric(R[c], errors="coerce") if c in R else np.nan
    R["abs"] = R["asym"].abs()
    ok = R[R["asym"].notna()]
    sd_all = ok["asym"].std(ddof=1) if len(ok) >= MIN_CELL else np.nan

    L = ["# Asymmetry by coronary dominance: known-groups check (dominance_check.py)\n",
         (f"Cohort: {'plaque-free baseline' if cohort == 'clean' else 'all participants with tracer files'}. "
          "Tracer asymmetry a = ln(D_LCx / D_LAD) from the tracer tree and its own lumen surface, as in the cohort. "
          "Expected before the run: a higher in left- than in right-dominant hearts; co-dominant between; the "
          f"difference mainly from D_LCx. Counts 1-4 shown as <5; statistics only from {MIN_CELL} participants.\n"),
         "## Flow\n", "| step | participants |", "|---|---|"]
    L += [f"| {k} | {count(v)} |" for k, v in flow.items()]
    L += [f"| with an asymmetry | {count(len(ok))} |", ""]

    L += ["## ct_cag_dominance levels (participants with tracer centerlines)\n", "| level | group | participants |",
          "|---|---|---|"]
    for lev, n in R["raw"].fillna("(missing)").value_counts().items():
        L.append(f"| {lev} | {helpers.FIRST.get(str(lev)[:1], '-') if lev != '(missing)' else '-'} | {count(n)} |")

    L += ["\n## Missing asymmetry by group\n", "| group | with tracer centerlines | with an asymmetry |", "|---|---|---|"]
    for g in GROUPS_DOMINANCE:
        d = R[R["group"] == g]
        n, k = len(d), int(d["asym"].notna().sum())
        L.append(f"| {g} | {count(n)} | {count_of(k, n)}" + (f" ({100 * k / n:.0f}%)" if n >= MIN_CELL else "") + " |")
    reasons = R.loc[R["asym"].isna(), "reason"].fillna("unknown").value_counts()
    L += ["", "Reasons for no asymmetry (all groups): " + (", ".join(f"{r} {count(n)}" for r, n in reasons.items()) or "none"), ""]

    L += ["## Per group\n", "| group | feature | n | mean | SD | median | unit |", "|---|---|---|---|---|---|---|"]
    for g in GROUPS_DOMINANCE:
        d = ok[ok["group"] == g]
        for c, name, unit in COLS:
            x = d[c].dropna().to_numpy(float)
            if len(x) < MIN_CELL:
                L.append(f"| {g} | {name} | {count(len(x))} | | | | {unit} |")
                continue
            med = np.median(x) if len(x) >= QUARTILE_MIN else None
            L.append(f"| {g} | {name} | {len(x)} | {fmt(x.mean())} | {fmt(x.std(ddof=1))} | {fmt(med)} | {unit} |")

    L += ["\n## Primary: left - right\n", "| feature | left | right | difference (95% CI) | one-sided p (left > right) | difference / SD of a |",
          "|---|---|---|---|---|---|"]
    for c, name, unit in COLS:
        x = ok.loc[ok["group"] == "left", c].dropna().to_numpy(float)
        y = ok.loc[ok["group"] == "right", c].dropna().to_numpy(float)
        if min(len(x), len(y)) < MIN_CELL:
            L.append(f"| {name} | {count(len(x))} | {count(len(y))} | | | |")
            continue
        d, (lo, hi), p = diff_ci(x, y, boot)
        std = fmt(d / sd_all, 2) if c == "asym" else ""
        L.append(f"| {name} | {len(x)} | {len(y)} | {fmt(d)} ({fmt(lo)} to {fmt(hi)}) {unit} | {p:.2g} | {std} |")
    L += ["", ("Primary row: a. The expected direction is a positive difference. The diameters show which daughter "
               "carries it; abs(a), the model feature, has no expected direction (left dominance can make the "
               "daughters more or less unequal). The p is one-sided (left > right) in every row and a test only in the "
               "primary row.")]

    if "plaque_free" in ok and ok["plaque_free"].nunique() > 1:  # --cohort all: the primary row by baseline plaque
        L += ["\n## a, left - right, by baseline plaque\n",
              ("Plaque at the bifurcation narrows the lumen, so in participants with plaque a diameter can reflect "
               "disease as well as dominance. Same statistics as the primary row.\n"),
              "| participants | left | right | difference (95% CI) | one-sided p (left > right) | difference / SD of a |",
              "|---|---|---|---|---|---|"]
        for name, sub in (("all", ok), ("plaque-free", ok[ok["plaque_free"].astype(bool)]),
                          ("plaque at baseline", ok[~ok["plaque_free"].astype(bool)])):
            x = sub.loc[sub["group"] == "left", "asym"].to_numpy(float)
            y = sub.loc[sub["group"] == "right", "asym"].to_numpy(float)
            if min(len(x), len(y)) < MIN_CELL:
                L.append(f"| {name} | {count(len(x))} | {count(len(y))} | | | |")
                continue
            d, (lo, hi), p = diff_ci(x, y, boot)
            L.append(f"| {name} | {len(x)} | {len(y)} | {fmt(d)} ({fmt(lo)} to {fmt(hi)}) | {p:.2g} | {fmt(d / sd_all, 2)} |")
    return "\n".join(L) + "\n"


def plot_dominance(R, stem, boot=2000):
    """Strip plot of a by dominance group (median and interquartile range beside each group, as in
    hypertension_curvature.py) with the one-sided permutation p of mean a left - right; stem.pdf and .png. One panel
    since 2026-11-25 (user). 2026-12-10 (user: results figures restyled): half the text width, beside the hypertension
    panel; no title or grid."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    R = R.copy()
    R["asym"] = pd.to_numeric(R["asym"], errors="coerce") if "asym" in R else np.nan
    ok = R[R["asym"].notna() & R["group"].isin(GROUPS_DOMINANCE)]
    free = ok["plaque_free"].astype(bool) if "plaque_free" in ok else pd.Series(True, index=ok.index)
    split = free.nunique() > 1
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(helpers.FIG_W / 2, 2.6), constrained_layout=True)
    for i, g in enumerate(ORDER):
        d, f = ok[ok["group"] == g], free[ok["group"] == g]
        x = i + rng.uniform(-0.18, 0.18, len(d))
        for m, hollow in ((f, False), (~f, True)):
            if m.any():
                ax.scatter(x[m.to_numpy()], d.loc[m, "asym"], s=6, alpha=dot_alpha(len(d)), linewidths=0.6,
                           facecolors="none" if hollow else COLOR_DOMINANCE[g], edgecolors=COLOR_DOMINANCE[g])
        if len(d) >= 2:
            q1, med, q3 = np.percentile(d["asym"].to_numpy(float), [25, 50, 75])
            ax.errorbar(i + 0.32, med, yerr=[[med - q1], [q3 - med]], fmt="o", color=INK, ms=4, capsize=2, lw=1.0)
    ax.axhline(0, color=INK2, lw=0.7, ls="--")
    short = {"right": "Right", "co-dominant": "Co-dominant", "left": "Left"}  # half-width panel; the caption says dominance
    ax.set_xticks(range(len(ORDER)), [f"{short[g]}\n($n$ = {int((ok['group'] == g).sum())})" for g in ORDER])
    ax.set_xlim(-0.6, len(ORDER) - 0.4)
    ax.set_ylabel(r"$a = \ln(D_{\mathrm{LCx}} / D_{\mathrm{LAD}})$", fontsize=8, color=INK2)  # cmr10 has no underscore
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.12 * (hi - lo))  # room for the p above the dots
    x, y = (ok.loc[ok["group"] == g, "asym"].to_numpy(float) for g in ("left", "right"))
    if min(len(x), len(y)) >= 2:
        ax.text(0.03, 0.97, "Left vs right, " + p_text(diff_ci(x, y, boot)[2]), transform=ax.transAxes,
                ha="left", va="top", fontsize=7.5, color=INK,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.0))
    if split:
        ax.scatter([], [], s=6, facecolors="none", edgecolors=INK2, label="hollow: plaque at baseline")
        ax.legend(frameon=False, fontsize=7, loc="lower right")
    helpers.style(ax)
    return helpers.save(fig, Path(stem))


# ---------------------------------------------------------------- checks

def check_dominance():
    """Known answers on synthetic numbers."""
    s = pd.Series(["Right", " left ", "Co-dominant", "balanced", None, "unknown"])
    g, _ = helpers.dominance_group(s)
    assert list(g.iloc[:4]) == ["right", "left", "co-dominant", "co-dominant"] and g.iloc[4:].isna().all(), list(g)

    rng = np.random.default_rng(1)
    x, y = rng.normal(0.2, 0.15, 400), rng.normal(-0.1, 0.15, 4000)
    d, (lo, hi), p = diff_ci(x, y, 500)
    assert abs(d - 0.3) < 0.03 and lo < 0.3 < hi and p < 0.01, (d, lo, hi, p)
    assert diff_ci(y, x, 500)[2] > 0.99  # one-sided: the wrong direction gives p near 1
    d, (lo, hi), p = diff_ci(rng.normal(0, 0.15, 400), rng.normal(0, 0.15, 400), 500)
    assert lo < 0 < hi, (d, lo, hi)

    R = pd.DataFrame({"id": [str(i) for i in range(60)], "group": ["right"] * 40 + ["left"] * 12 + ["co-dominant"] * 8,
                      "raw": ["right"] * 40 + ["left"] * 12 + ["co-dominant"] * 8,
                      "asym": np.r_[rng.normal(-0.1, 0.1, 40), rng.normal(0.2, 0.1, 12), [np.nan] * 8],
                      "D_LAD": 3.5, "D_CX": 3.2, "reason": ["ok"] * 52 + ["no shared O"] * 8})
    text = report_dominance(Counter({"BL participants": 60}), R, "clean", 200)
    assert "## Primary: left - right" in text and "| co-dominant | 8 | <5 |" not in text, text
    assert "by baseline plaque" not in text
    R["plaque_free"] = np.arange(60) % 2 == 0
    text_all = report_dominance(Counter({"BL participants": 60}), R, "all", 200)
    assert "| plaque-free | 6 | 20 |" in text_all and "| plaque at baseline | 6 | 20 |" in text_all, text_all
    assert "| co-dominant | 8 | 0 (0%) |" in text and "| left | 12 | hidden (100%) |" in text, text
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        assert all(f.stat().st_size > 0 for f in plot_dominance(R, Path(tmp) / "p", 100))
        flow = Counter({"BL participants": 60, "with tracer centerlines": 60})
        R.loc[0, "raw"] = None
        save_rows(flow, R, tmp, "all")
        flow2, R2 = load_rows(tmp, "all")
        assert flow2 == flow and report_dominance(flow2, R2, "all", 200) == report_dominance(flow, R, "all", 200), "rows round trip"
    print("dominance_check: all checks passed")


def main_dominance():
    ap = argparse.ArgumentParser(description=DOC_DOMINANCE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--cohort", choices=("clean", "all"), default="clean")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "dominance_check.md"))
    ap.add_argument("--rows", default=None, help="folder for the plot and the saved rows")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants (1: no pool)")
    ap.add_argument("--from-rows", action="store_true", help="report and plot from the rows of an earlier run")
    args = ap.parse_args()
    if args.check:
        check_dominance()
        return
    from helpers import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "dominance_check")
    if args.from_rows:
        flow, R = load_rows(rows, args.cohort)
    else:
        flow, R = run_dominance(args.cohort, args.limit, args.workers)
        save_rows(flow, R, rows, args.cohort)
    text = report_dominance(flow, R, args.cohort, args.boot)
    Path(args.out).write_text(text, encoding="utf-8")
    files = plot_dominance(R, rows / f"dominance_scatter_{args.cohort}", args.boot)
    print(text)
    print(f"written to {args.out}; plot in {files[0]}")


# ====================================================================================================
# command line
# ====================================================================================================

COMMANDS = {
    "medis": main_medis,
    "curvature_view": main_curvature_view,
    "bifurcation_view": main_bifurcation_view,
    "asymmetry_view": main_asymmetry_view,
    "medis_figures": main_medis_figures,
    "hypertension": main_hypertension,
    "dominance": main_dominance,
}
CHECKS = ("medis", "hypertension", "dominance")  # the commands with a --check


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
