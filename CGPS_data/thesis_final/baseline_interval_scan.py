"""Where along each segment does the first FPCA component differ between plaque-free participants and those with plaque
at baseline? A scan over sub-intervals of every segment.

    python CGPS_data/thesis_final/baseline_interval_scan.py [--rows DIR] [--min-length 10] [--out MD]
    python CGPS_data/thesis_final/baseline_interval_scan.py --check   # synthetic profiles, needs no data

Written 2026-12-05 (user: "make code that finds association, don't care about cherry picking, it will be used to look
at a difference in this specific area in the 10 year ahead. try different interval ... in each segment return all
where the first component in these segment vary significantly between obstructive and plaque free"). Plan
hashed-toasting-wren.

A deliberate search, cherry picking accepted: it picks a region for a later look, it does not test one. BL data only:
the BL plaque groups and the BL geometry; no FU scan and no plaque outcome are read. The plaque-free group is the same
cohort as the prospective analysis, so a region chosen here must be written down (root CLAUDE.md, dated) before the
FU outcome is linked for it, and its follow-up test is an added test, not one of the prespecified ones.

Design:
  rows        the profiles and boundaries that baseline_plaque_geometry.py saved (--rows, default
              <OUT_DIR>/baseline_plaque_geometry; profiles.csv, boundaries.csv).
  groups      per segment s, as baseline_plaque_geometry part 3: plaque-free (BL ct_cag_sis == 0 and ct_cag_sss == 0)
              against plaque in s, for both definitions of KINDS (obstructive: moderate or worse; any: minimal or
              worse), with BL tracer files and the six risk factors (baseline_plaque_geometry.groups, group_of).
  intervals   INTERVALS, fractions of the segment's arc length: the whole segment, halves, thirds, quarters and the
              middle half (11). The segment's profile points inside the interval are put on the 50-point grid
              (profile_extremes_3d.segment_grids, the gridding of Methods 05) and each curve minus its own mean. A cut
              curve shorter than --min-length mm (default 10, the rule of Methods 05) or with fewer than five points
              is left out, so short intervals keep fewer participants; n is reported per cell.
  test        baseline_plaque_geometry.score_test with k = 1: one FPCA over both groups (component 1, sign positive
              at the interval's start), logistic regression plaque ~ the six risk factors + the interval's average
              curvature (+ the first score); LR test q = 1, OR per SD of the score, each group's mean score. A cell
              with fewer than baseline_plaque_geometry.FPCA_MIN curves in a group is not tested.
  report      every cell sorted by p, then the hits (p < 0.05). For information only, not used to filter: the
              Benjamini-Hochberg q over the tested cells of the definition and whether p passes Bonferroni over them.
              An OR above 1 means a higher score goes with plaque: more bending at the interval's start and less where
              the component is negative (read the shape with profile_extremes_3d.py --quantiles).

Junctions (2026-12-05, user: "yes add the junction interval test", after the pRCA and mRCA first scores pointed in
opposite directions, both towards their shared boundary): for each artery and each of its two segment boundaries
(proximal/mid, mid/distal), an interval across the boundary, the last fraction f of the upper segment and the first f
of the lower one (f = 1/4, 1/3, 1/2, JUNCTION_FRACS), put on the grid with the boundary at t = 0.5 (piecewise linear
in arc length) and each curve minus its own mean. Groups: plaque-free against plaque in either adjoining segment. The
same first-score test. Boundary position: the boundary's arc length as a fraction of the artery's traced length (the
landmark the segments are cut at), per group mean (SD) and the adjusted OR per SD with LR p (logistic regression on
the six risk factors), since a boundary placed differently with plaque would shift bends between the segments by
itself.

Writes baseline_interval_scan.md and baseline_interval_scan_any.md next to this script (aggregates only, counts 1-4
as <5) and the heat maps baseline_interval_scan[_any].pdf in --rows: segments as rows, intervals as columns, colour
-log10 p signed by the direction of the OR, hits outlined.
"""
import argparse
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # the shared modules in CGPS_data/
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))
import baseline_plaque_geometry as bpg  # noqa: E402
import cohort_tables as ct  # noqa: E402
import curvature_covariates as cc  # noqa: E402
import fpca_options as fo  # noqa: E402
import profile_extremes_3d as pe  # noqa: E402
from figure_colours import INK, INK2, diverging_cmap  # noqa: E402

INTERVALS = (("whole", 0.0, 1.0), ("first half", 0.0, 0.5), ("last half", 0.5, 1.0),
             ("first third", 0.0, 1 / 3), ("middle third", 1 / 3, 2 / 3), ("last third", 2 / 3, 1.0),
             ("first quarter", 0.0, 0.25), ("second quarter", 0.25, 0.5), ("third quarter", 0.5, 0.75),
             ("last quarter", 0.75, 1.0), ("middle half", 0.25, 0.75))
ALPHA = 0.05
JUNCTION_FRACS = (("quarter", 0.25), ("third", 1 / 3), ("half", 0.5))
JUNCTIONS = ((0, "proximal/mid"), (1, "mid/distal"))  # boundary pm, md


# ---------------------------------------------------------------- scan (pure, tested by --check)

def scan(by_art, D, min_length=cc.MIN_LENGTH):
    """One row per segment and interval: n of each group, FVE of component 1, mean scores, OR and p."""
    rows = []
    for a in ct.ARTERIES:
        for part, seg in enumerate(ct.NAMES[a]):
            y_all = bpg.group_of(D, (seg,))
            for label, lo, hi in INTERVALS:
                ids, X = pe.segment_grids(by_art.get(a, []), part, 0.0, (lo, hi), min_length)
                y = y_all.reindex([str(i) for i in ids]).to_numpy(float)
                keep = ~np.isnan(y)
                n0, n1 = int((y[keep] == 0).sum()), int((y[keep] == 1).sum())
                row = {"seg": seg, "interval": label, "lo": lo, "hi": hi, "n0": n0, "n1": n1}
                if min(n0, n1) >= bpg.FPCA_MIN:
                    r = bpg.score_test(X[keep], y[keep], D.loc[[str(i) for i, k in zip(ids, keep) if k]], k=1)
                    row |= {"fve": r["fve"][0], "b": r["b"][0], "se": r["se"][0], "p": r["p"],
                            "m0": r["means"][0][0][1], "m1": r["means"][1][0][1]}
                rows.append(row)
    S = pd.DataFrame(rows)
    for c in ("fve", "b", "se", "p", "m0", "m1"):
        if c not in S:
            S[c] = np.nan
    tested = S["p"].notna()
    m = int(tested.sum())
    S["q"] = np.nan
    if m:
        p = S.loc[tested, "p"].to_numpy()
        o = np.argsort(p)
        q = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]
        S.loc[S.index[tested][o], "q"] = np.minimum(q, 1.0)
    S["bonferroni"] = S["p"] < ALPHA / max(m, 1)
    return S


def junction_grids(profiles, junction, frac, min_length=cc.MIN_LENGTH):
    """(ids, grid matrix) of the interval across boundary junction (0: pm, 1: md): the last frac of the upper segment
    and the first frac of the lower one, on the grid with the boundary at t = 0.5, each curve minus nothing yet."""
    ids, rows = [], []
    for pos, kappa, pm, md, pid in profiles:
        pos, kappa = np.asarray(pos, float), np.asarray(kappa, float)
        u0, b0, l1 = (pos[0], pm, md) if junction == 0 else (pm, md, pos[-1])
        if not u0 < b0 < l1:
            continue
        a, b = b0 - frac * (b0 - u0), b0 + frac * (l1 - b0)
        m = (pos >= a) & (pos <= b)
        if m.sum() < cc.MIN_POINTS or pos[m][-1] - pos[m][0] < min_length or not pos[m][0] < b0 < pos[m][-1]:
            continue
        rows.append(fo.to_grid(pos[m], kappa[m], (pos[m][0], b0, pos[m][-1]), (0.0, 0.5, 1.0)))
        ids.append(pid)
    return ids, np.array(rows).reshape(-1, cc.GRID_N)


def junction_scan(by_art, D, min_length=cc.MIN_LENGTH):
    """One row per artery, boundary and fraction: the first-score test across the boundary."""
    rows = []
    for a in ct.ARTERIES:
        for j, name in JUNCTIONS:
            segs = ct.NAMES[a][j:j + 2]
            y_all = bpg.group_of(D, segs)
            for label, f in JUNCTION_FRACS:
                ids, X = junction_grids(by_art.get(a, []), j, f, min_length)
                y = y_all.reindex([str(i) for i in ids]).to_numpy(float)
                keep = ~np.isnan(y)
                n0, n1 = int((y[keep] == 0).sum()), int((y[keep] == 1).sum())
                row = {"artery": a, "junction": name, "segs": segs, "interval": f"last {label} + first {label}",
                       "n0": n0, "n1": n1}
                if min(n0, n1) >= bpg.FPCA_MIN:
                    r = bpg.score_test(X[keep], y[keep], D.loc[[str(i) for i, k in zip(ids, keep) if k]], k=1)
                    row |= {"fve": r["fve"][0], "b": r["b"][0], "se": r["se"][0], "p": r["p"],
                            "m0": r["means"][0][0][1], "m1": r["means"][1][0][1]}
                rows.append(row)
    return pd.DataFrame(rows)


def boundary_test(by_art, D):
    """Per artery and boundary: its arc length as a fraction of the artery's traced length, per group (plaque-free vs
    plaque in either adjoining segment), and the adjusted OR per SD with the LR test."""
    import association_models as am
    rows = []
    for a in ct.ARTERIES:
        frac = {}
        for pos, _, pm, md, pid in by_art.get(a, []):
            L = pos[-1] - pos[0]
            if L > 0:
                frac[str(pid)] = ((pm - pos[0]) / L, (md - pos[0]) / L)
        for j, name in JUNCTIONS:
            segs = ct.NAMES[a][j:j + 2]
            y = bpg.group_of(D, segs)
            d = D.assign(y=y, x=pd.Series({k: v[j] for k, v in frac.items()}, dtype=float)).dropna(subset=["y", "x"])
            row = {"artery": a, "junction": name, "segs": segs, "n0": int((d["y"] == 0).sum()),
                   "n1": int((d["y"] == 1).sum()), "x0": d.loc[d["y"] == 0, "x"], "x1": d.loc[d["y"] == 1, "x"]}
            if min(row["n0"], row["n1"]) >= bpg.MIN_CELL and d["x"].std() > 0:
                X0 = np.column_stack([np.ones(len(d)), bpg.risk_matrix(d)])
                f0 = am.fit_glm(X0, d["y"].to_numpy(float))
                f1 = am.fit_glm(np.column_stack([X0, ((d["x"] - d["x"].mean()) / d["x"].std()).to_numpy()]),
                                d["y"].to_numpy(float))
                row |= {"b": f1["beta"][-1], "se": f1["se"][-1], "p": am.lr_test(f0, f1, 1)[1]}
            rows.append(row)
    return rows


# ---------------------------------------------------------------- report and figure

def report(S, J=None, B=None):
    from cgps_stats import count
    t = S[S["p"].notna()].sort_values("p")
    m = len(t)

    def line(r):
        return (cc.SEG_SHORT[r.seg], r.interval, f"{r.lo:.2f}-{r.hi:.2f}", count(r.n0), count(r.n1),
                f"{100 * r.fve:.0f}", f"{r.m0:+.2f}", f"{r.m1:+.2f}",
                f"{np.exp(r.b):.2f} ({np.exp(r.b - 1.96 * r.se):.2f} to {np.exp(r.b + 1.96 * r.se):.2f})",
                bpg.fmt_p(r.p), f"{r.q:.3f}", "yes" if r.bonferroni else "")
    head = ["segment", "interval", "fraction", "n plaque-free", f"n {bpg.W['sick']}", "FVE comp. 1, %",
            "mean score plaque-free", f"mean score {bpg.W['sick']}", "OR per SD (95% CI)", "p", "BH q",
            f"Bonferroni ({m})"]
    hits = t[t["p"] < ALPHA]
    L = [f"# Interval scan: first FPCA component, plaque-free vs {bpg.W['title']}\n",
         "A deliberate search over segment sub-intervals, cherry picking accepted (baseline_interval_scan.py). BL data "
         "only; no follow-up outcome is read. A region chosen here must be written down before the follow-up outcome "
         "is linked for it. An OR above 1: a higher first score goes with plaque (more bending at the interval's "
         "start). The q values and the Bonferroni column are for information; nothing is filtered on them.\n",
         f"## Hits (p < {ALPHA}): {len(hits)} of {m} tested cells\n"]
    L += ct.md_table(head, [line(r) for r in hits.itertuples()]) if len(hits) else ["None.\n"]
    L += ["## All tested cells, sorted by p\n"]
    L += ct.md_table(head, [line(r) for r in t.itertuples()])
    if J is not None and len(J):
        L += ["## Junctions: intervals across a segment boundary (boundary at t = 0.5)\n",
              f"Plaque-free against {bpg.W['plaque']} in either adjoining segment. Same first-score test. The "
              "component's sign is positive at the interval's start; across a boundary component 1 is often a bump or "
              "dip at the boundary (t = 0.5), so read the OR's direction with the component's shape.\n"]
        L += ct.md_table(["artery", "boundary", "interval", "n plaque-free", f"n {bpg.W['sick']}", "FVE comp. 1, %",
                          "mean score plaque-free", f"mean score {bpg.W['sick']}", "OR per SD (95% CI)", "p"],
                         [(ct.ARTERY_LABEL[r.artery], f"{r.junction} ({' / '.join(cc.SEG_SHORT[x] for x in r.segs)})",
                           r.interval, count(r.n0), count(r.n1),
                           *((f"{100 * r.fve:.0f}", f"{r.m0:+.2f}", f"{r.m1:+.2f}",
                              f"{np.exp(r.b):.2f} ({np.exp(r.b - 1.96 * r.se):.2f} to {np.exp(r.b + 1.96 * r.se):.2f})",
                              bpg.fmt_p(r.p)) if not np.isnan(getattr(r, "p", np.nan)) else ("",) * 5))
                          for r in J.itertuples()])
    if B:
        L += ["## Boundary position (fraction of the artery's traced length)\n",
              "A boundary placed differently with plaque would by itself move bends between the two segments. Mean (SD) "
              "per group; OR per SD adjusted for the six risk factors, LR test.\n"]
        L += ct.md_table(["artery", "boundary", "n plaque-free", f"n {bpg.W['sick']}", "plaque-free, mean (SD)",
                          f"{bpg.W['sick']}, mean (SD)", "OR per SD (95% CI)", "p"],
                         [(ct.ARTERY_LABEL[r["artery"]], f"{r['junction']} ({' / '.join(cc.SEG_SHORT[x] for x in r['segs'])})",
                           count(r["n0"]), count(r["n1"]), ct.mean_sd(r["x0"], 3), ct.mean_sd(r["x1"], 3),
                           (f"{np.exp(r['b']):.2f} ({np.exp(r['b'] - 1.96 * r['se']):.2f} to "
                            f"{np.exp(r['b'] + 1.96 * r['se']):.2f})") if "p" in r else "", bpg.fmt_p(r.get("p")))
                          for r in B])
    skipped = S[S["p"].isna()]
    if len(skipped):
        L += [f"## Not tested (fewer than {bpg.FPCA_MIN} curves in a group)\n"]
        L += ct.md_table(["segment", "interval", "n plaque-free", f"n {bpg.W['sick']}"],
                         [(cc.SEG_SHORT[r.seg], r.interval, count(r.n0), count(r.n1)) for r in skipped.itertuples()])
    return "\n".join(L)


def plot(S, folder):
    """Heat map: segments as rows, intervals as columns, -log10 p signed by the OR direction; hits outlined."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.patches import Rectangle
    cc.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    labels = [lab for lab, _, _ in INTERVALS]
    M = np.full((len(ct.SEGS), len(labels)), np.nan)
    for r in S.itertuples():
        if not np.isnan(r.p):
            M[ct.SEGS.index(r.seg), labels.index(r.interval)] = np.sign(r.b) * -np.log10(max(r.p, 1e-12))
    lim = max(2.0, np.nanmax(np.abs(M)) if np.isfinite(M).any() else 2.0)
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    im = ax.imshow(np.ma.masked_invalid(M), cmap=diverging_cmap(), norm=TwoSlopeNorm(0, -lim, lim), aspect="auto")
    for r in S.itertuples():
        i, j = ct.SEGS.index(r.seg), labels.index(r.interval)
        if np.isnan(r.p):
            ax.text(j, i, "-", ha="center", va="center", fontsize=6, color=INK2)
        elif r.p < ALPHA:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=INK, lw=1.2))
            ax.text(j, i, "$<$0.001" if r.p < 0.001 else f"{r.p:.3f}", ha="center", va="center", fontsize=5.5,
                    color=INK)
    ax.set_xticks(range(len(labels)), [f"{lab}\n{lo:.2f}-{hi:.2f}" for lab, lo, hi in INTERVALS], fontsize=6,
                  rotation=45, ha="right")
    ax.set_yticks(range(len(ct.SEGS)), [cc.SEG_SHORT[s] for s in ct.SEGS], fontsize=7)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("$-\\log_{10} p$, signed by OR direction\n(positive: higher score with plaque)", fontsize=7,
                 color=INK2)
    cb.ax.tick_params(labelsize=6.5)
    ax.set_title(f"First FPCA component by interval: plaque-free vs {bpg.W['plaque']} (outlined: $p<${ALPHA})",
                 fontsize=8.5, color=INK, loc="left")
    fig.tight_layout()
    out = folder / f"baseline_interval_scan{bpg.W['suffix']}.pdf"
    fig.savefig(out)
    plt.close(fig)
    return [out]


# ---------------------------------------------------------------- check

def synthetic(seed=0, n=900, shift=0.7, junction_shift=0.0):
    """(profiles by artery, D): smooth random profiles; participants with plaque in the dRCA have their first half of
    the dRCA shifted along its dominant shape (positive at its start)."""
    rng = np.random.default_rng(seed)
    ids = [str(i) for i in range(n)]
    D = pd.DataFrame({"age": rng.normal(57, 9, n), "sbp": rng.normal(135, 18, n), "tc": rng.normal(5.6, 1, n),
                      "hdl": rng.normal(1.6, 0.4, n), "male": rng.integers(0, 2, n).astype(float),
                      "smoking": (rng.random(n) < 0.15).astype(float)}, index=ids)
    for s in ct.SEGS:
        D[f"obs_{s}"] = (rng.random(n) < 0.12).astype(float)
    D["clean"] = (D[[f"obs_{s}" for s in ct.SEGS]].sum(axis=1) == 0).astype(float)
    pos = np.arange(0.0, 90.0, 0.5)
    by_art = {}
    for a in ct.ARTERIES:
        rows = []
        for i, pid in enumerate(ids):
            pm, md = 30.0 + rng.normal(0, 1.5), 60.0 + rng.normal(0, 1.5)
            k = 0.06 + 0.002 * rng.normal(size=len(pos))
            for c in rng.uniform(0, 90, 6):  # smooth bumps anywhere
                k += rng.normal(0, 0.01) * np.exp(-0.5 * ((pos - c) / 4.0) ** 2)
            if a == "RCA":  # the first half of the dRCA: one dominant shape, shifted with plaque in the dRCA
                u = (pos - md) / 15.0
                inside = (u >= 0) & (u <= 1)
                z = rng.normal() + shift * D.at[pid, "obs_drca"]
                k = k + inside * 0.03 * z * np.cos(np.pi * np.clip(u, 0, 1))
                if junction_shift:  # a bend at the pRCA/mRCA boundary, sharper with plaque in either segment
                    zj = rng.normal() + junction_shift * max(D.at[pid, "obs_prca"], D.at[pid, "obs_mrca"])
                    k = k + 0.03 * zj * np.exp(-0.5 * ((pos - pm) / 3.0) ** 2)
            rows.append((pos, k, pm, md, pid))
        by_art[a] = rows
    return by_art, D


def check():
    by_art, D = synthetic()
    ids, X = pe.segment_grids(by_art["RCA"], 2, 0.0, (0.0, 0.5))
    Xf, _ = fo.curves([p[:4] for p in by_art["RCA"]], 2, "ends", 0.0)
    assert len(ids) == len(X) and X.shape[1] == cc.GRID_N and len(Xf) == len(X), "cut curves on the grid"
    S = scan(by_art, D)
    assert len(S) == len(ct.SEGS) * len(INTERVALS)
    hit = S[(S["seg"] == "drca") & (S["interval"] == "first half")].iloc[0]
    assert hit.p < 0.001 and hit.b > 0, (hit.p, hit.b)
    null = S[~S["seg"].isin(["drca"]) & S["p"].notna()]
    assert (null["p"] < ALPHA).mean() < 0.15, (null["p"] < ALPHA).mean()
    S.loc[S.index[:3], "p"] = np.nan  # a few untested cells
    for kind in bpg.KINDS:
        bpg.use(kind)
        text = report(S)
        assert "drca" not in text and "dRCA" in text and "## Hits" in text
        with tempfile.TemporaryDirectory() as tmp:
            assert all(f.exists() for f in plot(S, tmp))
    bpg.use("obstructive")
    ids_j, Xj = junction_grids(by_art["RCA"], 0, 0.5)
    assert len(ids_j) and Xj.shape[1] == cc.GRID_N
    bj, Dj = synthetic(seed=4, junction_shift=0.8)
    J = junction_scan(bj, Dj)
    assert len(J) == len(ct.ARTERIES) * len(JUNCTIONS) * len(JUNCTION_FRACS)
    hitj = J[(J["artery"] == "RCA") & (J["junction"] == "proximal/mid")]
    assert (hitj["p"] < 0.001).any(), hitj[["interval", "p"]]
    nullj = J[J["artery"] != "RCA"]
    assert (nullj["p"] < ALPHA).mean() < 0.3, nullj["p"]
    B = boundary_test(bj, Dj)
    assert len(B) == len(ct.ARTERIES) * len(JUNCTIONS) and all(0.001 < r["p"] for r in B if "p" in r)
    text = report(scan(by_art, D), J, B)
    assert "## Junctions" in text and "## Boundary position" in text
    print(text[:1500])
    print("\nall checks passed")


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--rows", default=None, help="the baseline_plaque_geometry folder (profiles.csv, boundaries.csv)")
    ap.add_argument("--min-length", type=float, default=cc.MIN_LENGTH, help="shortest cut curve in mm (default 10)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "baseline_interval_scan.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    import tracer_io
    from cgps_stats import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "baseline_plaque_geometry")
    prof = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
    meta = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    by_art = fo.by_artery(prof, meta)
    bl, _ = ct.load_sheets()
    have = tracer_io.tracer_ids()
    for kind, k in bpg.KINDS.items():
        bpg.use(kind)
        _, D = bpg.groups(bl, have, k["min_rank"], k["sick"])
        S = scan(by_art, D, args.min_length)
        J = junction_scan(by_art, D, args.min_length)
        B = boundary_test(by_art, D)
        text = report(S, J, B)
        out = Path(args.out)
        out = out.with_name(out.stem + bpg.W["suffix"] + out.suffix)
        out.write_text(text, encoding="utf-8")
        files = plot(S, rows)
        hits = S[S["p"] < ALPHA].sort_values("p")
        print(f"{kind}: {len(hits)} hits of {int(S['p'].notna().sum())} tested cells")
        for r in hits.itertuples():
            print(f"  {cc.SEG_SHORT[r.seg]:5s} {r.interval:15s} p = {r.p:.4f}, OR {np.exp(r.b):.2f}")
        for r in J[J["p"] < ALPHA].sort_values("p").itertuples():
            print(f"  {ct.ARTERY_LABEL[r.artery]} {r.junction} boundary, {r.interval}: p = {r.p:.4f}, OR {np.exp(r.b):.2f}")
        for r in B:
            if r.get("p", 1) < ALPHA:
                print(f"  boundary position {ct.ARTERY_LABEL[r['artery']]} {r['junction']}: p = {r['p']:.4f}")
        print(f"written to {out} and {', '.join(str(f) for f in files)}")


if __name__ == "__main__":
    main()
