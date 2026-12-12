"""Does measurement noise explain the inverse curvature association? (plaque-free cohort, any plaque)

    python CGPS_data/thesis_final/curvature_noise.py [--rows DIR] [--ct-rows DIR] [--workers 8] [--from-rows]
                                                     [--nodes 30] [--out MD]
    python CGPS_data/thesis_final/curvature_noise.py --check   # simulated data, needs no data

Written 2026-12-12 (user: "make code for it", after the Discussion said that whether error that differs between scans
explains part of the inverse curvature association "could not be examined"). Exploratory, not prespecified; run after
the outcome was seen. Not part of the thesis models.

Idea. CoronaryExplorer skeletonises the centerline from the predicted lumen, so in a poorer scan the centerline can
wobble and the 5 mm curvature rises. Random error only pulls the OR towards 1; noise that also goes with the outcome
can move it either way. Two checks, both on the rows of the main curvature model (s06.analysis_rows: plaque-free at
BL, outcome a segment graded minimal or worse at FU):

1. Noise proxies. Three BL participant columns that can go with a noisier scan:
       scan_qualitative_quality   reader's quality rating (coding not documented; rare values merged with the next
                                  value up until a group holds GROUP_MIN participants, the largest group the reference)
       preparation_heartrate      heart rate before the scan (hr_during_scan has too few values); motion
       clin_bmi                   body mass index; image noise. Also a plaque risk factor outside the six, so a change
                                  in the OR with BMI is not only noise
   Descriptive: the participant's mean curvature (mean over their segments of curvature per SD within segment) per
   quality group and per fifth of heart rate and BMI, mean with t 95% CI, and the share of participants with the
   outcome in any segment; Spearman r of the participant mean with heart rate and BMI.
   Models: the s06 base and extended curvature models with each proxy added to both (quality as dummies, heart rate and
   BMI per SD), then all three together; LR test q = 1 for curvature and the curvature OR per SD. All fitted on the
   same rows, the rows with all three proxies, beside the main model on those rows and on all rows.

2. Chord scale. The main curvature uses chords of 5 mm (helpers.CHORD). Wobbles of a few voxels raise the curvature
   most at short chords, so the curvature is recomputed at CHORDS mm with the cohort's own functions on the same tree,
   ostia and segment boundaries (s02_features.segment_curvature) and the extended model refitted with each, on the rows
   with a value at every chord. The 5 mm recomputation must equal the cohort's T (the report gives the largest
   difference). If noise drives the OR, it should move towards 1 at longer chords. Also the Pearson r per segment
   between the curvature per SD at 5 mm and at each other chord.

Writes curvature_noise.md and curvature_noise.pdf/png in results/: aggregates only, counts 1-4 shown as <5. The chord
feature rows (individual data) stay in --rows on the server.
"""


import argparse
import hashlib
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import spearmanr
from scipy.stats import t as tdist

import helpers
import s06_association_prediction as s06
from helpers import GROUP_MIN, MIN_CELL, SEGS, count


PROXIES = {"quality": "scan_qualitative_quality", "hr": "preparation_heartrate", "bmi": "clin_bmi"}


PROXY_LABEL = {"quality": "scan quality", "hr": "heart rate", "bmi": "BMI"}


CHORDS = (2.5, 5.0, 7.5, 10.0)


CURV = "curvature (per SD)"


# ---------------------------------------------------------------- rows (pure pandas, tested by --check)

def quality_groups(q, min_n=GROUP_MIN):
    """Group label of each value of q (one per participant): values in increasing order, each merged with the next
    one up until the group holds min_n participants; a short last group joins the one below."""
    vc = q.dropna().value_counts().sort_index()
    groups, cur = [], []
    for v, n in vc.items():
        cur.append(v)
        if vc[cur].sum() >= min_n:
            groups.append(cur)
            cur = []
    if cur:
        if groups:
            groups[-1] += cur
        else:
            groups.append(cur)
    label = {v: (f"{g[0]:g}" if len(g) == 1 else f"{g[0]:g}-{g[-1]:g}") for g in groups for v in g}
    return q.map(label)


def add_proxies(P, bl, C):
    """P with the columns quality (group label), hr and bmi; NaN where the sheet has no value or no such column.
    Quality groups are formed on the participants of the curvature rows C."""
    P = P.copy()
    for k, col in PROXIES.items():
        P[k] = helpers.num(bl.loc[P.index, col]) if col in bl else np.nan
    ids = C["id"].unique()
    P["quality"] = quality_groups(P.loc[ids, "quality"]).reindex(P.index)
    return P


def chord_curvature(pid):
    """Feature row of one participant's BL tree: T<c>_<seg> (1/mm) at every chord c of CHORDS, NaN where missing."""
    from s02_features import segment_curvature
    out = {"id": pid}
    try:
        tree, roots = helpers.tracer_tree(pid), helpers.tracer_ostia(pid)
    except Exception:  # noqa: BLE001 - no curvature; counted as missing
        return out
    for c in CHORDS:
        try:
            T = segment_curvature(tree, chord=c, roots=roots)
        except Exception:  # noqa: BLE001
            continue
        for (a, part), t in T.items():
            out[f"T{c:g}_{helpers.NAMES[a][part]}"] = t
    return out


def chord_features(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            return pd.DataFrame(pool.map(chord_curvature, ids, chunksize=4))
    return pd.DataFrame([chord_curvature(pid) for pid in ids])


def chord_rows(C, FF):
    """(flow, rows C with a column T<c> per chord, complete at every chord, largest |T5 - T| in 1/mm)."""
    FF = FF.assign(id=FF["id"].astype(str)).drop_duplicates("id").set_index("id")
    C = C.copy()
    for c in CHORDS:
        col = f"T{c:g}"
        C[col] = np.asarray([FF.at[i, f"{col}_{s}"] if i in FF.index and f"{col}_{s}" in FF else np.nan
                             for i, s in zip(C["id"], C["seg"])], float)
    flow = {"segment rows of the curvature model": len(C)}
    for c in CHORDS:
        flow[f"segment rows without a curvature at {c:g} mm"] = int(C[f"T{c:g}"].isna().sum())
    ok = C[[f"T{c:g}" for c in CHORDS]].notna().all(axis=1)
    C = C[ok].reset_index(drop=True)
    flow["segment rows with a curvature at every chord"] = len(C)
    diff = float((C["T5"] - C["T"]).abs().max()) if len(C) else np.nan
    return flow, C, diff


# ---------------------------------------------------------------- models

def within_z(C, col="T"):
    """Curvature per SD within segment, as in s06.curv_design."""
    g = C.groupby("seg")[col]
    return (C[col] - C["seg"].map(g.mean())) / C["seg"].map(g.std())


def design(C, P, model, extra=()):
    """(X, names): s06.curv_design(model) plus the proxies in extra, quality as dummies against its largest group,
    heart rate and BMI per SD over the participants of C."""
    X, names = s06.curv_design(C, P, model)
    people = P.loc[C["id"].unique()]
    cols = []
    for e in extra:
        if e == "quality":
            n = people["quality"].value_counts()
            ref = n.idxmax()
            for lv in sorted(n.index):
                if lv != ref:
                    cols.append((C["id"].map(P["quality"]) == lv).astype(float).to_numpy())
                    names = names + [f"scan quality {lv} (vs {ref})"]
        else:
            cols.append(((C["id"].map(P[e]) - people[e].mean()) / people[e].std()).to_numpy(float))
            names = names + [f"{PROXY_LABEL[e]} (per SD)"]
    return (np.column_stack([X, *cols]) if cols else X), names


def fit_pair(C, P, extra=(), nodes=30, base=None):
    """(base fit, extended fit, LR test (lr, p, 1)); base reused when given."""
    y, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    if base is None:
        X0, n0 = design(C, P, "base", extra)
        base = s06.fit_glmm(X0, y, ids, nodes) | {"names": n0, "X": X0}
    X1, n1 = design(C, P, "extended", extra)
    ext = s06.fit_glmm(X1, y, ids, nodes) | {"names": n1, "X": X1}
    return base, ext, (*helpers.lr_test(base, ext, 1), 1)


def proxy_sets(P, C):
    """{label: proxies} of the proxy models, only proxies with a value for some participant of C."""
    have = [k for k in PROXIES if P.loc[C["id"].unique(), k].notna().any()]
    sets = {f"+ {PROXY_LABEL[k]}": (k,) for k in have}
    if len(have) > 1:
        sets["+ " + ", ".join(PROXY_LABEL[k] for k in have)] = tuple(have)
    return have, sets


def adjust(C, P, nodes=30):
    """Main model on all rows and on the rows with every proxy, and each proxy model on the latter."""
    have, sets = proxy_sets(P, C)
    out = {"proxies": have, "fits": {}, "tests": {}, "n": {}}
    ok = P[have].notna().all(axis=1) if have else pd.Series(True, index=P.index)
    D = C[C["id"].map(ok).astype(bool)].reset_index(drop=True)
    for label, rows, extra in [("main model, all rows", C, ())] + \
            [("main model, rows with every proxy", D, ())] + [(k, D, v) for k, v in sets.items()]:
        out["n"][label] = (int(rows["id"].nunique()), len(rows), int(rows["y"].sum()))
        if not s06.enough(rows["y"].to_numpy(float)):
            continue
        b, e, t = fit_pair(rows, P, extra, nodes)
        out["fits"][label], out["tests"][label] = (b, e), t
    return out


def scale(C, P, nodes=30):
    """Extended curvature model with the curvature at each chord, on the rows C of chord_rows (one shared base)."""
    out = {"fits": {}, "tests": {}, "n": (int(C["id"].nunique()), len(C), int(C["y"].sum())), "r": {}}
    if not s06.enough(C["y"].to_numpy(float)):
        return out
    base = None
    for c in CHORDS:
        Cc = C.assign(T=C[f"T{c:g}"])
        base, ext, t = fit_pair(Cc, P, (), nodes, base)
        out["fits"][f"{c:g} mm"], out["tests"][f"{c:g} mm"] = (base, ext), t
    z5 = within_z(C, "T5")
    for c in CHORDS:
        if c != 5.0:
            zc = within_z(C, f"T{c:g}")
            out["r"][f"{c:g} mm"] = {s: float(np.corrcoef(z5[C["seg"] == s], zc[C["seg"] == s])[0, 1]) for s in SEGS
                                     if (C["seg"] == s).sum() >= MIN_CELL}
    return out


# ---------------------------------------------------------------- descriptive

def mean_ci(x):
    x = pd.Series(x, dtype=float).dropna()
    n = len(x)
    if n < MIN_CELL:
        return n, np.nan, np.nan, np.nan
    h = tdist.ppf(0.975, n - 1) * x.std() / np.sqrt(n)
    return n, x.mean(), x.mean() - h, x.mean() + h


def describe(C, P):
    """Per proxy group: participants, their mean curvature per SD (mean, t 95% CI) and the share with the outcome."""
    z = within_z(C)
    pm = z.groupby(C["id"]).mean()
    dev = C.groupby("id")["y"].max()
    people = P.loc[pm.index]
    rows, rho = [], {}
    for k in PROXIES:
        v = people[k]
        if v.notna().sum() < GROUP_MIN:
            continue
        if k == "quality":
            g = v
            order = sorted(g.dropna().unique())
        else:
            g = pd.qcut(v, 5, duplicates="drop")
            order = list(g.cat.categories)
            r = spearmanr(v, pm, nan_policy="omit")
            rho[k] = (float(r.statistic), float(r.pvalue), int(v.notna().sum()))
        for lv in order:
            m = g == lv
            n, mean, lo, hi = mean_ci(pm[m])
            label = (f"{lv.left:.1f} to {lv.right:.1f}" if isinstance(lv, pd.Interval) else str(lv))
            rows.append(dict(proxy=k, group=label, n=n, mean=mean, lo=lo, hi=hi, k=int(dev[m].sum())))
    return pd.DataFrame(rows), rho


# ---------------------------------------------------------------- report

def curv_ci(f):
    k = f["names"].index(CURV)
    b, se = f["beta"][k], f["se"][k]
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)


def forest_rows(adj, sc):
    rows = [(f"{k}", *curv_ci(e), adj["tests"][k][1]) for k, (_, e) in adj["fits"].items()]
    rows += [(f"chord {k}", *curv_ci(e), sc["tests"][k][1]) for k, (_, e) in sc["fits"].items()]
    return rows


def plot(rows, folder):
    """Curvature OR per SD with 95% CI in every model."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(helpers.FIG_W, 0.32 * len(rows) + 1.0), constrained_layout=True)
    y = np.arange(len(rows))[::-1]
    for yi, (label, est, lo, hi, _) in zip(y, rows):
        col = helpers.SERIES[1] if label.startswith("chord") else helpers.SERIES[0]
        ax.errorbar(est, yi, xerr=[[est - lo], [hi - est]], fmt="o", ms=4, lw=1.1, capsize=0, color=col)
    ax.axvline(1, color=helpers.INK2, lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=7.5)
    ax.set_xscale("log")
    helpers.or_axis(ax)
    ax.set_xlabel("Curvature odds ratio per SD (95% CI)", fontsize=8.5, color=helpers.INK2)
    helpers.style(ax)
    return helpers.save(fig, Path(folder) / "curvature_noise")


def report(adj, sc, chord_flow, diff, D, rho, script=None):
    code = hashlib.sha256(Path(script).read_bytes()).hexdigest()[:12] if script else "-"
    L = ["# Measurement noise and the curvature association\n",
         f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Logit link. Script sha256 {code}. Exploratory "
         "(2026-12-12), not prespecified; run after the outcome was seen.\n",
         "Rows of the main curvature model (plaque-free at baseline, outcome a segment graded minimal or worse at "
         "follow-up). Logistic GLMM with a person random intercept; base = segment intercepts + the six risk factors + "
         "log follow-up (+ the proxies of the row), extended adds curvature per SD within segment.\n",
         "## 1. Noise proxies and curvature\n",
         "Participant mean curvature = mean over the participant's segments of curvature per SD within segment; mean "
         f"with t 95% CI per group, not shown below {MIN_CELL}. Outcome: participants with plaque in at least one "
         "analysed segment.\n"]
    if len(D):
        tab = [(PROXY_LABEL[r.proxy], r.group, count(r.n),
                "-" if not np.isfinite(r.mean) else f"{r.mean:+.3f} ({r.lo:+.3f} to {r.hi:+.3f})",
                helpers.n_pct(r.k, r.n)) for r in D.itertuples()]
        L += helpers.md_table(["proxy", "group", "participants", "mean curvature (per SD)", "with the outcome (%)"], tab)
    for k, (r, p, n) in rho.items():
        L.append(f"Spearman r, participant mean curvature and {PROXY_LABEL[k]}: {r:+.3f} (p = {p:.3g}, "
                 f"{count(n)} participants).")
    L += ["", "## 2. Curvature model adjusted for the proxies\n"]
    L += helpers.md_table(["model", "participants", "segment rows", "rows with the outcome"],
                          [(k, *(count(v) for v in n)) for k, n in adj["n"].items()])
    for k, (_, e) in adj["fits"].items():
        est, lo, hi = curv_ci(e)
        L.append(s06.test_line(f"{k}: curvature", adj["tests"][k]) + f" OR per SD {est:.2f} ({lo:.2f} to {hi:.2f}).")
    if adj["fits"]:
        L += ["", *s06.coef_table({k: e for k, (_, e) in adj["fits"].items()}), ""]
    L += ["## 3. Chord scale\n", f"Main curvature: chord {helpers.CHORD:g} mm. Largest |curvature at 5 mm recomputed - "
          f"cohort curvature| = {diff:.2e} 1/mm (should be about 0).\n"]
    L += helpers.md_table(["step", "n"], [(k, count(v)) for k, v in chord_flow.items()])
    for k, (_, e) in sc["fits"].items():
        est, lo, hi = curv_ci(e)
        L.append(s06.test_line(f"chord {k}: curvature", sc["tests"][k]) + f" OR per SD {est:.2f} ({lo:.2f} to {hi:.2f}).")
    if sc["r"]:
        L += ["", "Pearson r per segment between curvature per SD at 5 mm and at the other chords:\n"]
        L += helpers.md_table(["chord", *[helpers.SEG_LABEL[s] for s in SEGS]],
                              [(k, *(f"{v[s]:.2f}" if s in v else "-" for s in SEGS)) for k, v in sc["r"].items()])
    L += ["Odds ratios conditional on the person random intercept. Figure: curvature_noise.pdf (and .png).\n"]
    return "\n".join(L)


# ---------------------------------------------------------------- checks (no data)

def _simulated(rng, m=1500, noise=0.8, effect=0.0):
    """(P, C): quality 1-3 per participant; a poorer scan (higher value) adds curvature and goes with lower odds of the
    outcome, the true curvature log-OR is `effect`; heart rate and BMI unrelated."""
    import curvature_bl_fu as cbf
    P, C = cbf._simulated(rng, m=m, effect=0.0)
    P["quality"] = rng.choice([1.0, 2.0, 3.0], m, p=[0.5, 0.3, 0.2])
    P["hr"], P["bmi"] = rng.normal(62, 9, m), rng.normal(26, 4, m)
    q = C["id"].map(P["quality"]) - 1
    P["quality"] = quality_groups(P["quality"])  # as add_proxies leaves it
    C["noise"] = 0.015 * q  # the part of the curvature that comes from the scan, not the artery
    C["T"] = C["T"] + C["noise"]
    z = (C["T"] - C.groupby("seg")["T"].transform("mean")) / C.groupby("seg")["T"].transform("std")
    eta = -2.0 + effect * z - noise * q + np.repeat(rng.normal(0, 1.0, m), len(SEGS))
    C["y"] = (rng.random(len(C)) < expit(eta.to_numpy())).astype(float)
    return P, C


def check_groups():
    q = pd.Series([1.0] * 3 + [2.0] * 50 + [3.0] * 40 + [4.0] * 5 + [np.nan])
    g = quality_groups(q, 20)
    assert g[q == 1].eq("1-2").all() and g[q == 3].eq("3-4").all() and g.isna().sum() == 1, g.value_counts()
    assert quality_groups(pd.Series([1.0] * 5 + [2.0] * 5), 20).eq("1-2").all()
    print("quality groups: rare values merged upwards, a short last group downwards")


def check_adjust():
    rng = np.random.default_rng(3)
    P, C = _simulated(rng)
    P.loc[P.index[:40], "hr"] = np.nan
    out = adjust(C, P, nodes=20)
    _, main = out["fits"]["main model, all rows"]
    _, adj = out["fits"]["+ scan quality"]
    k = main["names"].index(CURV)
    assert main["beta"][k] < -2 * main["se"][k], "noise tied to the outcome must make the crude OR < 1"
    k = adj["names"].index(CURV)
    assert abs(adj["beta"][k]) < 3 * adj["se"][k], (adj["beta"][k], adj["se"][k])
    assert out["n"]["main model, rows with every proxy"][0] == 1500 - 40
    assert "scan quality 2 (vs 1)" in adj["names"] and "heart rate (per SD)" in out["fits"]["+ heart rate"][1]["names"]
    D, rho = describe(C, P)
    q = D[D["proxy"] == "quality"].set_index("group")["mean"]
    assert q["3"] > q["2"] > q["1"], q
    print(f"proxies: crude OR {curv_ci(main)[0]:.2f}, quality-adjusted OR {curv_ci(adj)[0]:.2f} (true 1)")
    return out, D, rho, P, C


def check_scale(P, C):
    rng = np.random.default_rng(4)
    ids = sorted(C["id"].unique())
    FF = pd.DataFrame({"id": ids})
    T = C.set_index(["id", "seg"])
    for c in CHORDS:  # the scan's part shrinks with the chord, the artery's part stays
        for s in SEGS:
            t, e = (T.xs(s, level="seg")[k].reindex(ids).to_numpy() for k in ("T", "noise"))
            FF[f"T{c:g}_{s}"] = t + e * ((5 / c) ** 2 - 1) + (0 if c == 5.0 else rng.normal(0, 0.002, len(ids)))
    FF.loc[0, "T10_dcx"] = np.nan
    flow, Cc, diff = chord_rows(C, FF)
    assert flow["segment rows without a curvature at 10 mm"] == 1 and len(Cc) == len(C) - 1 and diff < 1e-12
    out = scale(Cc, P, nodes=20)
    assert set(out["fits"]) == {f"{c:g} mm" for c in CHORDS} and out["r"]["10 mm"]["plad"] > 0.8
    b5, b10 = out["fits"]["5 mm"][0], out["fits"]["10 mm"][0]
    assert b5 is b10, "one base fit shared by every chord"
    ors = [curv_ci(out["fits"][f"{c:g} mm"][1])[0] for c in CHORDS]
    assert ors[0] < ors[1] < ors[-1] <= 1.1, ors  # noise-driven OR moves towards 1 at longer chords
    print(f"scale: OR per chord {', '.join(f'{k} {curv_ci(e)[0]:.2f}' for k, (_, e) in out['fits'].items())}")
    return flow, out, diff


def check():
    check_groups()
    adj, D, rho, P, C = check_adjust()
    flow, sc, diff = check_scale(P, C)
    text = report(adj, sc, flow, diff, D, rho)
    assert "## 2." in text and "## 3." in text and "Spearman" in text
    with tempfile.TemporaryDirectory() as d:
        assert all(f.stat().st_size > 0 for f in plot(forest_rows(adj, sc), d))
    print("report and figure built; all checks passed")


# ---------------------------------------------------------------- run

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated checks, no data")
    ap.add_argument("--rows", default=None, help="folder for the chord feature rows (individual data, server only)")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort --rows)")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants")
    ap.add_argument("--from-rows", action="store_true", help="reuse the chord feature rows of an earlier run")
    ap.add_argument("--nodes", type=int, default=30)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "curvature_noise.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    from helpers import OUT_DIR
    rows = Path(args.rows or Path(OUT_DIR) / "curvature_noise")
    bl, fu = helpers.cohort_sheets()
    have, F = helpers.load_rows(Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables"))
    _, P, S = helpers.cohort(bl, fu, have, F)
    C, _, _ = s06.analysis_rows(P, S)
    P = add_proxies(P, bl, C)
    D, rho = describe(C, P)
    adj = adjust(C, P, args.nodes)
    if args.from_rows:
        FF = pd.read_csv(rows / "chord_features.csv", dtype={"id": str})
    else:
        rows.mkdir(parents=True, exist_ok=True)
        FF = chord_features(sorted(map(str, C["id"].unique()), key=int), args.workers)
        FF.to_csv(rows / "chord_features.csv", index=False)
    flow, Cc, diff = chord_rows(C, FF)
    sc = scale(Cc, P, args.nodes)
    text = report(adj, sc, flow, diff, D, rho, __file__)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    files = plot(forest_rows(adj, sc), Path(args.out).parent)
    print(f"written to {args.out}; figure: {', '.join(str(f) for f in files)}; chord rows in {rows}")


if __name__ == "__main__":
    sys.exit(main())
