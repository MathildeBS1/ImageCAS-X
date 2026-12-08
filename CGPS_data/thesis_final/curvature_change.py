"""Change in curvature from baseline to follow-up and incident obstructive plaque (plaque-free cohort).

    python CGPS_data/thesis_final/curvature_change.py [--rows DIR] [--ct-rows DIR] [--workers 8] [--from-rows]
                                                      [--nodes 30] [--out MD]
    python CGPS_data/thesis_final/curvature_change.py --check   # simulated data, needs no data

Written 2026-12-08 (user: "make a model that associates rise in curvature from baseline to follow up with developing
plaque"). Exploratory, not prespecified; run after the corrected outcome arrived. Not part of the thesis models.

Rows: the plaque-free cohort of part B of curvature_bl_fu.py, which is the main curvature model of s06 (helpers.cohort,
s06.analysis_rows): plaque-free at BL, gradable FU scan, one row per segment of the nine LAD, LCx and RCA segments,
outcome the segment graded moderate or worse at FU (incident obstructive coronary plaque). A row also needs the
segment's curvature at FU: the FU CoronaryExplorer tree from its own ostia (helpers.tracer_tree / tracer_ostia
visit="FU"), divided into segments and averaged with the cohort's functions (s02_features.segment_curvature), so the
FU segment boundaries come from the FU tree's own landmarks. Rows without a FU curvature are counted and left out.

Change: dT = T_FU - T_BL (1/mm), centred and divided by its SD within each segment (as curvature in s06).

Models (logistic GLMM, person random intercept, s06.fit_glmm):
    base      9 segment intercepts + the six risk factors + log follow-up + baseline curvature (per SD within segment)
              (the extended curvature model of s06)
    change    + dT (per SD within segment)                                         LR test against base, q = 1
    Mundlak   base + the person's mean of the standardised dT over their segments (between person) and each
              segment's deviation from it (within person); two ORs, no test
Baseline curvature stays in every model: a change score depends on its starting value (regression to the mean, and a
curved segment can straighten more than a straight one).

Caveats (also in the report). The FU curvature comes from the FU scan, the scan graded for the outcome: obstructive
plaque narrows the lumen, and the centerline is skeletonised from the lumen, so in a segment with plaque at FU the
plaque can itself change the measured curvature. With two scans the order of the curvature change and the plaque
cannot be told; an association can be the plaque's effect on the measurement. The within-person part of the Mundlak
split is the most exposed to this; the between-person part (a person's change over all their segments) less so. dT also
carries the measurement error of two tracings and any difference between the BL and FU scanners. Not causal.

Descriptive (report and curvature_change.pdf/png): per segment the mean dT (degrees/mm) with its 95% CI in the rows
with and without the outcome (not shown below MIN_CELL).

Writes curvature_change.md and the figure in results/: aggregates only, counts 1-4 shown as <5. The FU feature rows
(individual data) stay in --rows on the server.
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

import curvature_bl_fu as cbf
import helpers
import s06_association_prediction as s06
from helpers import MIN_CELL, SEGS, count


CHANGE = "curvature change (per SD)"


BASE_CURV = "curvature (per SD)"


DEG = 180 / np.pi  # 1/mm -> degrees/mm


# ---------------------------------------------------------------- rows (pure pandas, tested by --check)

def fu_curvature(pid):
    """Feature row of one participant's FU scan: T_<seg> (1/mm) of the nine segments, NaN where missing."""
    from s02_features import segment_curvature
    out = {"id": pid}
    try:
        T = segment_curvature(helpers.tracer_tree(pid, visit="FU"), roots=helpers.tracer_ostia(pid, visit="FU"))
    except Exception:  # noqa: BLE001 - no curvature; counted as missing in the flow
        return out
    for (a, part), t in T.items():
        out[f"T_{helpers.NAMES[a][part]}"] = t
    return out


def fu_features(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            return pd.DataFrame(pool.map(fu_curvature, ids, chunksize=4))
    return pd.DataFrame([fu_curvature(pid) for pid in ids])


def change_rows(C, FF, flow):
    """The rows C (curvature_bl_fu.followup_rows) with the FU curvature T_fu and the change dT = T_fu - T; rows
    without a FU curvature are counted in flow and left out."""
    FF = FF.assign(id=FF["id"].astype(str)).drop_duplicates("id").set_index("id")
    t_fu = [FF.at[i, f"T_{s}"] if i in FF.index and f"T_{s}" in FF else np.nan for i, s in zip(C["id"], C["seg"])]
    C = C.assign(T_fu=np.asarray(t_fu, float))
    flow = dict(flow)
    flow["segment rows of the curvature model"] = len(C)
    flow["segment rows left out: no curvature at follow-up"] = int(C["T_fu"].isna().sum())
    C = C[C["T_fu"].notna()].assign(dT=lambda d: d["T_fu"] - d["T"])
    flow["segment rows with a curvature change"] = len(C)
    return flow, cbf.sorted_rows(C)


# ---------------------------------------------------------------- models

def design(C, P, model, ref=None):
    """(X, names): 'base' (s06 extended curvature model, baseline curvature per SD), 'change' (+ dT per SD within
    segment) or 'mundlak' (+ the person mean and the within-person deviation of the standardised dT)."""
    ref = C if ref is None else ref
    X, names = s06.curv_design(C, P, "extended", ref)
    if model == "base":
        return X, names
    g = ref.groupby("seg")["dT"]
    z = ((C["dT"] - C["seg"].map(g.mean())) / C["seg"].map(g.std())).to_numpy(float)
    if model == "change":
        return np.column_stack([X, z]), names + [CHANGE]
    m = pd.Series(z, index=C.index).groupby(C["id"]).transform("mean").to_numpy(float)
    return np.column_stack([X, m, z - m]), names + ["curvature change, person mean (per SD)",
                                                    "curvature change, deviation from person mean (per SD)"]


def analyse(C, P, nodes=30):
    y, ids = C["y"].to_numpy(float), C["id"].to_numpy()
    out = {"n": (int(C["id"].nunique()), len(C), int(y.sum()), int(C.groupby("id")["y"].max().sum())),
           "describe": describe(C)}
    if not s06.enough(y):
        return out
    fits = {}
    for m in ("base", "change", "mundlak"):
        X, names = design(C, P, m)
        theta0 = None if m == "base" else np.r_[fits["base"]["beta"], np.zeros(X.shape[1] - len(fits["base"]["beta"])),
                                                fits["base"]["theta"][-1]]
        fits[m] = s06.fit_glmm(X, y, ids, nodes, theta0=theta0) | {"names": names, "X": X}
    out["fits"] = fits
    out["test"] = (*helpers.lr_test(fits["base"], fits["change"], 1), 1)
    return out


def describe(C):
    """Per segment and outcome group: n and the mean dT (degrees/mm) with its t 95% CI (NaN below MIN_CELL)."""
    from scipy.stats import t as tdist
    rows = []
    for s in SEGS:
        for g in (0, 1):
            d = C.loc[(C["seg"] == s) & (C["y"] == g), "dT"] * DEG
            n = len(d)
            if n >= MIN_CELL:
                m, h = d.mean(), tdist.ppf(0.975, n - 1) * d.std() / np.sqrt(n)
            else:
                m = h = np.nan
            rows.append(dict(seg=s, g=g, n=n, mean=m, lo=m - h, hi=m + h))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- report

def term_or(f, nm):
    k = f["names"].index(nm)
    return helpers.or_ci(f["beta"][k], f["se"][k])


def plot_change(D, folder):
    """Mean change in curvature (degrees/mm) per segment with its 95% CI, rows with and without the outcome."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.3, 3.3), constrained_layout=True)
    x = np.arange(len(SEGS))
    for g, col, lab in ((0, helpers.SERIES[1], "no obstructive plaque at follow-up"),
                        (1, helpers.SERIES[0], "obstructive plaque at follow-up")):
        d = D[D["g"] == g].set_index("seg").reindex(SEGS)
        ok = d["mean"].notna().to_numpy()
        off = (g - 0.5) * 0.25
        ax.errorbar(x[ok] + off, d["mean"][ok], yerr=[(d["mean"] - d["lo"])[ok], (d["hi"] - d["mean"])[ok]], fmt="o",
                    ms=4, lw=1.1, capsize=0, color=col, label=lab)
    ax.axhline(0, color=helpers.INK2, lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([helpers.SEG_LABEL[s] for s in SEGS], fontsize=7, rotation=30, ha="right")
    ax.tick_params(axis="y", labelsize=8)
    ax.set_ylabel("Change in curvature (degrees/mm)", fontsize=8.5, color=helpers.INK2)
    ax.set_title("Curvature at follow-up minus baseline, plaque-free at baseline", fontsize=8.5, color=helpers.INK,
                 loc="left")
    ax.legend(fontsize=7, frameon=False)
    helpers.style(ax)
    files = [Path(folder) / f"curvature_change.{ext}" for ext in ("pdf", "png")]
    for f in files:
        fig.savefig(f, dpi=200)
    plt.close(fig)
    return files


def report(flow, out, script=None):
    code = hashlib.sha256(Path(script).read_bytes()).hexdigest()[:12] if script else "-"
    n, rows, ev, ev_p = out["n"]
    L = ["# Change in curvature and incident obstructive plaque\n",
         f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Logit link. Script sha256 {code}. Exploratory "
         "(2026-12-08), not prespecified.\n",
         "Plaque-free at baseline; outcome a segment graded moderate or worse at follow-up. Logistic GLMM with a person "
         "random intercept; base = segment intercepts + the six risk factors + log follow-up + baseline curvature (per SD "
         "within segment); the change model adds the change in curvature, follow-up minus baseline (per SD within "
         "segment).\n",
         "**Caveat: the follow-up curvature is measured on the scan graded for the outcome. Obstructive plaque narrows "
         "the lumen the centerline is drawn from, so it can change the measured curvature of its own segment; with two "
         "scans the order cannot be told, and an association can be the plaque's effect on the measurement.** The "
         "within-person change is the most exposed to this, the between-person change (a person's change over all their "
         "segments) less. The change also carries the measurement error of two tracings and any scanner difference "
         "between the visits. Not causal.\n", "## Participants\n"]
    L += helpers.md_table(["step", "n"], [(k, count(v)) for k, v in flow.items()])
    L += [f"Model rows: {count(n)} participants, {count(rows)} segment rows, {count(ev)} segment rows with the outcome, "
          f"{count(ev_p)} participants with the outcome in at least one segment.\n", "## Change in curvature\n",
          f"Mean change (follow-up minus baseline, degrees/mm) with its t 95% CI; not shown below {MIN_CELL}.\n"]
    D = out["describe"]
    tab = []
    for s in SEGS:
        cells = [helpers.SEG_LABEL[s]]
        for g in (0, 1):
            r = D[(D["seg"] == s) & (D["g"] == g)].iloc[0]
            cells += [count(r.n), "-" if not np.isfinite(r["mean"]) else
                      f"{r['mean']:+.2f} ({r['lo']:+.2f} to {r['hi']:+.2f})"]
        tab.append(cells)
    L += helpers.md_table(["segment", "rows without the outcome", "change", "rows with the outcome", "change"], tab)
    if "fits" not in out:
        return "\n".join(L + [f"Not fitted: fewer than {MIN_CELL} rows with or without the outcome.\n"])
    f = out["fits"]
    L += ["## Association\n", s06.test_line("LR test, curvature change (base vs change)", out["test"]), "",
          f"Curvature change OR per SD: {term_or(f['change'], CHANGE)}; baseline curvature OR per SD in the same model: "
          f"{term_or(f['change'], BASE_CURV)}.\n"]
    L += s06.coef_table({"base": f["base"], "change": f["change"], "Mundlak": f["mundlak"]}) + [""]
    L += ["Odds ratios conditional on the person random intercept. Mundlak: the person's mean of the standardised "
          "change over their segments (between person) and each segment's deviation from it (within person); "
          "estimates only.\n", "Figure: curvature_change.pdf (and .png).\n"]
    return "\n".join(L)


# ---------------------------------------------------------------- checks (no data)

def _simulated(rng, m=1500, effect=0.5):
    """(P, C) with baseline curvature, a change dT and a planted change log-OR `effect` per SD."""
    P, C = cbf._simulated(rng, m=m, effect=0.3, followup=True)
    C = C.assign(dT=rng.normal(0, 0.01, len(C)))
    z = C["dT"] / 0.01
    base = (C["T"] - 0.06) / 0.02
    eta = -2.8 + 0.3 * base + effect * z + 0.04 * (C["id"].map(P["age"]) - 58) \
        + np.repeat(rng.normal(0, 1.0, C["id"].nunique()), len(SEGS))
    C["y"] = (rng.random(len(C)) < expit(eta)).astype(float)
    C["T_fu"] = C["T"] + C["dT"]
    return P, C


def check_rows():
    bl, fu, have, F = helpers.synthetic(n=120)
    cbf.use("obstructive")
    flow, P, C = cbf.followup_rows(bl, fu, have, F)
    ids = sorted(C["id"].unique(), key=int)
    FF = pd.DataFrame({"id": ids, **{f"T_{s}": F.set_index("id").loc[ids, f"T_{s}"].to_numpy() + 0.005 for s in SEGS}})
    FF.loc[FF["id"] == ids[0], "T_plad"] = np.nan  # one segment without a FU curvature
    flow2, C2 = change_rows(C, FF, flow)
    assert flow2["segment rows left out: no curvature at follow-up"] == 1 and len(C2) == len(C) - 1
    assert np.allclose(C2["dT"], 0.005) and np.allclose(C2["T_fu"] - C2["T"], C2["dT"])
    assert s06.starts_of(C2["id"].to_numpy()).size == C2["id"].nunique(), "rows grouped by participant"
    print(f"rows: {len(C2)} segment rows with a change, {flow2['segment rows left out: no curvature at follow-up']} "
          "without a FU curvature")


def check_models():
    rng = np.random.default_rng(11)
    P, C = _simulated(rng)
    out = analyse(C, P, nodes=20)
    f = out["fits"]["change"]
    k = f["names"].index(CHANGE)
    assert abs(f["beta"][k] - 0.5) < 4 * f["se"][k], (f["beta"][k], f["se"][k])
    assert out["test"][1] < 0.001 and BASE_CURV in f["names"] and "log follow-up" in f["names"]
    m = out["fits"]["mundlak"]
    Xc = f["X"][:, -1]
    assert np.allclose(m["X"][:, -2] + m["X"][:, -1], Xc), "mean + deviation = change"
    D = out["describe"]
    assert len(D) == 2 * len(SEGS)
    text = report({"participants": 1500}, out)
    assert "## Association" in text and "Caveat" in text and "Mundlak" in text
    with tempfile.TemporaryDirectory() as d:
        assert all(p.stat().st_size > 0 for p in plot_change(D, d))
    print(f"change OR {term_or(f, CHANGE)} (true {np.exp(0.5):.2f}), LR p {out['test'][1]:.2g}; report and figure built")


def check():
    check_rows()
    check_models()
    print("all checks passed")


# ---------------------------------------------------------------- run

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated checks, no data")
    ap.add_argument("--rows", default=None, help="folder for the FU feature rows (individual data, server only)")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort_tables --rows)")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants")
    ap.add_argument("--from-rows", action="store_true", help="reuse the FU feature rows of an earlier run")
    ap.add_argument("--nodes", type=int, default=30)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "curvature_change.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    from helpers import OUT_DIR
    rows = Path(args.rows or Path(OUT_DIR) / "curvature_change")
    ct_rows = Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables")
    bl, fu = helpers.cohort_sheets()
    have, F = helpers.load_rows(ct_rows)
    cbf.use("obstructive")
    flow, P, C = cbf.followup_rows(bl, fu, have, F)
    if args.from_rows:
        FF = pd.read_csv(rows / "followup_features.csv", dtype={"id": str})
    else:
        rows.mkdir(parents=True, exist_ok=True)
        FF = fu_features(sorted(map(str, C["id"].unique()), key=int), args.workers)
        FF.to_csv(rows / "followup_features.csv", index=False)
    flow, C = change_rows(C, FF, flow)
    out = analyse(C, P, args.nodes)
    text = report(flow, out, __file__)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    files = plot_change(out["describe"], Path(args.out).parent)
    print(f"written to {args.out}; figure: {', '.join(str(f) for f in files)}; FU feature rows in {rows}")


if __name__ == "__main__":
    sys.exit(main())
