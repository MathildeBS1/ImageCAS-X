"""The curvature profile model, cross-sectional and plaque-free at baseline, with any plaque and mild or worse.

    python CGPS_data/thesis_final/profile_questions.py [--rows DIR] [--from-rows] [--bl-rows DIR] [--ct-rows DIR]
                                                       [--workers 8] [--out MD]
    python CGPS_data/thesis_final/profile_questions.py --check   # simulated data, needs no data

Written 2026-12-09 (user: "try all curvature and beta for the curvature model with the any and mild or worse", then
"dont have a plaque starting point, only the cross sectional and plaque free at baseline and then mild or worse of
just any plaque", "i just talking about the new forrest plots for curvature profile model"). Exploratory, not
prespecified; run after the corrected outcome arrived.

Settings and outcomes (rows as curvature_questions.py, one row per participant and segment):
    cross-sectional     BL scans plaque-free or with plaque in the nine segments (curvature_bl_fu.scan_rows), the
                        segment graded in that scan; no follow-up term
    plaque-free -> FU   the plaque-free cohort (helpers.cohort, s06.analysis_rows), the segment graded at FU
    outcomes            any plaque (minimal or worse), mild or worse

Model per segment of the LAD, LCx and RCA (the LCx added 2026-12-09, user: "also do it in the lcx"; s06's profile
models stay on the LAD and RCA), as the curvature profile model of s06
(sec:method-fpca): logistic GLM, base = intercept + six risk factors [+ log follow-up] + the segment's average
curvature T (per SD), extended = base + the K = helpers.K scores; joint LR test (q = K), OR per SD of each score with
Wald 95% CI, beta(t) with its 95% band that holds at all t together (s06.profile_beta). One difference from s06: the
FPCA of a segment is fitted once, on every BL curve of that segment in the grids (both settings together), and every
model scores its curves on those components (helpers.fpca_score). Scores of the two settings are then the same shapes
with the same signs, so their ORs and beta(t) can be compared; separate FPCAs could flip or reorder components.

Grids: the BL CoronaryExplorer profile grids of every participant of either setting, made as s05 profiles does
(helpers.collect, helpers.by_artery, s05.lad_grids, also for the LCx) and saved in --rows (profile_grids.csv,
individual data, server only); --from-rows reuses them (grids saved before the LCx was added have no LCx rows: rerun
without --from-rows). Inputs as curvature_questions.py (--bl-rows: curvature_bl_fu's baseline_features.csv;
--ct-rows: the s04 rows of the plaque-free cohort).

Writes profile_questions.md and, per outcome, profile_questions_forest_<outcome> (score ORs, both settings) and
profile_questions_beta_<outcome> (beta(t) per segment, both settings), .pdf and .png: aggregates only, exact counts.
Caveat: in the cross-sectional setting the curvature is measured on the scan that has the plaque.
"""

import argparse
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import curvature_questions as cq
import helpers
import s06_association_prediction as s06

SETTINGS = {"cross": "Cross-sectional: baseline scan", "free": "Plaque-free at baseline → follow-up"}
OUTCOMES = {o: cq.OUTCOMES[o] for o in ("plaque", "mild")}
ARTERIES = ("LAD", "CX", "RCA")  # the LCx added 2026-12-09 (user: "also do it in the lcx"); s06 keeps LAD and RCA
SEGS = tuple(sg for a in ARTERIES for sg in helpers.NAMES[a])
COLOUR = {"cross": 0, "free": 1}  # helpers.SERIES index, as parts A and B of curvature_bl_fu


# ---------------------------------------------------------------- grids and components

def compute_grids(ids, workers):
    """Profile grids (id, seg, g0..g49) of the BL trees of ids, as s05 profiles."""
    import s05_curvature_profile as s05
    prof, meta = helpers.collect(ids, workers)
    arts = helpers.by_artery(prof, meta)
    return pd.concat([s05.lad_grids(arts[a], ids, a)[0] for a in ARTERIES], ignore_index=True)


def components(G, k=helpers.K):
    """{seg: (mu, V, lam, fve, n curves)}: one FPCA per segment on every curve of G."""
    out = {}
    for seg in SEGS:
        X = G.loc[G["seg"] == seg, [f"g{j}" for j in range(helpers.GRID_N)]].to_numpy(float)
        if len(X) > k:
            mu, V, lam, fve, _ = helpers.fpca(X, k)
            out[seg] = (mu, V, lam, fve, len(X))
    return out


# ---------------------------------------------------------------- model

def fit(P, R, X, comp, followup):
    """One profile model on the common components comp: counts, LR test (q = K), scores' ORs and beta(t)."""
    mu, V, lam, _, _ = comp
    k = len(lam)
    y = R["y"].to_numpy(float)
    res = {"n": len(R), "events": int(y.sum())}
    if not s06.enough(y) or len(R) <= k + 10:
        return res
    Rc = s06.risk_columns(P.loc[R["id"]])
    if not followup:
        Rc = Rc.drop(columns="log follow-up")
    T = R["T"].to_numpy(float)
    X0 = np.column_stack([np.ones(len(R)), Rc.to_numpy(float), (T - T.mean()) / T.std(ddof=1)])
    Z = helpers.fpca_score(X, mu, V, lam)
    f0, f1 = helpers.fit_glm(X0, y), helpers.fit_glm(np.column_stack([X0, Z]), y)
    psi, se, cov = f1["beta"][-k:], f1["se"][-k:], f1["cov"][-k:, -k:]
    beta, _, lo, hi = s06.profile_beta(V, lam, psi, cov)
    return res | {"psi": psi, "se": se, "p": helpers.lr_test(f0, f1, k)[1], "beta": beta, "band": (lo, hi)}


def run(rows, G, comps):
    """{setting: {seg: fit}} of one outcome; rows {setting: (P, C, followup)}."""
    out = {}
    for s, (P, C, followup) in rows.items():
        out[s] = {}
        for seg in SEGS:
            if seg not in comps:
                out[s][seg] = {"n": 0, "events": 0}
                continue
            R, X = s06.profile_rows(C, G, seg)
            out[s][seg] = fit(P, R, X, comps[seg], followup)
    return out


# ---------------------------------------------------------------- plots and report

def _arrow(s):
    return s.replace("→", r"$\rightarrow$")  # cmr10 has no arrow glyph


def plot_forest(res, outcome, path):
    """Score ORs per SD (Wald 95% CI) of every segment, one marker per setting; header row per segment with the LR p
    of both settings. path.pdf and path.png."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    from figure_colours import INK, INK2, SERIES
    k = helpers.K
    labels, bold, pts = [], [], []
    for seg in SEGS:
        ps = [f"{'cross' if s == 'cross' else 'plaque-free'} {res[s][seg]['events']}/{res[s][seg]['n']}"
              + (f", p = {res[s][seg]['p']:.2g}" if "p" in res[s][seg] else "") for s in SETTINGS]
        labels.append(f"{helpers.SEG_LABEL[seg]}\n{'; '.join(ps)}")
        bold.append(True)
        for j in range(k):
            labels.append(f"score {j + 1}")
            bold.append(False)
            for i, s in enumerate(SETTINGS):
                r = res[s][seg]
                if "psi" in r and np.isfinite(r["se"][j]) and r["se"][j] < 20:
                    pts.append((len(labels) - 1 + (i - 0.5) * 0.3, r["psi"][j], r["se"][j], s))
    fig, ax = plt.subplots(figsize=(6.3, 0.22 * len(labels) + 1.0), constrained_layout=True)
    for y, b, se, s in pts:
        ax.errorbar(np.exp(b), y, xerr=[[np.exp(b) - np.exp(b - 1.96 * se)], [np.exp(b + 1.96 * se) - np.exp(b)]],
                    fmt="o", ms=3, lw=1.0, capsize=0, color=SERIES[COLOUR[s]])
    for s in SETTINGS:
        ax.plot([], [], "o", ms=3, color=SERIES[COLOUR[s]], label=_arrow(SETTINGS[s]))
    ax.axvline(1, color=INK2, lw=0.8)
    ax.set_xscale("log")
    lo_x = min([np.exp(b - 1.96 * se) for _, b, se, _ in pts] + [0.5]) / 1.15
    hi_x = max([np.exp(b + 1.96 * se) for _, b, se, _ in pts] + [2.0]) * 1.15
    ax.set_xlim(lo_x, hi_x)
    ax.xaxis.set_major_locator(FixedLocator([v for v in (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 10)
                                             if lo_x <= v <= hi_x]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=7)
    for tick, b in zip(ax.get_yticklabels(), bold):
        tick.set_color(INK if b else INK2)
    ax.set_ylim(len(labels) - 0.5, -0.7)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", labelsize=7.5)
    ax.set_xlabel("Odds ratio per SD of the score (95% CI)", fontsize=8, color=INK2)
    ax.set_title(f"Curvature profile model, outcome {OUTCOMES[outcome][0].lower()} in the segment", fontsize=8.5,
                 color=INK)
    fig.legend(fontsize=7.5, frameon=False, ncol=2, loc="outside lower center")
    helpers.style(ax)
    files = [Path(f"{path}.pdf"), Path(f"{path}.png")]
    fig.savefig(files[0], bbox_inches="tight")
    fig.savefig(files[1], dpi=200, bbox_inches="tight")
    plt.close(fig)
    return files


def plot_beta(res, outcome, path):
    """beta(t) with its 95% band per segment (one row of panels per artery), one line per setting."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from figure_colours import INK, INK2, SERIES
    t = np.linspace(0, 1, helpers.GRID_N)
    fig, axes = plt.subplots(len(ARTERIES), 3, figsize=(6.3, 1.85 * len(ARTERIES) + 0.4), sharex=True,
                             constrained_layout=True)
    for ax, seg in zip(axes.ravel(), SEGS):
        for s in SETTINGS:
            r = res[s][seg]
            if "beta" not in r:
                continue
            c = SERIES[COLOUR[s]]
            ax.fill_between(t, *r["band"], color=c, alpha=0.18, lw=0)
            ax.plot(t, r["beta"], color=c, lw=1.2)
        ax.axhline(0, color=INK2, lw=0.6)
        ax.set_title(helpers.SEG_LABEL[seg], fontsize=8, color=INK)
        ax.tick_params(labelsize=7)
        helpers.style(ax)
    for ax in axes[-1]:
        ax.set_xlabel("$t$ (segment start to end)", fontsize=7.5, color=INK2)
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$\beta(t)$", fontsize=8, color=INK2)
    for s in SETTINGS:
        axes[0, 0].plot([], [], color=SERIES[COLOUR[s]], lw=1.2, label=_arrow(SETTINGS[s]))
    fig.legend(fontsize=7.5, frameon=False, ncol=2, loc="outside lower center")
    fig.suptitle(f"Curvature profile model, outcome {OUTCOMES[outcome][0].lower()}", fontsize=8.5, color=INK)
    files = [Path(f"{path}.pdf"), Path(f"{path}.png")]
    fig.savefig(files[0], bbox_inches="tight")
    fig.savefig(files[1], dpi=200, bbox_inches="tight")
    plt.close(fig)
    return files


def report(res, comps):
    k = helpers.K
    L = ["# Curvature profile model: cross-sectional and plaque-free at baseline, any plaque and mild or worse\n",
         "Logistic GLM per segment: intercept + six risk factors [+ log follow-up] + average curvature (per SD), "
         f"extended + K = {k} scores of one FPCA per segment fitted on every baseline curve of both settings; joint LR "
         "test (q = K), OR per SD of each score with Wald 95% CI. Exact counts. Exploratory (2026-12-09), not "
         "prespecified. Plots: profile_questions_forest_<outcome> and profile_questions_beta_<outcome>.\n",
         "FPCA per segment (curves, FVE of the components, %):\n"]
    L += helpers.md_table(["segment", "curves", *(f"FVE {j + 1}" for j in range(k))],
                          [(helpers.SEG_LABEL[seg], c[4], *(f"{100 * v:.1f}" for v in c[3])) for seg, c in comps.items()])
    for o, (title, _) in OUTCOMES.items():
        L += [f"## {title}\n"]
        rows = []
        for seg in SEGS:
            for s in SETTINGS:
                r = res[o][s][seg]
                rows.append((helpers.SEG_LABEL[seg], SETTINGS[s], f"{r['events']} of {r['n']}",
                             f"{r['p']:.3g}" if "p" in r else "not fitted",
                             *(helpers.or_ci(r["psi"][j], r["se"][j]) if "psi" in r else "" for j in range(k))))
        L += helpers.md_table(["segment", "setting", "with the outcome", f"LR p (q = {k})",
                               *(f"score {j + 1} OR (95% CI)" for j in range(k))], rows)
        for seg in SEGS:
            for s in SETTINGS:
                r = res[o][s][seg]
                if "beta" in r:
                    L.append(f"- {helpers.SEG_LABEL[seg]}, {SETTINGS[s]}: "
                             + s06.band_line(r).replace("beta(t): ", "beta(t) "))
        L.append("")
    L += ["Caveat: in the cross-sectional setting the curvature is measured on the scan that has the plaque. Not "
          "causal.\n"]
    return "\n".join(L)


# ---------------------------------------------------------------- checks (no data)

def check():
    rng = np.random.default_rng(8)
    n = 900
    X, y = s06._simulated_profiles(rng, n=n)
    ids = [f"{i:05d}" for i in range(n)]
    G = pd.DataFrame(X, columns=[f"g{j}" for j in range(helpers.GRID_N)]).assign(id=ids, seg="plad")
    P = pd.DataFrame({"age": rng.normal(58, 9, n), "sbp": rng.normal(134, 18, n), "tc": rng.normal(5.5, 1, n),
                      "hdl": rng.normal(1.6, 0.5, n), "male": rng.integers(0, 2, n).astype(float),
                      "smoking": rng.integers(0, 2, n).astype(float), "years": rng.uniform(8, 12, n)}, index=ids)
    C = pd.DataFrame({"id": ids, "seg": "plad", "T": X.mean(axis=1), "y": y})
    comps = components(G)
    assert set(comps) == {"plad"}
    rows = {"cross": (P.assign(years=np.nan), C, False), "free": (P, C, True)}
    res = {o: run(rows, G, comps) for o in OUTCOMES}
    for s in SETTINGS:
        r = res["plaque"][s]["plad"]
        assert r["p"] < 1e-6 and r["n"] == n, r.get("p")
        assert res["plaque"][s]["mlad"]["n"] == 0
    a, b = res["plaque"]["cross"]["plad"]["psi"], res["plaque"]["free"]["plad"]["psi"]
    assert np.allclose(a, b, atol=0.05), "the same rows and components give the same scores' ORs"
    text = report(res, comps)
    assert text.count("## ") == 2 and "FVE" in text
    with tempfile.TemporaryDirectory() as d:
        for o in OUTCOMES:
            files = plot_forest(res[o], o, Path(d) / f"f_{o}") + plot_beta(res[o], o, Path(d) / f"b_{o}")
            assert all(f.stat().st_size > 0 for f in files)
    print(text)
    print("all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated data, no data")
    ap.add_argument("--rows", default=None, help="folder for the BL profile grids (individual data, server only)")
    ap.add_argument("--from-rows", action="store_true", help="reuse the profile grids of an earlier run")
    ap.add_argument("--bl-rows", default=None, help="folder of curvature_bl_fu.py's baseline_features.csv")
    ap.add_argument("--ct-rows", default=None, help="s04 cohort rows of the plaque-free cohort")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "profile_questions.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    out_dir = Path(helpers.OUT_DIR)
    FA = pd.read_csv(Path(args.bl_rows or out_dir / "curvature_bl_fu") / "baseline_features.csv", dtype={"id": str})
    have_free, F_free = helpers.load_rows(args.ct_rows or out_dir / "cohort_tables")
    bl, fu = helpers.cohort_sheets()
    have_bl = helpers.tracer_ids()
    rows = {o: {"cross": (*cq.cross_rows(bl, have_bl, FA, rank), False),
                "free": (*cq.cohort_rows(bl, fu, have_free, F_free, "plaque_free", rank), True)}
            for o, (_, rank) in OUTCOMES.items()}
    folder = Path(args.rows or out_dir / "profile_questions")
    if args.from_rows:
        G = pd.read_csv(folder / "profile_grids.csv", dtype={"id": str})
    else:
        ids = sorted({i for r in rows.values() for _, C, _ in r.values() for i in C["id"]}, key=int)
        G = compute_grids(ids, args.workers)
        folder.mkdir(parents=True, exist_ok=True)
        G.to_csv(folder / "profile_grids.csv", index=False)
    comps = components(G)
    res = {o: run(rows[o], G, comps) for o in OUTCOMES}
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    text = report(res, comps)
    out.write_text(text, encoding="utf-8")
    files = [f for o in OUTCOMES for f in plot_forest(res[o], o, out.with_name(f"profile_questions_forest_{o}"))
             + plot_beta(res[o], o, out.with_name(f"profile_questions_beta_{o}"))]
    print(text)
    print(f"written to {out}; figures: {', '.join(str(f) for f in files)}; grids in {folder}")


if __name__ == "__main__":
    sys.exit(main())
