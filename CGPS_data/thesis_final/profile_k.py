"""The curvature profile model of s06 with more components: K = 4, 5, ... until a component is no longer stable.

    python CGPS_data/thesis_final/profile_k.py [--rows DIR] [--profiles DIR] [--max-k 15] [--boot 200] [--out MD]
    python CGPS_data/thesis_final/profile_k.py --check   # simulated data, needs no data

Written 2026-12-11 (user: "just for my curiosity make a seperate file that computes FCPA with the p-value for each K
from 4 up til when the components are no longer stable"). Exploratory, not prespecified, not in run_all.sh and not
for the thesis: K = helpers.K = 3 was fixed before the outcome was linked, so a K picked from this table would be
chosen after the result.

Per segment of s06.PROFILE_SEGS (pLAD, mLAD), on the rows and grids of s06 models (the s04 cohort rows, --rows, and
profile_grids.csv of s05 profiles, --profiles): s06.profile_fit with K = 3 (the prespecified model, for reference),
then K = 4, 5, ..., each the same model (base = intercept + six risk factors + log follow-up + average curvature;
extended = base + the K scores; joint LR test q = K). The stability is helpers.fpca_stability (median |cos| over
--boot bootstrap samples, stable at helpers.STABLE). The run stops at the first K with a component below
helpers.STABLE, which is reported as the last row, or at --max-k. Also the LR test of component K alone, the model
with K against the one with K - 1 (q = 1; the scores are nested, so the K - 1 model is the K model without the last).

Writes profile_k.md and profile_k_beta.pdf/png (beta(t) with its simultaneous 95% band, s06.profile_beta, one row
per K and one column per segment, y shared within a row; added 2026-12-11, user: "make a plot of the betae for each value of K for
both proximal and mid"): aggregates only (n and events as helpers.count).
"""

import argparse
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import helpers
import s06_association_prediction as s06


def run_segment(P, R, X, max_k, boot):
    """[row per K] from K = helpers.K up: K, cumulative FVE, joint LR (stat, p), LR of the last component (stat, p),
    stability of each component; stops after the first K with an unstable component."""
    out, prev = [], None
    for k in range(helpers.K, max_k + 1):
        r = s06.profile_fit(P, R, X, k, boot)
        if "test" not in r:
            break
        last = helpers.lr_test(prev, r["extended"], 1) if prev is not None else (np.nan, np.nan)
        out.append({"k": k, "n": r["n"], "fve": float(r["fve"].sum()), "lr": r["test"][:2], "last": last,
                    "stability": r["stability"], "or": np.exp(r["psi"]), "wald_p": r["wald_p"],
                    "beta": r["beta"], "band": r["band"]})
        prev = r["extended"]
        if k > helpers.K and r["stability"].min() < helpers.STABLE:
            break
    return out


def report(res, boot):
    L = ["# Curvature profile model with more components (exploratory)", "",
         f"Not prespecified: the thesis uses K = {helpers.K}. Joint LR test q = K; 'last' tests component K alone "
         f"(K against K - 1, q = 1). Stability: median |cos| over {boot} bootstrap samples, stable at "
         f">= {helpers.STABLE}. The run stops at the first K with an unstable component (marked *).", ""]
    for seg, rows in res.items():
        L += [f"## {helpers.SEG_LABEL.get(seg, seg)}", ""]
        if not rows:
            L += ["Not fitted (too few events or rows).", ""]
            continue
        n, e = rows[0]["n"]
        L += [f"{helpers.count(n)} participants, {helpers.count(e)} with the outcome.", ""]
        body = []
        for r in rows:
            unstable = r["k"] > helpers.K and r["stability"].min() < helpers.STABLE
            body.append((f"{r['k']}{' (thesis)' if r['k'] == helpers.K else ''}{' *' if unstable else ''}",
                         f"{100 * r['fve']:.1f}", f"{r['lr'][0]:.2f}", helpers.fmt_p(r["lr"][1]),
                         "" if np.isnan(r["last"][1]) else f"{r['last'][0]:.2f}",
                         helpers.fmt_p(r["last"][1]), f"{r['or'][-1]:.2f}",
                         " ".join(f"{s:.2f}" for s in r["stability"])))
        L += helpers.md_table(["K", "FVE, %", "LR (q = K)", "p", "LR last (q = 1)", "p last", "OR of component K",
                               "stability of components 1 to K"], body)
    return "\n".join(L)


def plot_beta(res, stem):
    """beta(t) and its band per K (rows) and segment (columns), in the colours of s06.draw_beta; unstable K marked *.
    y is shared within a row only: the wide bands of the largest K would flatten the small K."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    segs = [s for s in res if res[s]]
    ks = sorted({r["k"] for s in segs for r in res[s]})
    fig, axes = plt.subplots(len(ks), len(segs), figsize=(helpers.FIG_W, 1.35 * len(ks) + 0.5), sharex=True,
                             sharey="row", constrained_layout=True, squeeze=False)
    for j, seg in enumerate(segs):
        lab = helpers.SEG_LABEL.get(seg, seg)
        c = helpers.SERIES[next((i for i, p in enumerate(helpers.PARTS) if lab.lower().startswith(p.lower())), 0)]
        byk = {r["k"]: r for r in res[seg]}
        for i, k in enumerate(ks):
            ax = axes[i, j]
            if k not in byk:
                ax.axis("off")
                continue
            r = byk[k]
            t = np.linspace(0, 1, len(r["beta"]))
            ax.fill_between(t, *r["band"], color=helpers.tint(c, 0.6), lw=0)
            ax.plot(t, r["beta"], color=helpers.darken(c, 0.12), lw=1.2)
            ax.axhline(0, color=helpers.INK2, lw=0.7)
            mark = " *" if k > helpers.K and r["stability"].min() < helpers.STABLE else ""
            tag = " (thesis)" if k == helpers.K else ""
            ax.text(0.03, 0.95, f"{lab}, K = {k}{tag}{mark}, p {helpers.fmt_p_tex(r['lr'][1])}",
                    transform=ax.transAxes, ha="left", va="top", fontsize=7.5, color=helpers.INK)
            ax.set_xlim(0, 1)
            helpers.style(ax)
            if i == len(ks) - 1 or k == max(byk):
                ax.set_xlabel(s06.T_LABEL, fontsize=8, color=helpers.INK2)
                ax.tick_params(labelbottom=True)
        axes[len(ks) // 2, 0].set_ylabel(r"$\beta(t)$ (log odds scale)", fontsize=8.5, color=helpers.INK2)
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
    X, y = s06._simulated_profiles(rng, n=1200)
    ids = [str(i) for i in range(len(y))]
    P = pd.DataFrame({c: rng.normal(size=len(y)) for c in s06.CONTINUOUS}, index=ids)
    P["male"], P["smoking"], P["years"] = rng.random(len(y)) < 0.5, rng.random(len(y)) < 0.2, 10 + rng.random(len(y))
    R = pd.DataFrame({"id": ids, "seg": "plad", "y": y, "T": X.mean(axis=1)})
    rows = run_segment(P, R, X, max_k=12, boot=50)
    ks = [r["k"] for r in rows]
    assert ks[0] == helpers.K and ks == list(range(helpers.K, ks[-1] + 1)), ks
    assert all(np.diff([r["fve"] for r in rows]) > 0), "cumulative FVE rises with K"
    assert all(r["stability"].min() >= helpers.STABLE for r in rows[1:-1]), "only the last K may be unstable"
    assert rows[-1]["k"] == 12 or rows[-1]["stability"].min() < helpers.STABLE
    assert rows[0]["lr"][1] < 1e-6, "the bump-position effect is found"
    text = report({"plad": rows, "mlad": []}, 50)
    assert "(thesis)" in text and "Not fitted" in text
    with tempfile.TemporaryDirectory() as d:
        files = plot_beta({"plad": rows, "mlad": rows[:3]}, Path(d) / "profile_k_beta")
        assert files and all(Path(f).stat().st_size > 0 for f in files)
    print(text)
    print("all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated data, no data")
    ap.add_argument("--rows", default=None, help="folder of the s04 cohort rows (default OUT_DIR/cohort_tables)")
    ap.add_argument("--profiles", default=None, help="folder of profile_grids.csv (default OUT_DIR/profile_grids)")
    ap.add_argument("--max-k", type=int, default=15)
    ap.add_argument("--boot", type=int, default=helpers.BOOT)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "profile_k.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    out_dir = Path(helpers.OUT_DIR)
    P, segs = load(args.rows or out_dir / "cohort_tables", args.profiles or out_dir / "profile_grids")
    res = {seg: run_segment(P, R, X, args.max_k, args.boot) for seg, (R, X) in segs.items()}
    text = report(res, args.boot)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    print(text)
    print(f"written to {out}; figures: {', '.join(str(f) for f in plot_beta(res, out.with_name('profile_k_beta')))}")


if __name__ == "__main__":
    sys.exit(main())
