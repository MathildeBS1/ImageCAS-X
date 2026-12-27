"""The 5-10 mm stretch of the bifurcation features against the proximal segment (exploratory)

    python CGPS_data/thesis_final/bifurcation_window.py [--ct-rows DIR] [--rows DIR] [--from-rows] [--workers 8]
                                                        [--out MD]
    python CGPS_data/thesis_final/bifurcation_window.py --check   # simulated data, needs no data

Written 2026-12-14 (user: "can we get the exact for bifurcation", on the Discussion sentence "In 234 of the 833
participants with a curvature value in the proximal LAD, this segment was shorter than 10 mm"). The 234 of 833 is the
pLAD row of tab:results-missing ("under 10 mm or fewer than five profile points") in the curvature profile model, not
the participants of the bifurcation model, and it has no LCx count. Same day (user: "also make a run where the model is
limited to only include points in the proximal part and slack a bit on it needing the length. it needs to be 5 mm away
and have a minimum of 3 points"): part 2. Exploratory, not prespecified; run after the outcome was seen.

Rows: participants of the plaque-free cohort with status analysed, all risk factors, the bifurcation outcome and a
follow-up time above zero (the rows of s06.analysis_rows before the complete-case rule for the angle and |a|). Each
tree is divided as in the cohort (helpers.split on the BL CoronaryExplorer tree and its ostia). The LAD and LCx paths
start at the bifurcation point O (helpers.start_at_bifurcation), so the proximal/mid boundary pm is the length of the
proximal segment from O, the origin of the 5-10 mm stretch (sec:method-angle, sec:method-ratio).

1. Counts. In the participants of the main bifurcation model (complete cases of the cohort's angle and |a|):
   participants with the pLAD under WINDOW mm, the pLCx under WINDOW mm, either and both; the same by the rule that
   set the boundary (helpers.split `rule` up to its first ";", which only concerns the mid/distal boundary);
   percentiles of each proximal length.

2. Proximal stretch. The angle and the asymmetry recomputed with each daughter's stretch cut at the end of its own
   proximal segment: depths from NEAR mm every STEP mm up to min(WINDOW, pm), at least MIN_POINTS depths (pm >= 6 mm),
   else missing. The angle: the lines fitted to each daughter's points at its own depths (helpers.artery_direction);
   the asymmetry: the area-equivalent diameter at each of its own depths (helpers.surface_diameters), the
   median of the free cuts as in the cohort (helpers.free_median), a = ln(D_LCx / D_LAD). All other rules as the cohort (LM label, both
   daughters, shared O). Where pm >= WINDOW in both daughters the values equal the cohort's (the report gives the
   largest difference). The requirement that each daughter reach 10 mm is dropped. The bifurcation model (s06
   bif_design, base and extended, LR test q = 2, OR per SD with Wald 95% CI) is fitted three times: main features on
   the main rows (should reproduce s06), proximal-stretch features on their own complete cases, and proximal-stretch
   features on the main rows that also have them, and (2026-12-14, user: "yes", to separate the features from the
   rows) the cohort's features on those same rows.

3. Fixed stretch 3-8 mm (2026-12-14, user: "also add 3 to 8 mm"). The angle and the asymmetry recomputed with the
   cohort's functions over SHIFTED = 3 to 8 mm from O for both daughters (eleven depths every STEP mm), each daughter
   reaching 8 mm, all other rules as the cohort. Same three fits as part 2 (own complete cases, the main rows that have
   it, the cohort's features on those rows). Rows saved before this part was added lack its columns: rerun without
   --from-rows.

Writes results/bifurcation_window.md (aggregates only, counts 1-4 shown as <5). The per-participant rows stay in --rows
on the server.
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

import helpers
import s06_association_prediction as s06
from helpers import n_pct

WINDOW = 10.0   # mm, the far end of the stretch of sec:method-angle
NEAR = 5.0      # mm, its near end
STEP = 0.5      # mm, as helpers.DEPTHS
MIN_POINTS = 3  # depths a daughter needs in the proximal stretch (user, 2026-12-14)
PCT = (10, 25, 50, 75, 90)
NAME = {"LAD": "Proximal LAD", "CX": "Proximal LCx"}
TERMS = ("angle (per SD)", "|a| (per SD)")
SHIFTED = np.arange(3.0, 8.0 + 1e-9, STEP)  # mm, the fixed stretch of part 3


def stretch_depths(pm):
    """Depths (mm from O) of the proximal stretch of one daughter, or None with fewer than MIN_POINTS."""
    if not np.isfinite(pm):
        return None
    d = np.arange(NEAR, min(WINDOW, pm) + 1e-9, STEP)
    return d if len(d) >= MIN_POINTS else None


def stretch_angle(lad, cx, dl, dc):
    """Angle (degrees) between the lines fitted to each daughter's points at its own depths; nan without a shared O."""
    (Yl, sl), (Yc, sc) = lad, cx
    if not np.allclose(Yl[0], Yc[0]):
        return np.nan
    ul, uc = helpers.artery_direction(Yl, sl, dl), helpers.artery_direction(Yc, sc, dc)
    return np.nan if ul is None or uc is None else helpers.angle_between(ul, uc)


def stretch_asymmetry(surf, lad, cx, dl, dc):
    """ln(D_LCx / D_LAD) from the cuts at each daughter's own depths, the median of the free cuts (helpers.free_median);
    a stretch with fewer than helpers.MIN_CUTS depths needs all of its cuts."""
    (Yl, sl), (Yc, sc) = lad, cx
    D = {"LAD": helpers.surface_diameters(*surf, Yl, sl, Yc, dl), "CX": helpers.surface_diameters(*surf, Yc, sc, Yl, dc)}
    med = lambda a: helpers.free_median(D[a], min(helpers.MIN_CUTS, len(D[a])))  # noqa: E731
    return float(np.log(med("CX") / med("LAD")))


def participant_row(pid):
    """Proximal length and boundary rule of the LAD and LCx, and the proximal-stretch angle and asymmetry."""
    out = {"id": pid, "angle_p": np.nan, "asym_p": np.nan, "reason_p": "ok",
           "angle_s": np.nan, "asym_s": np.nan, "reason_s": "ok"}
    both = lambda r: out | {"reason_p": r, "reason_s": r}  # noqa: E731 - a reason shared by parts 2 and 3
    try:
        tree, roots = helpers.tracer_tree(pid), helpers.tracer_ostia(pid)
        arts = helpers.split(*helpers.graph(tree), roots=roots)
    except Exception as ex:  # noqa: BLE001 - counted
        return both(f"error:{type(ex).__name__}")
    for a in NAME:
        pm, _, _, rule, _, _ = arts[a] if a in arts else (np.nan, None, None, None, None, None)
        out |= {f"{a}_pm": pm, f"{a}_rule": rule}
    if not helpers.has_lm(tree):
        return both("no LM label")
    if "LAD" not in arts or "CX" not in arts:
        return both("LAD or LCx missing")
    lad, cx = arts["LAD"][4:], arts["CX"][4:]
    f = helpers.tracer_lumen(pid)
    surf = None
    stretches = {"p": (stretch_depths(out["LAD_pm"]), stretch_depths(out["CX_pm"])), "s": (SHIFTED, SHIFTED)}
    for k, (dl, dc) in stretches.items():
        if dl is None or dc is None:
            out[f"reason_{k}"] = f"proximal segment under {NEAR + STEP * (MIN_POINTS - 1):.0f} mm"
            continue
        out[f"angle_{k}"] = stretch_angle(lad, cx, dl, dc)
        if not np.isfinite(out[f"angle_{k}"]):
            out[f"reason_{k}"] = ("no shared O" if not np.allclose(lad[0][0], cx[0][0])
                                  else f"a daughter under {dc[-1]:.0f} mm")
            continue
        if not f.exists():
            out[f"reason_{k}"] = "no lumen surface"
            continue
        try:
            surf = helpers.surface(f) if surf is None else surf
            out[f"asym_{k}"] = stretch_asymmetry(surf, lad, cx, dl, dc)
        except Exception as ex:  # noqa: BLE001 - counted
            out[f"reason_{k}"] = f"error:{type(ex).__name__}"
            continue
        if not np.isfinite(out[f"asym_{k}"]):
            out[f"reason_{k}"] = "too few usable cuts"
    return out


def participant_rows(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            return pd.DataFrame(pool.map(participant_row, ids, chunksize=4))
    return pd.DataFrame([participant_row(pid) for pid in ids])


# ---------------------------------------------------------------- part 1: counts

def summarise(R):
    """Counts and percentiles of the proximal lengths of the rows R (one per participant)."""
    n = len(R)
    short = {a: R[f"{a}_pm"] < WINDOW for a in NAME}
    rows = [[NAME[a], n_pct(short[a].sum(), n)] for a in NAME]
    rows += [["Either", n_pct((short["LAD"] | short["CX"]).sum(), n)],
             ["Both", n_pct((short["LAD"] & short["CX"]).sum(), n)]]
    by_rule = []
    for a in NAME:
        for rule, g in R.groupby(R[f"{a}_rule"].fillna("missing").astype(str).str.split(";").str[0]):
            by_rule.append([NAME[a], rule, helpers.count(len(g)), n_pct((g[f"{a}_pm"] < WINDOW).sum(), len(g))])
    pct = [[NAME[a]] + [f"{v:.1f}" for v in np.nanpercentile(R[f"{a}_pm"], PCT)] for a in NAME]
    return {"n": n, "rows": rows, "by_rule": by_rule, "pct": pct,
            "missing": {a: int(R[f"{a}_pm"].isna().sum()) for a in NAME}}


# ---------------------------------------------------------------- part 2: proximal-stretch model

def fit(B):
    """Base and extended bifurcation model on the participants B: n, events, LR, p, OR (95% CI) per feature, SDs."""
    f = {m: s06.fit_bif(B, "bif_y", m) for m in ("base", "extended")}
    lr, p = helpers.lr_test(f["base"], f["extended"], 2)
    e = f["extended"]
    ors = {}
    for nm in TERMS:
        j = e["names"].index(nm)
        b, se = e["beta"][j], e["se"][j]
        ors[nm] = (np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), 2 * norm.sf(abs(b / se)))
    return {"n": len(B), "events": int(B["bif_y"].sum()), "lr": lr, "p": p, "or": ors,
            "sd": (B["angle"].std(), B["asym"].abs().std())}


def variant_fits(P, S, R, k, label):
    """Fits of one recomputed stretch k ("p" proximal, "s" 3-8 mm): own complete cases, the main rows that have it,
    the cohort's features on those rows; and the participants gained and lost against the main model."""
    _, B, _ = s06.analysis_rows(P, S)
    Pv = P.copy()
    new = R.set_index("id")[[f"angle_{k}", f"asym_{k}"]].reindex(Pv.index)
    Pv["angle"], Pv["asym"] = new[f"angle_{k}"], new[f"asym_{k}"]
    _, Bv, _ = s06.analysis_rows(Pv, S)
    both = Bv.index.intersection(B.index)
    fits = {f"{label}, own complete cases": fit(Bv),
            f"{label}, main rows that have it": fit(Bv.loc[both]),
            f"Main features, the same rows as {label.lower()}": fit(B.loc[both])}
    return fits, len(Bv.index.difference(B.index)), len(B.index.difference(Bv.index))


def stretch_fits(P, S, R):
    """The fits of parts 2 and 3 and the largest difference from the cohort's features where both pm >= WINDOW."""
    _, B, _ = s06.analysis_rows(P, S)
    full = R.set_index("id").reindex(B.index)
    long = (full["LAD_pm"] >= WINDOW) & (full["CX_pm"] >= WINDOW) & full["asym_p"].notna()
    diff = (float(np.nanmax(np.abs(full.loc[long, "angle_p"] - B.loc[long, "angle"]))) if long.any() else np.nan,
            float(np.nanmax(np.abs(full.loc[long, "asym_p"] - B.loc[long, "asym"]))) if long.any() else np.nan)
    fits = {"Main features, main rows": fit(B)}
    moved = {}
    for k, label in (("p", "Proximal stretch"), ("s", "Stretch 3-8 mm")):
        f, gained, lost = variant_fits(P, S, R, k, label)
        fits |= f
        moved[label] = (gained, lost)
    return fits, diff, moved, int(long.sum())


# ---------------------------------------------------------------- report

def report(s, fits, diff, moved, n_long, reasons):
    L = [f"# Bifurcation features and the proximal segment\n",
         f"Written by `{Path(__file__).name}` (exploratory, not prespecified, run after the outcome was seen). Proximal "
         f"length from the bifurcation point O to the proximal/mid boundary (helpers.split). Counts 1-4 shown as <5.\n",
         f"## 1. Proximal segment under {WINDOW:.0f} mm, main bifurcation model ({s['n']} participants)\n",
         f"No LAD: {helpers.count(s['missing']['LAD'])}; no LCx: {helpers.count(s['missing']['CX'])}.\n"]
    L += helpers.md_table(["segment", f"under {WINDOW:.0f} mm, n (%)"], s["rows"])
    L += ["By the rule that set the proximal/mid boundary:\n"]
    L += helpers.md_table(["segment", "rule", "participants", f"under {WINDOW:.0f} mm, n (%)"], s["by_rule"])
    L += ["Proximal length (mm), percentiles:\n"]
    L += helpers.md_table(["segment"] + [f"P{p}" for p in PCT], s["pct"])
    L += [f"## 2-3. Features from the proximal stretch only, and from a fixed stretch of 3 to 8 mm\n",
          f"Each daughter's stretch runs from {NEAR:.0f} mm every {STEP} mm up to the end of its own proximal "
          f"segment, at most {WINDOW:.0f} mm; at least {MIN_POINTS} depths, else missing. No requirement that the "
          f"daughter reach {WINDOW:.0f} mm.\n",
          f"Check: in the {helpers.count(n_long)} main-model participants with both proximal segments >= "
          f"{WINDOW:.0f} mm, the largest difference from the cohort's features is {diff[0]:.3g} degrees for the "
          f"angle and {diff[1]:.3g} for a (should be 0).\n",
          f"The fixed stretch of part 3 runs from {SHIFTED[0]:.0f} to {SHIFTED[-1]:.0f} mm in both daughters "
          f"({len(SHIFTED)} depths), each daughter reaching {SHIFTED[-1]:.0f} mm.\n"]
    L += helpers.md_table(["stretch", "gained against the main model", "lost against the main model"],
                          [[k, helpers.count(g), helpers.count(l)] for k, (g, l) in moved.items()])
    for label, r in reasons.items():
        L += [f"Reason per analysed participant ({label}):\n"]
        L += helpers.md_table(["reason", "participants"], [[k, helpers.count(v)] for k, v in r.items()])
    rows = []
    for name, r in fits.items():
        (ao, al, ah, ap), (bo, bl, bh, bp) = (r["or"][t] for t in TERMS)
        rows.append([name, helpers.count(r["n"]), helpers.count(r["events"]), f"{r['lr']:.2f}", f"{r['p']:.2g}",
                     f"{ao:.2f} ({al:.2f} to {ah:.2f}), p = {ap:.2g}", f"{bo:.2f} ({bl:.2f} to {bh:.2f}), p = {bp:.2g}",
                     f"{r['sd'][0]:.1f} / {r['sd'][1]:.3f}"])
    L += ["Bifurcation model (any plaque in the pLAD or pLCx, six risk factors and log follow-up; LR test q = 2; OR per "
          "SD of the rows of each fit, Wald 95% CI and Wald p, secondary to the LR test):\n"]
    L += helpers.md_table(["features, rows", "participants", "with plaque", "LR", "p", "angle OR", "abs(a) OR",
                           "SD angle / SD abs(a)"], rows)
    return "\n".join(L)


# ---------------------------------------------------------------- check

def check():
    assert stretch_depths(5.9) is None and len(stretch_depths(6.0)) == 3 and len(stretch_depths(30.0)) == 11
    assert stretch_depths(7.2)[-1] == 7.0 and stretch_depths(np.nan) is None
    # two straight daughters 75 degrees apart from O: the angle does not depend on the stretch
    s = np.arange(0, 40.01, 0.5)
    t = np.radians(37.5)
    lad = (np.c_[s * np.cos(t), s * np.sin(t), 0 * s], s)
    cx = (np.c_[s * np.cos(t), -s * np.sin(t), 0 * s], s)
    for pl, pc in ((30, 30), (6.0, 30), (7.3, 6.4)):
        assert abs(stretch_angle(lad, cx, stretch_depths(pl), stretch_depths(pc)) - 75) < 1e-6
    # a daughter that bends after 7 mm: the full stretch sees the bend, the proximal stretch to 7 mm does not
    bend = s.copy()
    Yb = np.c_[s * np.cos(t), -s * np.sin(t), np.where(s > 7, (s - 7) ** 2 / 2, 0)]
    a_full = stretch_angle(lad, (Yb, bend), stretch_depths(30), stretch_depths(30))
    a_prox = stretch_angle(lad, (Yb, bend), stretch_depths(30), stretch_depths(7.0))
    assert abs(a_prox - 75) < 1e-6 and abs(a_full - 75) > 1, (a_full, a_prox)
    # counts
    rng = np.random.default_rng(0)
    n = 200
    R = pd.DataFrame({"id": [str(i) for i in range(n)],
                      "LAD_pm": np.r_[np.full(30, 8.0), np.full(n - 30, 20.0)],
                      "CX_pm": np.r_[np.full(10, 9.0), np.full(15, 12.0), np.full(n - 25, 15.0)],
                      "LAD_rule": rng.choice(["labelled branch", "fraction of length; m/d at D2"], n),
                      "CX_rule": "labelled branch"})
    got = {r[0]: r[1] for r in summarise(R)["rows"]}
    assert got == {"Proximal LAD": "30 (15.0)", "Proximal LCx": "10 (5.0)", "Either": "30 (15.0)",
                   "Both": "10 (5.0)"}, got
    # fits on simulated persons: the main and the proximal-stretch features agree where nothing is cut
    m = 600
    P = pd.DataFrame({"status": "analysed", "risk_ok": True, "years": rng.uniform(8, 12, m),
                      "male": rng.integers(0, 2, m), "smoking": rng.integers(0, 2, m),
                      **{c: rng.normal(0, 1, m) for c in s06.CONTINUOUS},
                      "angle": rng.normal(75, 25, m), "asym": rng.normal(0, 0.2, m)},
                     index=pd.Index([str(i) for i in range(m)]))
    P["bif_y"] = (rng.uniform(size=m) < 0.3).astype(float)
    R = pd.DataFrame({"id": P.index, "LAD_pm": 20.0, "CX_pm": 20.0, "angle_p": P["angle"].to_numpy(),
                      "asym_p": P["asym"].to_numpy(), "angle_s": P["angle"].to_numpy() + rng.normal(0, 5, m),
                      "asym_s": P["asym"].to_numpy()})
    R.loc[100:129, "angle_s"] = np.nan
    R.loc[:49, "LAD_pm"], R.loc[:49, "angle_p"] = 7.0, P["angle"].to_numpy()[:50] + 5
    R.loc[50:59, ["angle_p", "asym_p"]] = np.nan
    S = pd.DataFrame({"id": [], "seg": [], "T": [], "y": [], "risk_ok": []})
    orig = helpers.models
    helpers.models = lambda P_, S_: (S_, P_[P_["angle"].notna() & P_["asym"].notna() & P_["bif_y"].notna()
                                          & P_["risk_ok"]])
    try:
        fits, diff, moved, n_long = stretch_fits(P, S, R)
    finally:
        helpers.models = orig
    assert diff == (0.0, 0.0) and moved["Proximal stretch"] == (0, 10) and n_long == m - 60, (diff, moved, n_long)
    assert moved["Stretch 3-8 mm"] == (0, 30), moved
    assert (fits["Proximal stretch, own complete cases"]["n"] == m - 10
            == fits["Main features, the same rows as proximal stretch"]["n"])
    assert fits["Stretch 3-8 mm, own complete cases"]["n"] == m - 30 == fits["Main features, the same rows as stretch 3-8 mm"]["n"]
    print(report(summarise(R.assign(LAD_rule="x", CX_rule="x")), fits, diff, moved, n_long,
                 {"proximal stretch": {"ok": m - 10, "no shared O": 10}, "stretch 3-8 mm": {"ok": m - 30}}))
    print("bifurcation_window check passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated checks, no data")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort --rows)")
    ap.add_argument("--rows", default=None, help="folder for the per-participant rows (individual data, server only)")
    ap.add_argument("--from-rows", action="store_true", help="reuse the per-participant rows of an earlier run")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "bifurcation_window.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    from helpers import OUT_DIR
    rows = Path(args.rows or Path(OUT_DIR) / "bifurcation_window")
    bl, fu = helpers.cohort_sheets()
    have, F = helpers.load_rows(Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables"))
    _, P, S = helpers.cohort(bl, fu, have, F)
    A = P[(P["status"] == "analysed") & P["risk_ok"] & P["bif_y"].notna() & (P["years"] > 0)]
    if args.from_rows:
        R = pd.read_csv(rows / "bifurcation_window.csv", dtype={"id": str})
    else:
        rows.mkdir(parents=True, exist_ok=True)
        R = participant_rows(sorted(map(str, A.index), key=int), args.workers)
        R.to_csv(rows / "bifurcation_window.csv", index=False)
    _, B, _ = s06.analysis_rows(P, S)
    s = summarise(R.set_index("id").reindex(B.index).reset_index())
    fits, diff, moved, n_long = stretch_fits(P, S, R)
    reasons = {"proximal stretch": R["reason_p"].value_counts().to_dict(),
               "stretch 3-8 mm": R["reason_s"].value_counts().to_dict()}
    text = report(s, fits, diff, moved, n_long, reasons)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    print(f"written to {args.out}; rows in {rows}")


if __name__ == "__main__":
    sys.exit(main())
