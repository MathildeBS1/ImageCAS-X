"""Statistical Analysis (sec:method-models): study cohort, outcome and covariates; every number of Results sec:results-cohort.

    python CGPS_data/thesis_final/s04_statistical_model.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/s04_statistical_model.py --check               # every check of this section, no data

Commands (each was a script of its own until 2026-12-06; its docstring is DOC_<COMMAND> below):
  cohort                 Every number of Results §Study Cohort (Thesis_coronary/content/results/01_cohort.tex, sec:results-cohort).

Shared functions are in helpers.py.
"""


import argparse
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

import helpers


# ====================================================================================================
# cohort: was CGPS_data/thesis_final/cohort_tables.py
# ====================================================================================================

DOC_COHORT = """Every number of Results §Study Cohort (Thesis_coronary/content/results/01_cohort.tex, sec:results-cohort).

    python CGPS_data/thesis_final/s04_statistical_model.py cohort [--limit N] [--workers 8] [--out MD] [--rows DIR] [--from-rows]
    python CGPS_data/thesis_final/s04_statistical_model.py cohort --check   # synthetic numbers, needs no data

One report whose sections follow the section one to one: the flowchart (fig:results-flow), the missing values
(tab:results-missing), the participant characteristics (tab:results-characteristics), where plaque developed
(tab:results-location) and the geometric features (tab:results-features). Written 2026-11-25 to replace the \\mock{}
numbers of the section.

Rules (user, 2026-11-25, for this script):
  cohort        plaque-free baseline: BL ct_cag_sis == 0 and ct_cag_sss == 0 (CGPS_data/CLAUDE.md).
  image quality a participant is excluded when FU ct_cag_uneval or ct_cag_incomplete is set (the whole-scan flag),
                or has no FU row.
  tracer        excluded without both pruned BL tracer files (helpers.tracer_ids).
  outcome       incident plaque (user, 2026-12-09/10, plaque development only; moderate or worse from 2026-12-04 to
                2026-12-09): a segment developed plaque when its FU grade is minimal or worse; unevaluable or missing
                = no outcome. A participant developed plaque when any of the 17 FU segments is minimal or worse. The
                bifurcation outcome is the proximal LAD or proximal LCx minimal or worse, and is missing when either
                of the two is not graded. No other outcome. --cohort plaque is out of the thesis since 2026-12-10
                (kept for the exploratory scripts) and is no longer run by run_all.sh.
  analysed      the analysed cohort of the text (user, 2026-11-26) is the tracer cohort with all six risk factors
                and the follow-up time (R in report); the location and feature tables and the reasons for a missing
                feature are over it. The flow keeps the tracer cohort (A) as a step.
  missing       complete cases in both models: a segment without curvature leaves the curvature model as a row; a
                participant without the angle or the asymmetry leaves the bifurcation model. Both models also need
                the six risk factors and the follow-up time.
  features      the cohort's own functions on the tracer tree, split once per participant (as
                s03_reliability.tree_features): helpers.artery_curvature per segment,
                helpers.angle_with_reason and helpers.tree_asymmetry on the tree's own lumen surface.
Follow-up years are FU minus BL scandate (progression_who_pooled.build). The risk factors are the columns of
progression_who_pooled.SCORE2_COLS, copied here so the model script is not imported.

The feature run is slow (meshes), so the feature rows are saved in --rows (cohort_features.csv, individual data,
stays on the server) and --from-rows rebuilds the report from them and the sheets.

Section 2 also counts the reasons for a missing curvature in segments over the nine (2026-12-07, user: the curvature
reason rows of tab:results-missing).

Writes cohort_tables.md in results/: aggregates only, counts 1-4 shown as <5 with their percentage kept
(user), means and SDs only from MIN_CELL values, medians and IQRs only from QUARTILE_MIN (cgps_stats).
"""


def share(y):
    """'pct (k/n)' of a 0/1 series without NaN; empty below MIN_CELL values."""
    from helpers import MIN_CELL, count, count_of
    y = pd.Series(y).dropna()
    n, k = len(y), int(y.sum())
    return "" if n < MIN_CELL else f"{100 * k / n:.1f} ({count_of(k, n)}/{count(n)})"


def med_iqr(x, nd=1):
    from helpers import QUARTILE_MIN
    x = pd.Series(x, dtype=float).dropna()
    if len(x) < QUARTILE_MIN:
        return ""
    q1, m, q3 = np.percentile(x, [25, 50, 75])
    return f"{m:.{nd}f} ({q1:.{nd}f} to {q3:.{nd}f})"


def report(flow, P, S, which="plaque_free"):
    from helpers import MIN_CELL, count

    A = P[P["status"] == "analysed"]
    R = A[A["risk_ok"]]  # the analysed cohort of the thesis text (user, 2026-11-26): A with all risk factors and follow-up
    curv, bif = helpers.models(P, S)
    dev = R[R["developed"] == 1]
    L = ["# Study cohort: every number of sec:results-cohort (cohort_tables.py)\n" if which == "plaque_free" else
         f"# Secondary cohort ({helpers.COHORTS[which]}): the cohort tables (sec:method-secondary)\n",
         (f"{helpers.COHORTS[which].capitalize()}; FU whole-scan quality flag; pruned BL tracer files; complete cases in both models. "
          f"Counts 1-4 shown as <5 with their percentage kept; means from {MIN_CELL} values. Rules in the script header.\n")]

    # 1 flow
    L += ["## 1. Flow (fig:results-flow)\n"] + helpers.md_table(["step", "participants"], [(k, count(v)) for k, v in flow.items()])
    no_curv = A[A[[f"T_{s}" for s in helpers.SEGS]].isna().all(axis=1)]
    L += helpers.md_table(["analysed cohort", "value"], [
        ("developed plaque, n (%)", helpers.n_pct(A["developed"].sum(), A["developed"].notna().sum())),
        ("with all risk factors and follow-up (analysed cohort of the text)", count(len(R))),
        ("  of these developed plaque, n (%)", helpers.n_pct(R["developed"].sum(), R["developed"].notna().sum())),
        ("  of these follow-up, years, median (IQR)", med_iqr(R["years"])),
        ("developed plaque: outcome missing (all segments ungraded)", count(A["developed"].isna().sum())),
        ("follow-up, years, median (IQR)", med_iqr(A["years"])),
        ("curvature model: participants", count(curv["id"].nunique())),
        ("curvature model: segments", count(len(curv))),
        ("curvature model: segments with plaque", count(int(curv["y"].sum()))),
        ("left out of the curvature model: no curvature in any segment", count(len(no_curv))),
        ("bifurcation model: participants", count(len(bif))),
        ("bifurcation model: plaque in the proximal LAD or LCx", count(int(bif["bif_y"].sum()))),
        ("left out of the bifurcation model: no asymmetry", count(A["asym"].isna().sum())),
        ("left out of the bifurcation model: no angle", count(A["angle"].isna().sum())),
    ])

    # 2 missing values
    rows = [("Follow-up image quality too low", "-", count((P["status"] == "fu_quality").sum()),
             share(R["developed"]), "not graded"),
            ("No tracer centerlines", "any segment", count((P["status"] == "no_tracer").sum()),
             share(A["developed"]), share(P.loc[P["status"] == "no_tracer", "developed"])),
            ("Missing risk factor or follow-up", "any segment", count((~A["risk_ok"]).sum()),
             share(A.loc[A["risk_ok"], "developed"]), share(A.loc[~A["risk_ok"], "developed"]))]
    B = A[A["risk_ok"] & A["bif_y"].notna()]
    for col, name in (("angle", "No bifurcation angle"), ("asym", "No LAD/LCx asymmetry")):
        rows.append((name, "proximal LAD or LCx", count(B[col].isna().sum()),
                     share(B.loc[B[col].notna(), "bif_y"]), share(B.loc[B[col].isna(), "bif_y"])))
    C = S[S["risk_ok"].astype(bool) & S["y"].notna()]
    for s in helpers.SEGS:
        c = C[C["seg"] == s]
        rows.append((f"No curvature: {helpers.SEG_LABEL[s]}", "same segment", count(c["T"].isna().sum()),
                     share(c.loc[c["T"].notna(), "y"]), share(c.loc[c["T"].isna(), "y"])))
    L += ["## 2. Missing values (tab:results-missing)\n",
          "Developed plaque, % (k/n), among those kept and those left out, on the outcome of the model.\n"]
    L += helpers.md_table(["left out", "outcome", "n left out", "kept", "left out"], rows)
    unevaluable = [(helpers.SEG_LABEL[s], count(A[f"y_{s}"].isna().sum())) for s in helpers.SEGS]
    L += ["Segments without an FU grade in the analysed cohort (no outcome, not in the curvature model):\n"]
    L += helpers.md_table(["segment", "n"], unevaluable)
    reasons = [("angle", r, count(n)) for r, n in R.loc[R["angle"].isna(), "reason_angle"].fillna("unknown").value_counts().items()]
    reasons += [("asymmetry", r, count(n)) for r, n in R.loc[R["asym"].isna(), "reason_asym"].fillna("unknown").value_counts().items()]
    for a in helpers.ARTERIES:
        miss = R[R[[f"T_{s}" for s in helpers.NAMES[a]]].isna().any(axis=1)]
        why = miss[f"reason_{a}"].fillna("unknown").replace("ok", "fewer than two profile points")
        reasons += [(f"curvature {helpers.ARTERY_LABEL[a]} (a segment missing)", r, count(n)) for r, n in why.value_counts().items()]
    L += ["Reasons for a missing feature (analysed cohort):\n"] + helpers.md_table(["feature", "reason", "participants"], reasons)
    # in segments, over the curvature rows of the table above (the curvature reason rows of tab:results-missing)
    art_of = {s: a for a in helpers.ARTERIES for s in helpers.NAMES[a]}
    gone = C[C["T"].isna()]
    why = pd.Series([P.at[i, f"reason_{art_of[s]}"] for i, s in zip(gone["id"], gone["seg"])], dtype=object)
    why = why.fillna("unknown").replace("ok", "fewer than two profile points")
    L += [f"Reasons for a missing curvature, in segments over the nine ({count(len(gone))} segments, the curvature rows "
          "above):\n"] + helpers.md_table(["reason", "segments"], [(r, count(n)) for r, n in why.value_counts().items()])

    # 3 characteristics
    groups = {"study cohort": R,  # the 962 of the thesis text (R, not A; 2026-12-27)
              "developed plaque": R[R["developed"] == 1],
              "did not develop plaque": R[R["developed"] == 0],
              "excluded, image quality": P[P["status"] == "fu_quality"]}
    rows = [("n", *(count(len(g)) for g in groups.values()))]
    for k, name, nd in (("age", "Age, years, mean (SD)", 1), ("male", "Men, n (%)", None),
                        ("smoking", "Current smoking, n (%)", None), ("sbp", "Systolic blood pressure, mmHg, mean (SD)", 0),
                        ("tc", "Total cholesterol, mmol/L, mean (SD)", 1), ("hdl", "HDL cholesterol, mmol/L, mean (SD)", 1)):
        rows.append((name, *(helpers.n_pct(g[k].sum(), g[k].notna().sum()) if nd is None else helpers.mean_sd(g[k], nd)
                             for g in groups.values())))
    rows.append(("Follow-up, years, median (IQR)", *(med_iqr(g["years"]) for g in groups.values())))
    for d in ("right", "co-dominant", "left"):
        rows.append((f"Dominance {d}, n (%)", *(helpers.n_pct((g["dominance"] == d).sum(), g["dominance"].notna().sum())
                                                 for g in groups.values())))
    rows.append(("missing values (any row)", *(count((~g[list(helpers.RISK) + ["years"]].notna().all(axis=1)).sum())
                                               for g in groups.values())))
    L += ["## 3. Participant characteristics (tab:results-characteristics)\n"] + helpers.md_table(["", *groups], rows)

    # 4 location
    n_dev = len(dev)
    grid = [(helpers.ARTERY_LABEL[a], *(helpers.n_pct((dev[f"y_{s}"] == 1).sum(), n_dev) for s in helpers.NAMES[a]),
             helpers.n_pct((dev[[f"y_{s}" for s in helpers.NAMES[a]]] == 1).any(axis=1).sum(), n_dev)) for a in helpers.ARTERIES]
    in_three = (dev[[f"y_{s}" for s in helpers.SEGS]] == 1).any(axis=1)
    L += ["## 4. Where plaque developed (tab:results-location)\n",
          f"n (% of the {count(n_dev)} in the analysed cohort (all risk factors and follow-up) who developed "
          "plaque).\n"]
    L += helpers.md_table(["artery", *helpers.PARTS, "any segment"], grid)
    L += helpers.md_table(["", "n (%)"], [
        ("LAD, LCx or RCA", helpers.n_pct(in_three.sum(), n_dev)),
        ("LM or side branch only", helpers.n_pct((~in_three).sum(), n_dev)),
        ("proximal LAD or proximal LCx (bifurcation outcome)", helpers.n_pct((dev["bif_any"] == 1).sum(), n_dev)),
    ])

    # 5 features
    rows = [("Bifurcation angle, degrees", count(R["angle"].notna().sum()), helpers.mean_sd(R["angle"]), med_iqr(R["angle"])),
            ("abs(a)", count(R["asym"].notna().sum()), helpers.mean_sd(R["asym"].abs(), 3), med_iqr(R["asym"].abs(), 3)),
            ("a = ln(D_LCx / D_LAD)", count(R["asym"].notna().sum()), helpers.mean_sd(R["asym"], 3), med_iqr(R["asym"], 3))]
    deg = np.degrees  # curvature in 1/mm (rad/mm) -> degrees per mm
    rows += [(f"Curvature {helpers.SEG_LABEL[s]}, degrees/mm", count(R[f"T_{s}"].notna().sum()),
              helpers.mean_sd(deg(R[f"T_{s}"]), 2), med_iqr(deg(R[f"T_{s}"]), 2)) for s in helpers.SEGS]
    L += ["## 5. Geometric features (tab:results-features)\n", f"The {count(len(R))} participants of the analysed cohort (all risk factors and follow-up).\n"]
    L += helpers.md_table(["feature", "available", "mean (SD)", "median (IQR)"], rows)
    return "\n".join(L)


def run(limit=None, workers=1, which="plaque_free"):
    """(bl, fu, have, F): the sheets, the tracer ids and the feature rows of the participants of the cohort (which)
    with tracer files that pass the image-quality rule."""
    bl, fu = helpers.cohort_sheets()
    have = helpers.tracer_ids()
    _, P, _ = helpers.cohort(bl, fu, have, pd.DataFrame({"id": []}), which)
    ids = sorted(P.index[P["status"] == "analysed"], key=int)[:limit]
    return bl, fu, have, helpers.features(ids, workers)


def save_rows(have, F, folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    F.to_csv(folder / "cohort_features.csv", index=False)
    (folder / "cohort_tracer_ids.txt").write_text("\n".join(sorted(have)), encoding="utf-8")


def check_cohort():
    bl, fu, have, F = helpers.synthetic()
    flow, P, S = helpers.cohort(bl, fu, have, F)
    _, P0, _ = helpers.cohort(bl, fu, have, pd.DataFrame({"id": []}))  # as run calls it, before any features exist
    assert (P0["status"] == "analysed").sum() == (P["status"] == "analysed").sum(), "cohort without features"
    assert flow["BL participants"] == 120 and flow["plaque at baseline"] == 20 and flow["plaque-free at baseline"] == 100
    assert flow["follow-up image quality too low (or no FU row)"] == 4 and flow["no tracer centerlines"] == 2
    assert flow["analysed cohort"] == 94 == 100 - 4 - 2, flow
    assert P.loc["9", "developed"] == 1 and P.loc["9", "y_plad"] == 0, "side branch only develops plaque"
    assert np.isnan(P.loc["11", "bif_y"]) and np.isnan(P.loc["11", "y_plad"]), "unevaluable pLAD: no outcome"
    assert np.isnan(P.loc["2", "developed"]), "excluded for image quality: no outcome"
    assert P.loc["10", "bif_y"] == 1 and P.loc["10", "y_mlad"] == 1 and P.loc["5", "y_mlad"] == 1
    for i, s in (("23", "plad"), ("27", "mcx")):
        assert P.loc[i, "developed"] == 1 and P.loc[i, f"y_{s}"] == 1, "mild or minimal is plaque"
    assert P.loc["23", "bif_y"] == 1
    assert not P.loc["7", "risk_ok"] and len(S) == 94 * 9
    curv, bif = helpers.models(P, S)
    assert "7" not in set(curv["id"]) and not ((curv["id"] == "21") & (curv["seg"] == "dcx")).any()
    assert len(curv) == 93 * 9 - 1 - 1, len(curv)  # 7 out (risk factor), 21 dcx (curvature), 11 plad (no grade)
    out = {"7", "11", "13", "15", "17", "19"}  # risk factor, no bif outcome, three without a, one without the angle
    assert set(bif.index) == set(P.index[P["status"] == "analysed"]) - out, sorted(set(P.index) - set(bif.index))
    assert helpers.n_pct(3, 40) == "<5 (7.5)" and helpers.n_pct(38, 40) == "hidden (95.0)" and helpers.n_pct(20, 40) == "20 (50.0)"
    assert share([1, 0, 1]) == "" and share([1, 0, 0, 0, 1, 0]) == "33.3 (<5/6)"
    text = report(flow, P, S)
    for sec in ("fig:results-flow", "tab:results-missing", "tab:results-characteristics", "tab:results-location",
                "tab:results-features"):
        assert sec in text, sec
    assert "| No LAD/LCx asymmetry | proximal LAD or LCx | <5 |" in text, text
    assert "| LM or side branch only | <5 (" in text
    assert "| fewer than two profile points | <5 |" in text, "21 dcx: curvature missing, artery ok"
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        save_rows(have, F, tmp)
        have2, F2 = helpers.load_rows(tmp)
        assert have2 == have and report(*helpers.cohort(bl, fu, have2, F2)) == text, "rows round trip"
    for i in (101, 102, 103):  # plaque at baseline, two of them moderate or worse in a segment
        bl.loc[str(i), "ct_cag_plad_stenosis"] = "moderate" if i < 103 else "mild"
    flow2, P2, S2 = helpers.cohort(bl, fu, have, F, "plaque")
    assert flow2["plaque-free at baseline"] == 100 and flow2["plaque at baseline, a segment moderate or worse"] == 2
    assert flow2[helpers.COHORTS["plaque"]] == 18 and set(P2.index) == {str(i) for i in range(103, 121)}, flow2
    assert helpers.cohort(bl, fu, have, F)[0] == flow, "default cohort unchanged by BL grades"
    assert "Secondary cohort" in report(flow2, P2, S2, "plaque")
    print("cohort_tables: all checks passed")


def main_cohort():
    ap = argparse.ArgumentParser(description=DOC_COHORT, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--out", default=None, help="default results/cohort_tables.md (_plaque.md for --cohort plaque)")
    ap.add_argument("--cohort", choices=tuple(helpers.COHORTS), default="plaque_free",
                    help="plaque-free cohort (main models) or plaque at baseline (sec:method-secondary)")
    ap.add_argument("--rows", default=None, help="folder for the saved feature rows")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants (1: no pool)")
    ap.add_argument("--from-rows", action="store_true", help="report from the feature rows of an earlier run")
    args = ap.parse_args()
    if args.check:
        check_cohort()
        return
    from helpers import OUT_DIR

    suffix = "" if args.cohort == "plaque_free" else f"_{args.cohort}"
    rows = Path(args.rows or Path(OUT_DIR) / f"cohort_tables{suffix}")
    out = args.out or str(Path(__file__).resolve().parent / "results" / f"cohort_tables{suffix}.md")
    if args.from_rows:
        bl, fu = helpers.cohort_sheets()
        have, F = helpers.load_rows(rows)
    else:
        bl, fu, have, F = run(args.limit, args.workers, args.cohort)
        save_rows(have, F, rows)
    text = report(*helpers.cohort(bl, fu, have, F, args.cohort), args.cohort)
    Path(out).write_text(text, encoding="utf-8")
    print(text)
    print(f"written to {out}; feature rows in {rows}")


# ====================================================================================================
# command line
# ====================================================================================================

COMMANDS = {
    "cohort": main_cohort,
}
CHECKS = ("cohort",)  # the commands with a --check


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
