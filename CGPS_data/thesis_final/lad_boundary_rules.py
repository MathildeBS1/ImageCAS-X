"""Which rule set the LAD segment boundaries in the curvature profile model: press play on the server.

    python CGPS_data/thesis_final/lad_boundary_rules.py            # no options needed
    python CGPS_data/thesis_final/lad_boundary_rules.py --check    # simulated rows, needs no data

Written 2026-12-16 (user: "do we have a number for how many did not have a second diagonal so therefore the end of the
mid varied"; "make it a file I can run on its own"), for the Discussion limitation on the landmark boundaries
(sec:disc-profile). Counts only, exploratory.

helpers.landmark_cuts sets the pLAD/mLAD boundary at a labelled D1 (else the first long unlabelled branch, else 0.25 of
the LAD length) and the mLAD/dLAD boundary at a labelled D2, else at helpers.LAD_MD_FRAC (0.29) of the distance from
the pLAD/mLAD boundary to the end of the LAD; the rule string ends in "; m/d at D2" only when a D2 set it.

Rows: the participants of the pLAD and mLAD profile models (s06.profile_rows on the newest cohort rows and curves of
run_all.sh under helpers.OUT_DIR, as profile_beta_nine.py finds them). For each, the LAD is split again from the
CoronaryExplorer tree (helpers.split, as in the cohort). Per model: participants by the rule of each boundary of the
segment (pLAD: its end at D1; mLAD: its start at D1 and its end at D2), with the outcome share and the segment length
(mm) by rule. Writes
--out (default results/<today>/lad_boundary_rules.md); in run_all.sh since 2026-12-16 (Discussion sec:disc-profile); aggregates only (counts 1-4 as <5, percentages kept).
"""

import argparse
import os
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helpers  # noqa: E402
import s06_association_prediction as s06  # noqa: E402
from profile_beta_nine import newest  # noqa: E402


def start_rule(rule):
    """Rule of the pLAD/mLAD boundary: labelled branch (D1), long branch or fraction of length."""
    return rule.split(";")[0] if isinstance(rule, str) else "no LAD"


def end_rule(rule):
    """Rule of the mLAD/dLAD boundary."""
    if not isinstance(rule, str):
        return "no LAD"
    return "labelled D2" if "m/d at D2" in rule else f"{helpers.LAD_MD_FRAC} of the remaining length (no D2)"


def participant_row(pid):
    try:
        arts = helpers.split(*helpers.graph(helpers.tracer_tree(pid)), roots=helpers.tracer_ostia(pid))
    except Exception as ex:  # noqa: BLE001 - counted
        return {"id": pid, "rule": None, "pm": np.nan, "md": np.nan, "error": type(ex).__name__}
    if "LAD" not in arts:
        return {"id": pid, "rule": None, "pm": np.nan, "md": np.nan, "error": ""}
    pm, md, _, rule, _, _ = arts["LAD"]
    return {"id": pid, "rule": rule, "pm": pm, "md": md, "error": ""}


def participant_rows(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            return pd.DataFrame(pool.map(participant_row, ids, chunksize=4))
    return pd.DataFrame([participant_row(pid) for pid in ids])


def summarise(R, L, seg):
    """Report lines for one model. R: its profile rows (id, y); L: participant_rows indexed by id; seg: plad (its end
    is the pLAD/mLAD boundary) or mlad (both boundaries)."""
    D = R[["id", "y"]].join(L, on="id")
    D["start"], D["end"] = D["rule"].map(start_rule), D["rule"].map(end_rule)
    D["length"] = D["pm"] if seg == "plad" else D["md"] - D["pm"]
    lab = helpers.SEG_LABEL[seg]
    bounds = [("start", "pLAD/mLAD boundary (D1)")] + ([("end", "mLAD/dLAD boundary (D2)")] if seg == "mlad" else [])
    n = len(D)
    out = []
    for col, title in bounds:
        rows = []
        for rule, g in D.groupby(col):
            q = np.nanpercentile(g["length"], [25, 50, 75]) if g["length"].notna().sum() >= helpers.MIN_CELL \
                else [np.nan] * 3
            rows.append((rule, helpers.n_pct(len(g), n), helpers.n_pct(g["y"].sum(), len(g)),
                         "-" if np.isnan(q[1]) else f"{q[1]:.1f} ({q[0]:.1f} to {q[2]:.1f})"))
        out += [f"{title}:", ""] + helpers.md_table(
            ["rule", "participants, n (%)", "with the outcome, n (%)", f"{lab} length, mm, median (IQR)"], rows)
    return out


def report(res, n_err):
    L = ["# Rules of the LAD segment boundaries in the curvature profile models", "",
         f"Landmark rule (helpers.landmark_cuts): pLAD/mLAD at a labelled D1, else the first long unlabelled branch, "
         f"else 0.25 of the LAD length; mLAD/dLAD at a labelled D2, else {helpers.LAD_MD_FRAC} of the distance from "
         "the pLAD/mLAD boundary to the end of the LAD. Rows: the participants of each profile model (s06.profile_rows). "
         "Outcome: any plaque in that segment. Counts 1-4 shown as <5, percentages kept; length quartiles only for "
         f"groups of at least {helpers.MIN_CELL}.", ""]
    if n_err:
        L += [f"Trees that could not be split again: {helpers.count(n_err)}.", ""]
    for seg, lines in res.items():
        L += [f"## {helpers.SEG_LABEL[seg]} profile model", ""] + lines
    return "\n".join(L)


def load(root):
    ct = newest(root, "20*/cohort_tables", lambda p: any(p.iterdir())) or root / "cohort_tables"
    csv = newest(root, "20*/profile_grids/profile_grids.csv") or root / "profile_grids" / "profile_grids.csv"
    print(f"cohort rows: {ct}\ncurves: {csv}")
    bl, fu = helpers.cohort_sheets()
    have, F = helpers.load_rows(ct)
    _, P, S = helpers.cohort(bl, fu, have, F)
    C, _, _ = s06.analysis_rows(P, S)
    G = pd.read_csv(csv, dtype={"id": str})
    return {seg: s06.profile_rows(C, G, seg)[0] for seg in s06.PROFILE_SEGS}


def run(rows, workers):
    ids = sorted({i for R in rows.values() for i in R["id"]}, key=int)
    L = participant_rows(ids, workers).set_index("id")
    n_err = int((L["error"] != "").sum())
    return report({seg: summarise(R, L, seg) for seg, R in rows.items()}, n_err)


def check():
    rng = np.random.default_rng(1)
    ids = [str(i) for i in range(60)]
    L = pd.DataFrame({"id": ids, "pm": rng.uniform(10, 30, 60), "error": ""})
    L["md"] = L["pm"] + rng.uniform(15, 40, 60)
    L["rule"] = np.where(np.arange(60) < 40, "labelled branch; m/d at D2", "labelled branch")
    L.loc[55:, "rule"] = "fraction of length"
    L = L.set_index("id")
    R = pd.DataFrame({"id": ids, "y": (rng.random(60) < 0.3).astype(float)})
    text = report({"plad": summarise(R, L, "plad"), "mlad": summarise(R, L, "mlad")}, 0)
    assert text.count("mLAD/dLAD boundary") == 1, "the D2 table only in the mLAD model"
    assert "labelled D2 | 40 (66.7)" in text, text
    assert f"{helpers.LAD_MD_FRAC} of the remaining length (no D2) | 20 (33.3)" in text, text
    assert "fraction of length | 5 (8.3)" in text and "labelled branch | 55 (91.7)" in text, text
    assert end_rule(None) == "no LAD" and start_rule("long branch; m/d at D2") == "long branch"
    print(text)
    print("lad_boundary_rules: all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated rows, no data")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / date.today().isoformat()
                                         / "lad_boundary_rules.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    text = run(load(Path(helpers.OUT_DIR)), args.workers)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    print(text)
    print(f"written to {out}")


if __name__ == "__main__":
    main()
