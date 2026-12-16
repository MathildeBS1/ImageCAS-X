"""beta(t) of the curvature profile model in all nine segments, one figure: press play on the server.

    python CGPS_data/thesis_final/profile_beta_nine.py            # no options needed
    python CGPS_data/thesis_final/profile_beta_nine.py --check    # simulated rows, needs no data

Written 2026-12-16 (user: "i need to just press play on the file making the 9 beta"). The same fits as s06 models
(s06.profile_rows, s06.profile_fit, any plaque; pLAD and mLAD are the main models, the other seven beta(t) only) and
the same figure (s06.draw_beta, one row per artery), without the rest of s06 models.

Inputs, found by themselves under helpers.OUT_DIR:
    cohort rows   the newest <date>/cohort_tables of run_all.sh (else OUT_DIR/cohort_tables)
    curves        the newest <date>/profile_grids/profile_grids.csv that holds all nine segments; else they are made
                  here as s05 profiles does (s05.lad_grids for every artery) and saved in OUT_DIR/<today>/profile_grids
Writes results/<today>/profile_beta.pdf/png and profile_beta_nine.md (per segment participants, events, rows left
out, FVE and where the band excludes zero; aggregates only).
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


def newest(root, pattern, ok=lambda p: True):
    """The newest path root/pattern (dated folders sort by name) that passes ok, else None."""
    found = [p for p in sorted(Path(root).glob(pattern), reverse=True) if ok(p)]
    return found[0] if found else None


def has_nine(csv):
    return set(helpers.SEGS) <= set(pd.read_csv(csv, usecols=["seg"])["seg"])


def make_grids(ids, folder, workers):
    """profile_grids.csv of all nine segments for the participants ids, as s05 profiles."""
    import s05_curvature_profile as s05
    prof, meta = helpers.collect(ids, workers)
    arts = helpers.by_artery(prof, meta)
    G = pd.concat([s05.lad_grids(arts[a], ids, a)[0] for a in helpers.ARTERIES], ignore_index=True)
    folder.mkdir(parents=True, exist_ok=True)
    G.to_csv(folder / "profile_grids.csv", index=False)
    return G


def fit_nine(P, S, G):
    """{seg: profile_fit result with its missing rows} for the nine segments, in helpers.SEGS order."""
    C, _, _ = s06.analysis_rows(P, S)
    fits = {}
    for seg in helpers.SEGS:
        R, X = s06.profile_rows(C, G, seg)
        fits[seg] = s06.profile_fit(P, R, X, boot=0) if len(R) else {"n": (0, 0)}
        fits[seg]["missing"] = s06.profile_missing(S, P, G, seg)
    return fits


def write(fits, folder):
    folder.mkdir(parents=True, exist_ok=True)
    rep = s06.profile_other_report(fits)
    rep[0] = "# beta(t) of the curvature profile model in the nine segments\n"
    rep[1] = (f"Each segment its own FPCA (K = {helpers.K}) and logistic GLM, as s06 models; outcome any plaque. pLAD "
              "and mLAD are the main models (their LR tests are in association_models.md); here beta(t) with its 95% "
              "band only.\n")
    (folder / "profile_beta_nine.md").write_text("\n".join(rep), encoding="utf-8")
    rows = s06.profile_plot_rows(fits)
    return s06.draw_beta(rows, folder / "profile_beta") if rows else []


def check():
    import tempfile
    bl, fu, have, F = helpers.synthetic(n=200)
    _, P, S = helpers.cohort(bl, fu, have, F)
    P["years"] = 10 + np.random.default_rng(2).normal(0, 1, len(P))
    rng = np.random.default_rng(0)
    G = pd.DataFrame([{"id": i, "seg": s, **{f"g{j}": v for j, v in enumerate(rng.normal(size=helpers.GRID_N))}}
                      for s in helpers.SEGS for i in S["id"].unique()])
    with np.errstate(over="ignore"):
        fits = fit_nine(P, S, G)
    assert list(fits) == list(helpers.SEGS)
    with tempfile.TemporaryDirectory() as d:
        files = write(fits, Path(d))
        text = (Path(d) / "profile_beta_nine.md").read_text()
        assert sorted(f.name for f in files) == ["profile_beta.pdf", "profile_beta.png"], files
    assert all(helpers.SEG_LABEL[s] in text for s in helpers.SEGS)
    with tempfile.TemporaryDirectory() as d:
        for day, segs in (("2026-12-10", ("plad",)), ("2026-12-16", helpers.SEGS), ("2026-12-17", ("plad",))):
            (Path(d) / day / "profile_grids").mkdir(parents=True)
            pd.DataFrame({"seg": segs}).to_csv(Path(d) / day / "profile_grids" / "profile_grids.csv", index=False)
        assert newest(d, "20*/profile_grids/profile_grids.csv", has_nine).parts[-3] == "2026-12-16"
    print("profile_beta_nine: all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="simulated rows, no data")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants")
    args = ap.parse_args()
    if args.check:
        check()
        return
    today = date.today().isoformat()
    root = Path(helpers.OUT_DIR)
    ct = newest(root, "20*/cohort_tables", lambda p: any(p.iterdir())) or root / "cohort_tables"
    print(f"cohort rows: {ct}")
    bl, fu = helpers.cohort_sheets()
    have, F = helpers.load_rows(ct)
    _, P, S = helpers.cohort(bl, fu, have, F)
    csv = newest(root, "20*/profile_grids/profile_grids.csv", has_nine)
    if csv:
        print(f"curves: {csv}")
        G = pd.read_csv(csv, dtype={"id": str})
    else:
        import s05_curvature_profile as s05
        ids = sorted(s05.analysed(ct).index, key=int)
        print(f"curves: none with all nine segments; making them for {len(ids):,} participants (slow)")
        G = make_grids(ids, root / today / "profile_grids", args.workers)
    files = write(fit_nine(P, S, G), Path(__file__).resolve().parent / "results" / today)
    print("\n".join(str(f) for f in files))


if __name__ == "__main__":
    main()
