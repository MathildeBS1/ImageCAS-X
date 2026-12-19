"""The segments with plaque by follow-up grade in all 17 segments, one bar chart: press play on the server.

    python CGPS_data/thesis_final/segment_grades_all.py            # no options needed
    python CGPS_data/thesis_final/segment_grades_all.py --check    # made-up counts, needs no data

Written 2026-12-19 (user: "make a file by itself i can just press run"). The same counts and figure as data_chapter.py
outcome_counts (plaque_segments, draw_grade_bars_all: the nine segments of the LAD, the LCx and the RCA in purple, the
LM and the side branches in grey), without the rest of outcome_counts.

Inputs, found by themselves:
    sheets        helpers.BL_PATH and helpers.FU_PATH
    cohort rows   the newest <date>/cohort_tables under helpers.OUT_DIR with cohort_features.csv (the analysed cohort
                  of Results); without one, every participant with a gradable follow-up scan, centerlines and lumen
Writes results/<today>/segment_grades_all_plaque_free.pdf/png and segment_grades_all.md (the counts in the figure,
per segment and grade; exact counts: check the data rules before they leave the server).
"""

import argparse
import sys
import tempfile
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helpers  # noqa: E402
import data_chapter as dc  # noqa: E402
from profile_beta_nine import newest  # noqa: E402


def write(n, folder):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "segment_grades_all.md").write_text(dc.plaque_report({"clean": n}), encoding="utf-8")
    return dc.draw_grade_bars_all(n, folder / dc.GRADE_BARS_ALL_FILES["clean"])


def check():
    by = dict(zip(helpers.SEGS, (30, 25, 8, 9, 6, 2, 14, 12, 4)))
    other = dict(zip(dc.OTHER_SEGS, (2, 5, 3, 1, 4, 2, 0, 1)))
    split = lambda k: {"Minimal": k - k // 2 - k // 5, "Mild": k // 2, "Moderate or worse": k // 5}  # noqa: E731
    n = {"plaque": sum(by.values()) + sum(other.values()), "participants": 60, "by segment": by,
         "other": sum(other.values()), "other by segment": other,
         "by segment grade": {sg: split(k) for sg, k in by.items()},
         "other by segment grade": {sg: split(k) for sg, k in other.items()}}
    n["other grade"] = {g: sum(d[g] for d in n["other by segment grade"].values()) for g in split(0)}
    with tempfile.TemporaryDirectory() as d:
        files = write(n, Path(d))
        text = (Path(d) / "segment_grades_all.md").read_text()
        assert sorted(f.name for f in files) == ["segment_grades_all_plaque_free.pdf", "segment_grades_all_plaque_free.png"]
    assert all(dc.SEG_NAMES[sg] in text for sg in dc.OTHER_SEGS)
    print("segment_grades_all: all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="made-up counts, no data")
    if ap.parse_args().check:
        check()
        return
    root = Path(helpers.OUT_DIR)
    ct = newest(root, "20*/cohort_tables", lambda p: (p / "cohort_features.csv").exists())
    bl, fu = helpers.by_id(dc.load(helpers.BL_PATH)), helpers.by_id(dc.load(helpers.FU_PATH))
    linked = {i for i in helpers.tracer_ids() if helpers.tracer_lumen(i).exists()}
    analysed = dc.analysed_ids(bl, fu, ct) if ct else None
    print(f"cohort rows: {ct}" if ct else "cohort rows: none; counting every participant with a gradable follow-up "
          "scan, centerlines and lumen, not only the analysed cohort of Results")
    n = dc.plaque_segments(bl, fu, linked, analysed)["clean"]
    folder = Path(__file__).resolve().parent / "results" / date.today().isoformat()
    files = write(n, folder)
    print("\n".join(str(f) for f in [*files, folder / "segment_grades_all.md"]))


if __name__ == "__main__":
    main()
