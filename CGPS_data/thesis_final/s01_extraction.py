"""Coronary Centerline and Lumen Extraction (sec:method-tracer) and the division into segments (sec:method-split, Appendix sec:app-split).

    python CGPS_data/thesis_final/s01_extraction.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/s01_extraction.py --check               # every check of this section, no data

Commands (each was a script of its own until 2026-12-06; its docstring is DOC_<COMMAND> below):
  labels                 Read the in-house tracer centerlines (sec:method-tracer) into the tree structure of the Medis trees.
  split                  Split the LAD, LCx and RCA of each centerline tree into proximal / mid / distal (SCCT).
  tracer_probe           Show the file format of the in-house tracer centerlines, so tracer_io.py can be written from it.
  lumen_probe            Show the format of the tracer's lumen predictions, so the daughter asymmetry can be read from them.
  trace_origin           Where do the tracer points of the divided LM, LAD and LCx come from? Tells whether a wrongly labelled
  bifurcation_point      What is the bifurcation point O in Kit's delivered centerlines? Checks the sentence of sec:method-angle
  split_check            Does the trunk split (split_trunks.py) put each segment where Medis and the visual analysis have it?
  split_figure           Is the visual-analysis plaque in a split segment with a Medis contour? Two Medis trees side by

Shared functions are in helpers.py.
"""


import argparse
import io
import json
import pickle
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import cKDTree

import helpers
from helpers import (ARTERY_OF, contour_diameter, contour_files, contour_points, count, COVERS, describe, graph, NAMES,
    OFF_TRUNK, OUT_DIR, pct, split, suppress, table, visual, yes)


# ====================================================================================================
# labels: was CGPS_data/thesis_final/tracer_io.py
# ====================================================================================================

DOC_LABELS = """Read the in-house tracer centerlines (sec:method-tracer) into the tree structure of the Medis trees.

    python CGPS_data/thesis_final/s01_extraction.py labels --labels [--src TRACER_FOLDER] [--n N]   # label map table

    from helpers import tracer_tree
    tracer_tree(pid)  # [(points in LPS mm, label per point), ...], as helpers.tree_points

Files (tracer_probe.md, 2026-11-18): /data/kimbr/centerlines_for_mathilde/BL_<id>.coronary_{left,right}_
centerline[_ostium_pruned].vtk, legacy VTK 5.1, one LINES cell per branch, step 0.5 mm. The points are in
the LPS mm frame of the Medis trees (bounds agree within about 1 mm), so no mapping is applied. The
_ostium_pruned files are read: the stub the tracer grows into the aorta before the ostium is cut off.
Each point carries an integer code (point data segment_voted). The files hold no lumen (no radius, ring or
contour array), so the daughter asymmetry cannot be computed from them (s02_features.tracer_rings).

The codes are not the SCCT numbers (the right tree carries 9, 10 and 11). CODES maps them, per side, to the
split_trunks names. It was filled on 2026-11-18 from tracer_labels.md (--labels: for each code, the label of
the nearest Medis tree point within 2 mm, over the 600 Medis participants); confirm it with Kit.
  left   1 lm (79% of points nearest Medis LM), 2 lad (87% p/m/dLAD), 3 cx (69% cx/pCx), 4 d1 (76%),
         5 d2 (43%; d1 24%), 6 om1 (44%), 7 om2 (om1 52%: a second obtuse marginal), 8 im (75%)
  right  9 rca (88% p/m/dRCA), 10 pda (72%), 11 pla (81%)
Not mapped (None, unlabelled side branches): left 11 (30 points), 12 (cx 42%, pla 16%, pda 12%; about
40 participants, distal LCx or its posterior branches), 13 (unlabelled 46%), 14 (Medis code 21 51%, d2 13%);
in fewer than five right trees 2 (dlad), 3 and 13. They count as side branches for the landmark rule only by
their length. Codes are mapped per side, so a stray LAD code in a right tree does not become an LAD.
"""


NEAR = 2.0


def label_table(src=helpers.TRACER_DIR, medis=helpers.MEDIS_TREES, n=None):
    """Per side and tracer code: participants, points, the share of points with a Medis point within NEAR
    mm, and the shares of the nearest Medis labels among those."""
    trees = {helpers.id_from_name(p.name): p for p in Path(medis).rglob("*.vtk")}
    helpers.read_label_codes((f, f) for f in trees.values())  # names for Medis codes a file leaves unnamed
    ids = sorted(helpers.tracer_ids(src) & set(trees), key=int)[:n]
    people, points, near, lab = Counter(), Counter(), Counter(), defaultdict(Counter)
    failed = 0
    for pid in ids:
        try:
            medis = helpers.tree_points(trees[pid])
            M = np.concatenate([p for p, _ in medis])
            ml = np.array([l or "unlabelled" for _, ls in medis for l in ls], dtype=object)
            seen = set()
            for side, f in zip(helpers.SIDES, helpers.tracer_files(pid, src)):
                for P, code in helpers.read_side(f):
                    d, j = helpers.nearest(P, M)
                    for c, dist, k in zip(code, np.ravel(d), np.ravel(j)):
                        key = (side, int(c))
                        seen.add(key)
                        points[key] += 1
                        if dist <= NEAR:
                            near[key] += 1
                            lab[key][ml[k]] += 1
            for key in seen:
                people[key] += 1
        except Exception:  # noqa: BLE001 - counted
            failed += 1
    L = ["# Tracer label codes against the nearest Medis label (tracer_io.py --labels)\n",
         (f"{count(len(ids))} participants with a Medis tree and both pruned tracer files; "
          f"{count(failed)} could not be read. A tracer point takes the label of the nearest Medis tree point "
          f"if it lies within {NEAR:g} mm. Shares of points; counts of participants 1-4 hidden.\n"),
         "| side | code | participants | points | within 2 mm | nearest Medis labels (share of those within 2 mm) |",
         "|---|---|---|---|---|---|"]
    for side, c in sorted(people, key=lambda k: (k[0], k[1])):
        key = (side, c)
        tot = sum(lab[key].values())
        top = ", ".join(f"{l} {100 * v / tot:.0f}%" for l, v in lab[key].most_common(5)) if tot else "-"
        L.append(f"| {side} | {c} | {count(people[key])} | {points[key]} | "
                 f"{100 * near[key] / points[key]:.0f}% | {top} |")
    return "\n".join(L) + "\n"


def main_labels():
    ap = argparse.ArgumentParser(description=DOC_LABELS, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--labels", action="store_true", help="write the code table tracer_labels.md")
    ap.add_argument("--src", default=helpers.TRACER_DIR)
    ap.add_argument("--n", type=int, default=None, help="only the first N participants")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "tracer_labels.md"))
    args = ap.parse_args()
    if not args.labels:
        ap.print_help()
        return
    text = label_table(args.src, n=args.n)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    print(f"written to {args.out}")


# ====================================================================================================
# split: was CGPS_data/split_trunks.py
# ====================================================================================================

DOC_SPLIT = """Split the LAD, LCx and RCA of each centerline tree into proximal / mid / distal (SCCT).

    python CGPS_data/thesis_final/s01_extraction.py split [--src TREE_FOLDER] [--out CSV]
    python CGPS_data/thesis_final/s01_extraction.py split --check   # path rules, no data needed

Medis labels first: the boundaries are where the reader's segment labels change along the trunk
(pLAD/mLAD/dLAD, pRCA/mRCA/dRCA, pCx). Medis has one label (13, LCx) for the CX after pCx; it is split
into mcx/dcx at the first side branch labelled OM2 or >= 15 mm long, else half way. An unlabelled gap
between two labelled runs is split at its middle. A segment with no label gets no length (present = 0).

Landmark rule, for trunks without p/m/d labels (and the in-house tracer trees):
LAD: LM bifurcation -> first diagonal (p) -> second labelled diagonal (m), else LAD_MD_FRAC of the
remaining distance to the LAD end -> end (d).
LCx: LM bifurcation -> OM1 (p) -> OM2 (m) -> end (d).
RCA: ostium -> half way to the acute margin (p) -> acute margin (m) -> PDA origin (d); the acute margin
is at RCA_ACUTE_FRAC of the way to the crux, where the Medis labels put it (ACUTE = "turn": the
sharpest bend distal of the point farthest from the ostium-to-crux chord; "chord": that farthest
point, the rule before 2026-11-01, ~20 mm proximal of the Medis labels). A missing landmark falls back to the first
side branch >= 15 mm long, and without one to a fixed fraction of the trunk. Where the Medis labels
exist the landmark rule is also run, with and without branch labels, to measure its boundary error.

Writes one row per tree, artery and segment: start and end in mm along the trunk, the rule used and
the visual grade at BL and FU (contains IDs, stays on the server), plus split_trunks.md next to it
with aggregates only (counts 1-4 hidden), to share.
"""


def check_split():
    """shared_prefix stops at the first difference; a node the paths meet again further on does not count."""
    assert helpers.shared_prefix([0, 1, 2, 3, 9, 5], [0, 1, 2, 4, 9, 6]) == 3, "a later shared node must not count"
    assert helpers.shared_prefix([0, 1, 2], [0, 1, 2, 3]) == 3, "one path ending inside the other"
    assert helpers.shared_prefix([5, 1], [0, 1]) == 0 and helpers.shared_prefix(None, [0, 1]) == 0, "no shared start"
    lab = ["lm", "lm", "lm", "lm", "lad", "cx", "cx", "lad"]  # node 3 (lm) lies past the junction at node 2
    lad, cx = helpers.start_at_bifurcation([0, 1, 2, 3, 4, 7], [0, 1, 2, 5, 6], lab)
    assert lad[0] == cx[0] == 2, "with a shared start, lm labels past O must not move a daughter's start"
    lad, cx = helpers.start_at_bifurcation([0, 1, 2, 4, 7], None, lab)
    assert lad[0] == 2 and cx is None, "without the other path, start at the last labelled LM node"
    lad = ["lm", "plad", "plad", "d1", "mlad", "dlad"]
    assert helpers.full_artery("LAD", lad) == (True, "full"), "LM, then p/m/dLAD (a side-branch label in between)"
    assert helpers.full_artery("LAD", ["mlad", "dlad"])[1] == "does not start in the proximal segment"
    assert helpers.full_artery("LAD", ["plad", "mlad"])[1] == "does not end in the distal segment"
    assert helpers.full_artery("LAD", ["plad", "dlad"])[1] == "a segment is missing"
    assert helpers.full_artery("CX", ["lm", "pcx", "cx"])[0] and helpers.full_artery("CX", ["pcx", "mcx", "dcx"])[0], "LCx labels"
    assert helpers.full_artery("RCA", [None, None])[1] == "no segment label"
    print("all checks passed")


def main_split():
    ap = argparse.ArgumentParser(
        description=DOC_SPLIT, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--src",
        default=str(Path(helpers.ROOT) / "Medis" / "Analysis_Processed" / "centerline_tree"),
    )
    ap.add_argument("--out", default=str(Path(OUT_DIR) / "split_trunks.csv"))
    ap.add_argument("--check", action="store_true", help="checks of the path rules, no data needed")
    args = ap.parse_args()
    if args.check:
        check_split()
        return
    files = sorted(Path(args.src).rglob("*.vtk"))
    _, unreadable, _ = helpers.read_label_codes((f, f) for f in files)  # names for codes a file leaves unnamed
    rows, arteries, failed = [], [], 0
    for f in files:
        pid = helpers.id_from_name(f.name) or f.stem
        info = {}
        try:
            res = helpers.split(*helpers.graph(helpers.tree_points(f)), info=info)
        except Exception as ex:  # noqa: BLE001 - counted
            failed += 1
            info = {a: {"reason": f"tree error:{type(ex).__name__}"} for a in helpers.TRUNK}
            res = {}
        for a, (pm, md, end, rule, *_) in res.items():
            for seg, lo, hi in zip(helpers.NAMES[a], (0, pm, md), (pm, md, end)):
                rows.append(
                    {
                        "id": pid,
                        "artery": a,
                        "segment": seg,
                        "start_mm": round(lo, 1),
                        "end_mm": round(hi, 1),
                        "present": int(hi - lo >= 1.0),
                        "rule": rule,
                        "rule_source": info[a]["source"],
                    }
                )
        for a, d in info.items():
            arteries.append({"id": pid, "artery": a, "reason": d["reason"], "cuts": res[a][:3] if a in res else None,
                             "landmark": d.get("landmark"), "label_free": d.get("label_free")})
    df = pd.DataFrame(rows)
    sheets = helpers.load_sheets(
        helpers.ROOT
    )  # visual reads: patient status and each segment's grade at BL and FU
    if len(df) and "BL" in sheets:
        bl, fu = (
            s.assign(id=s["study_id"].map(helpers.norm_id))
            .drop_duplicates("id")
            .set_index("id")
            for s in (sheets["BL"], sheets.get("FU", sheets["BL"].iloc[:0]))
        )
        clean = (pd.to_numeric(bl["ct_cag_sis"], errors="coerce") == 0) & (
            pd.to_numeric(bl["ct_cag_sss"], errors="coerce") == 0
        )
        df["clean_bl"] = df["id"].map(clean)
        df["read_bl"] = (
            df["id"].map(bl["ct_cag_visual_read"])
            if "ct_cag_visual_read" in bl
            else None
        )
        for tag, t in (("bl", bl), ("fu", fu)):
            df[f"grade_{tag}"] = [
                helpers.grade_of(t.at[i, f"ct_cag_{s}_stenosis"])
                if i in t.index and f"ct_cag_{s}_stenosis" in t
                else "no read"
                for i, s in zip(df["id"], df["segment"])
            ]
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False)
    md = Path(args.out).with_suffix(".md")
    md.write_text(summary(df, pd.DataFrame(arteries), len(files), len(unreadable), failed), encoding="utf-8")
    print(f"{len(files)} trees, {failed} failed -> {args.out} and {md}")


def flow(df, art, n_files, unreadable, failed):
    """Tree flow, reason code per artery and the landmark rule's error against the Medis labels."""
    q = lambda d, k: "" if d.get(k) is None else f"{d[k]:.1f}"
    split_ok = df.drop_duplicates(["id", "artery"]).groupby("id").size() if len(df) else pd.Series(dtype=int)
    L = [
        "## Tree flow\n",
        helpers.table(
            ["step", "trees"],
            [
                ("tree files", count(n_files)),
                ("unreadable", count(unreadable)),
                ("whole tree failed", count(failed)),
                ("at least one artery split", count(len(split_ok))),
                ("all three arteries split", count((split_ok == 3).sum())),
            ],
        ),
    ]
    if len(art):
        t = pd.crosstab(art["reason"], art["artery"]).reindex(columns=list(helpers.TRUNK), fill_value=0)
        L += [
            "## Reason per artery\n",
            "ok_label = Medis p/m/d labels; ok_landmark = artery-level labels only, landmark rule; "
            "no_label = no point labelled with the artery; too_short = trunk path under 3 nodes.\n",
            helpers.table(["reason", *t.columns], [(r, *v) for r, v in zip(t.index, suppress(t.to_numpy()))]),
        ]
    if len(df):
        src = df.drop_duplicates(["id", "artery"])
        t = pd.crosstab(src["rule_source"], src["artery"]).reindex(columns=list(helpers.TRUNK), fill_value=0)
        L += ["## Boundary source\n",
              helpers.table(["source", *t.columns], [(r, *v) for r, v in zip(t.index, suppress(t.to_numpy()))])]
    val = art[art["landmark"].notna()] if len(art) else art
    if len(val):
        rows = []
        for a, g in val.groupby("artery"):
            names = ("p/m", "m/d", "crux") if a == "RCA" else ("p/m", "m/d")
            for k, name in enumerate(names):
                for how in ("landmark", "label_free"):
                    err = pd.Series([v[k] - c[k] for v, c in zip(g[how], g["cuts"])])
                    d, da = describe(err), describe(err.abs())
                    rows.append((a, name, "with branch labels" if how == "landmark" else "label-free",
                                 d["n"], q(d, "median"), f"{q(d, 'p25')} to {q(d, 'p75')}", q(da, "median")))
        L += [
            "## Landmark rule vs Medis labels (mm along the trunk)\n",
            "Arteries split by the Medis labels, also split by the landmark rule. Error = landmark - Medis; "
            "label-free uses side-branch length only (as for the in-house tracer). For CX the Medis m/d "
            "boundary is itself a branch rule.\n",
            helpers.table(["artery", "boundary", "rule", "arteries", "median error", "p25 to p75", "median abs error"], rows),
        ]
    return L


def summary(df, art, n_files, unreadable, failed):
    """Aggregates only (cgps_stats rules): no IDs, counts 1-4 hidden, no min/max."""
    L = [
        "# Trunk split of the Medis trees (split_trunks.py)\n",
        "Aggregates only; counts 1-4 shown as <5. Medis labels where present, else best-guess SCCT landmarks.\n",
        *flow(df, art, n_files, unreadable, failed),
    ]
    if not len(df):
        return "\n".join(L)
    trees = df.drop_duplicates(["id", "artery"])
    L += [
        "## Rule used\n",
        helpers.table(
            ["artery", "rule", "trees"],
            [
                (a, r, count(n))
                for (a, r), n in trees.groupby(["artery", "rule"]).size().items()
            ],
        ),
    ]
    q = lambda d, k: "" if d.get(k) is None else f"{d[k]:.1f}"
    rows = []
    for a, segs in helpers.NAMES.items():
        for sg in segs:
            sel = (df.artery == a) & (df.segment == sg)
            d = describe((df.end_mm - df.start_mm)[sel & (df.present == 1)])
            rows.append((sg, count((sel & (df.present == 0)).sum()), d["n"], q(d, "p25"), q(d, "median"), q(d, "p75")))
    L += [
        "## Segment length (mm)\n",
        "Absent = the trunk was split but this segment has no label (shorter than 1 mm); left out below.\n",
        helpers.table(["segment", "absent", "trees", "p25", "median", "p75"], rows),
    ]
    df = df[df.present == 1]
    if "clean_bl" not in df:
        return "\n".join(L + ["_No spreadsheet found: no plaque status._\n"])
    pat = df.drop_duplicates("id").set_index("id")
    read = (
        yes(pat["read_bl"]) == 1
        if "read_bl" in pat
        else pd.Series(False, index=pat.index)
    )
    status = np.select(
        [
            pat["clean_bl"].isna(),
            (pat["clean_bl"] == True) & read,
            pat["clean_bl"] == True,
        ],  # noqa: E712
        ["not in BL sheet", "clean at BL, read", "clean at BL, not read"],
        "plaque at BL",
    )
    L += [
        "## Trees by baseline status\n",
        "Clean = BL SIS 0 and new SSS 0; read = ct_cag_visual_read.\n",
        helpers.table(
            ["status", "patients"],
            [(k, count(v)) for k, v in pd.Series(status).value_counts().items()],
        ),
    ]
    # BL -> FU change of the visual grade in each split trunk segment, then per tree
    rank = {g: i for i, g in enumerate(helpers.GRADES)}
    bg, fg = df["grade_bl"].map(rank), df["grade_fu"].map(rank)
    change = pd.Series(np.select([bg.isna() | fg.isna(), fg > bg, fg < bg], ["unknown", "progressed", "regressed"], "same"),
                       index=df.index)
    cols = ["same", "progressed", "regressed", "unknown"]
    t = pd.crosstab(df["segment"], change).reindex(columns=cols, fill_value=0)
    t = t.reindex([sg for segs in helpers.NAMES.values() for sg in segs if sg in t.index])
    per = change.groupby(df["id"]).agg(lambda c: "progressed" if (c == "progressed").any() else
                                       "regressed only" if (c == "regressed").any() else
                                       "stayed the same" if (c == "same").any() else "unknown")
    t2 = pd.crosstab(pd.Series(status, index=pat.index).reindex(per.index), per)
    t2 = t2.reindex(columns=[c for c in ("stayed the same", "progressed", "regressed only", "unknown") if c in t2.columns])
    L += ["## Progression BL -> FU in the 9 split trunk segments (all trees)\n",
          "Progressed = higher visual stenosis grade at FU (none -> minimal counts); unknown = not graded or "
          "unevaluable at either visit. Unread BL scans have segments filled 'none', so read their row with care.\n",
          helpers.table(["segment", *cols], [(sg, *r) for sg, r in zip(t.index, suppress(t.to_numpy()))]),
          "Per tree (progressed = at least one segment worse; regressed only = some better, none worse):\n",
          helpers.table(["status at BL", *t2.columns, "trees"],
                [(st, *r, count(n)) for st, r, n in zip(t2.index, suppress(t2.to_numpy()), t2.sum(axis=1))]),
          f"All trees: {', '.join(f'{k} {count(v)}' for k, v in per.value_counts().items())}.\n"]
    clean = df[df["id"].isin(pat.index[status == "clean at BL, read"])]
    if len(clean):
        cat = clean["grade_fu"].map(
            lambda g: (
                "plaque"
                if g in ("minimal", "mild", "moderate", "severe", "occlusion")
                else g
                if g in ("none", "unevaluable")
                else "no FU read"
            )
        )
        cols = ["none", "plaque", "unevaluable", "no FU read"]
        t = pd.crosstab(clean["segment"], cat).reindex(columns=cols, fill_value=0)
        t = t.reindex([s for segs in helpers.NAMES.values() for s in segs if s in t.index])
        shown = suppress(t.to_numpy())
        L += [
            "## Clean-baseline trees: each split segment at follow-up\n",
            helpers.table(
                ["segment", "no plaque", "new plaque", "unevaluable", "no FU read"],
                [(sg, *r) for sg, r in zip(t.index, shown)],
            ),
        ]
        per = clean.assign(p=cat == "plaque", r=cat.isin(["none", "plaque"])).groupby(
            "id"
        )
        any_p, any_r = per["p"].any(), per["r"].any()
        L.append(
            f"Clean-baseline trees with a FU read of the split trunks: {count(any_r.sum())}; stayed clean in "
            f"every split trunk segment: {count((any_r & ~any_p).sum())}; new plaque in at least one: "
            f"{count(any_p.sum())}.\n"
        )
    return "\n".join(L)


# ====================================================================================================
# tracer_probe: was CGPS_data/thesis_final/tracer_probe.py
# ====================================================================================================

DOC_TRACER_PROBE = """Show the file format of the in-house tracer centerlines, so s01_extraction.py (labels) can be written from it.

    python CGPS_data/thesis_final/s01_extraction.py tracer_probe [--src TRACER_FOLDER] [--n 3]

For --n baseline participants that have a tracer pair and a Medis tree, prints per file
(left / right, plain / _ostium_pruned): the VTK header, points, cells by type, and every point and cell
data array (dtype, shape, number of distinct values, the first distinct values), then the bounding box of
the points next to that of the Medis tree and, where a BL volume is found under NIFTI/, of the volume in
voxel and in world (RAS and LPS) mm. Without a volume, the tracer and Medis bounds alone show whether the two
share a frame.
Participants are printed as 1, 2, 3; no study_id leaves the server. Reads only the data; the printout is also
written to tracer_probe.md in results/ (--out to change).
"""


TRACER_DIR = "/data/kimbr/centerlines_for_mathilde"


MEDIS_TREES = Path(helpers.ROOT) / "Medis" / "Analysis_Processed" / "centerline_tree"


SIDES = ("left", "right")


KINDS = ("", "_ostium_pruned")


def bounds(P):
    P = np.asarray(P, float)
    return " ".join(f"[{lo:8.1f}, {hi:8.1f}]" for lo, hi in zip(P.min(0), P.max(0)))


def describe_array(name, a):
    a = np.asarray(a)
    u = np.unique(a.reshape(len(a), -1), axis=0) if a.ndim > 1 else np.unique(a)
    num = np.issubdtype(a.dtype, np.number)
    first = ", ".join(str(np.round(v, 3).tolist() if num else np.asarray(v).tolist()) for v in u[:8])
    return f"    {name}: dtype {a.dtype}, shape {a.shape}, {len(u)} distinct; first: {first}"


def show_file(path):
    data = path.read_bytes()
    print(f"  {path.name.split('.', 1)[1]}  ({len(data) / 1e3:.0f} kB)")
    print("    first line: " + data[:60].split(b"\n")[0].decode("latin-1", "replace"))
    try:
        v = helpers.read_vtk_legacy(data)
    except Exception as ex:  # noqa: BLE001 - not legacy VTK: show the raw start instead
        print(f"    not read as legacy VTK ({type(ex).__name__}: {ex}); first 600 bytes:")
        print(data[:600].decode("latin-1", "replace"))
        return None
    P = v["points"]
    print(f"    {len(P)} points; bounds {bounds(P)}")
    print("    cells: " + (", ".join(f"{t} {len(c)} (lengths {min(map(len, c))}-{max(map(len, c))})"
                                     for t, c in v["cells"].items() if c) or "none"))
    step = np.linalg.norm(np.diff(P, axis=0), axis=1)
    print(f"    consecutive point spacing: median {np.median(step):.3f}, 95th pct {np.percentile(step, 95):.3f}")
    for kind in ("point_data", "cell_data", "field_data"):
        if v.get(kind):
            print(f"    {kind}:")
            for name, a in v[kind].items():
                print(describe_array(name, a))
    return P


def main_tracer_probe():
    ap = argparse.ArgumentParser(description=DOC_TRACER_PROBE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=TRACER_DIR)
    ap.add_argument("--n", type=int, default=3)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "tracer_probe.md"))
    args = ap.parse_args()
    buf = io.StringIO()
    stdout = sys.stdout
    sys.stdout = Tee(stdout, buf)
    try:
        probe_tracer_probe(args)
    finally:
        sys.stdout = stdout
        Path(args.out).write_text("# Tracer file format (tracer_probe.py)\n\n```\n" + buf.getvalue() + "```\n")
        print(f"written to {args.out}")


class Tee:
    """Write to the terminal and to a buffer at once."""

    def __init__(self, *streams):
        self.streams = streams

    def write(self, text):
        for st in self.streams:
            st.write(text)

    def flush(self):
        for st in self.streams:
            st.flush()


def probe_tracer_probe(args):
    src = Path(args.src)
    files = sorted(src.glob("BL_*.vtk"))
    print(f"{len(files)} BL files, {len(list(src.glob('FU_*.vtk')))} FU files in {src}")
    names = {p.name.split(".", 1)[1] for p in files}
    print("BL file kinds: " + ", ".join(sorted(names)))
    ids = sorted({helpers.id_from_name(p.name.split(".", 1)[0]) for p in files}, key=int)
    print(f"{len(ids)} BL participants with a tracer file")

    medis = {helpers.id_from_name(p.name): p for p in MEDIS_TREES.rglob("*.vtk")}
    niftis = {}
    for p in (Path(helpers.ROOT) / helpers.NIFTI_DIR).rglob("*.nii*") if (Path(helpers.ROOT) / helpers.NIFTI_DIR).is_dir() else []:
        if helpers.visit_from_path(p.relative_to(helpers.ROOT)) == "BL":
            niftis[helpers.id_from_name(p.name)] = p
    both = [i for i in ids if i in medis]
    pruned = {s: {helpers.id_from_name(p.name.split(".", 1)[0]) for p in src.glob(f"BL_*.coronary_{s}_centerline_ostium_pruned.vtk")}
              for s in SIDES}
    print("\nBL trees, Medis against the tracer (participants):")
    print(f"  Medis trees                          {len(medis)}")
    print(f"  tracer, any file                     {len(ids)}")
    print(f"  tracer, pruned left and right        {len(pruned['left'] & pruned['right'])}")
    print(f"  tracer, pruned left only / right only {len(pruned['left'] - pruned['right'])} / "
          f"{len(pruned['right'] - pruned['left'])}")
    print(f"  in both Medis and tracer             {len(both)}")
    print(f"    with pruned left and right         {len([i for i in both if i in pruned['left'] & pruned['right']])}")
    print(f"  Medis only (no tracer file)          {len(set(medis) - set(ids))}")
    print(f"  tracer only (no Medis tree)          {len(set(ids) - set(medis))}")
    print(f"  in both, with a BL NIfTI             {sum(i in niftis for i in both)}\n")

    order = [i for i in both if i in niftis] + [i for i in both if i not in niftis]
    for k, pid in enumerate(order[: args.n], 1):
        print(f"=== participant {k}")
        for side in SIDES:
            for kind in KINDS:
                p = src / f"BL_{pid}.coronary_{side}_centerline{kind}.vtk"
                if p.exists():
                    show_file(p)
                else:
                    print(f"  {side}{kind}: missing")
        M = np.concatenate([pts for pts, _ in helpers.tree_points(medis[pid])])
        print(f"  Medis tree: {len(M)} points; bounds {bounds(M)}")
        if pid not in niftis:
            print("  volume: no BL NIfTI found\n")
            continue
        import nibabel as nib
        img = nib.load(str(niftis[pid]))
        corners = np.array([[i, j, kk] for i in (0, img.shape[0] - 1) for j in (0, img.shape[1] - 1)
                            for kk in (0, img.shape[2] - 1)], float)
        ras = corners @ img.affine[:3, :3].T + img.affine[:3, 3]
        print(f"  volume: shape {img.shape[:3]}, zooms {tuple(round(z, 3) for z in img.header.get_zooms()[:3])}, "
              f"axcodes {''.join(nib.aff2axcodes(img.affine))}")
        print(f"    voxel bounds {bounds(corners)}")
        print(f"    RAS mm bounds {bounds(ras)}")
        print(f"    LPS mm bounds {bounds(ras * [-1, -1, 1])}\n")


# ====================================================================================================
# lumen_probe: was CGPS_data/thesis_final/lumen_probe.py
# ====================================================================================================

DOC_LUMEN_PROBE = """Show the format of the tracer's lumen predictions, so the daughter asymmetry can be read from them.

    python CGPS_data/thesis_final/s01_extraction.py lumen_probe [--src PREDICTION_FOLDER] [--n 3]

Folder (Kit, 2026-11-19): /data/kimbr/predictions_CGPS-10Y_folds_01234, per scan <visit>_<id>.{
lumen_surface, outer_surface}[_ostium_pruned].vtk, .npz, .pkl, .ostia.json, .{3,16,29}cls[_ostium_pruned].nii.gz
and its own coronary_{left,right}_centerline[_ostium_pruned].vtk. Prints:
  the file kinds and their counts per visit;
  how many Medis participants have BL lumen contours, and how many have one named after the proximal LAD
  (plad or lad) and one after the proximal LCx (pcx or cx), an upper bound for the asymmetry comparison;
  for --n BL participants with a Medis tree and Medis lumen contours: the lumen surface and the centerline
  (show_file of tracer_probe), the keys, shapes and dtypes of the .npz, the structure of the .pkl (types,
  keys and shapes, no values), the .ostia.json; whether the centerlines equal those of helpers.TRACER_DIR;
  and the frame: the distance from the Medis lumen ring points to the nearest lumen surface vertex.
Participants are printed as 1, 2, 3; no study_id leaves the server. Reads only; the printout is also
written to lumen_probe.md in results/.
"""


PRED_DIR = "/data/kimbr/predictions_CGPS-10Y_folds_01234"


PROX = {"LAD": {"plad", "lad"}, "CX": {"pcx", "cx"}}


def structure(x, depth=0, max_depth=3):
    """Lines describing the types, keys and shapes of x, no values."""
    pad = "    " + "  " * depth
    if isinstance(x, np.ndarray):
        return [f"{pad}ndarray {x.dtype} {x.shape}"]
    if isinstance(x, dict):
        out = [f"{pad}dict, {len(x)} keys"]
        for k in list(x)[:25] if depth < max_depth else []:
            out += [f"{pad}  [{k!r}]"] + structure(x[k], depth + 2, max_depth)
        return out
    if isinstance(x, (list, tuple)):
        out = [f"{pad}{type(x).__name__}, length {len(x)}"]
        if x and depth < max_depth:
            out += [f"{pad}  first element:"] + structure(x[0], depth + 2, max_depth)
            kinds = Counter(type(v).__name__ for v in x)
            out.append(f"{pad}  element types: {dict(kinds)}")
        return out
    if hasattr(x, "shape"):
        return [f"{pad}{type(x).__name__} {getattr(x, 'dtype', '')} {tuple(x.shape)}"]
    return [f"{pad}{type(x).__name__}"]


def npz_headers(path):
    """{array name: (shape, dtype)} from the .npy headers inside an .npz, without loading or unpickling data."""
    import zipfile

    out = {}
    with zipfile.ZipFile(path) as zf:
        for member in zf.namelist():
            with zf.open(member) as f:
                version = np.lib.format.read_magic(f)
                shape, _, dtype = (np.lib.format.read_array_header_1_0 if version == (1, 0)
                                   else np.lib.format.read_array_header_2_0)(f)
            out[member.removesuffix(".npy")] = (shape, dtype)
    return out


def lines_of(path):
    """Points of each LINES cell of a centerline file."""
    v = helpers.read_vtk_legacy(Path(path).read_bytes())
    return np.concatenate([v["points"][np.asarray(c)] for c in v["cells"].get("LINES", [])])


def probe_lumen_probe(args):
    from helpers import contour_files

    src = Path(args.src)
    files = sorted(src.glob("*_*.*"))
    kinds = Counter((p.name.split("_", 1)[0], p.name.split(".", 1)[1]) for p in files if p.name[:3] in ("BL_", "FU_"))
    print(f"{len(files)} files in {src}")
    for visit in ("BL", "FU"):
        print(f"  {visit}: " + ", ".join(f"{k} {n}" for (v, k), n in sorted(kinds.items()) if v == visit))
    other = sorted({p.name for p in src.iterdir()} - {p.name for p in files if p.name[:3] in ("BL_", "FU_")})
    print(f"  other entries: {', '.join(other)}")
    lumen = {helpers.id_from_name(p.name.split(".", 1)[0]) for p in src.glob("BL_*.lumen_surface_ostium_pruned.vtk")}

    medis = {helpers.id_from_name(p.name): p for p in helpers.MEDIS_TREES.rglob("*.vtk")}
    contours = contour_files(args.medis)
    with_lumen = {}
    for (pid, seg), fs in contours.items():
        if "lumen" in fs:
            with_lumen.setdefault(pid, set()).add(seg)
    both_prox = {p for p, segs in with_lumen.items() if segs & PROX["LAD"] and segs & PROX["CX"]}
    print("\nParticipants:")
    print(f"  BL lumen surface predicted                       {len(lumen)}")
    print(f"  Medis trees                                       {len(medis)}")
    print(f"    with a predicted BL lumen                       {len(set(medis) & lumen)}")
    print(f"  with BL Medis lumen contours                      {len(with_lumen)}")
    print(f"    and a Medis tree and a predicted lumen          {len(set(with_lumen) & set(medis) & lumen)}")
    print(f"  with Medis lumen named pLAD/LAD and pCx/LCx       {len(both_prox)}")
    print(f"    and a Medis tree and a predicted lumen          {len(both_prox & set(medis) & lumen)}")
    print("  (an upper bound: whether the contours cover 5-10 mm from O is decided after the trees are divided)\n")

    order = sorted(both_prox & set(medis) & lumen, key=int) or sorted(set(with_lumen) & set(medis) & lumen, key=int)
    for k, pid in enumerate(order[: args.n], 1):
        print(f"=== participant {k}")
        try:
            base = src / f"BL_{pid}"
            for kind in ("lumen_surface_ostium_pruned.vtk", "lumen_surface.vtk", "outer_surface_ostium_pruned.vtk",
                         "coronary_left_centerline_ostium_pruned.vtk"):
                p = Path(f"{base}.{kind}")
                if p.exists():
                    show_file(p)
                else:
                    print(f"  {kind}: missing")
            p = Path(f"{base}.npz")
            if p.exists():
                print(f"  npz: {len(npz_headers(p))} arrays")
                z = np.load(p, allow_pickle=False)
                for name, (shape, dtype) in npz_headers(p).items():
                    print(f"    {name}: dtype {dtype}, shape {shape}")
                    if dtype.hasobject or not 0 < np.prod(shape) <= 10 ** 6:
                        continue  # object arrays are not unpickled; large arrays only by shape
                    try:
                        a = z[name]
                        print(describe_array(name, a) if a.ndim else f"      value {a}")
                        if np.issubdtype(a.dtype, np.number):
                            print(f"      min {np.nanmin(a):.4g}, max {np.nanmax(a):.4g}")
                    except Exception as ex:  # noqa: BLE001 - shown
                        print(f"      not read ({type(ex).__name__}: {ex})")
            p = Path(f"{base}.pkl")
            if p.exists():
                try:
                    with open(p, "rb") as f:
                        obj = pickle.load(f)  # Kit's own output on this server
                    print("  pkl:")
                    print("\n".join(structure(obj)))
                except Exception as ex:  # noqa: BLE001 - shown
                    print(f"  pkl: not read ({type(ex).__name__}: {ex})")
            p = Path(f"{base}.ostia.json")
            if p.exists():
                print(f"  ostia.json: {json.dumps(json.loads(p.read_text()))[:600]}")

            for side in helpers.SIDES:  # same centerlines as the files the comparison reads so far?
                new = Path(f"{base}.coronary_{side}_centerline_ostium_pruned.vtk")
                old = Path(helpers.TRACER_DIR) / new.name
                if new.exists() and old.exists():
                    A, B = lines_of(new), lines_of(old)
                    d = np.ravel(helpers.nearest(A, B)[0])
                    print(f"  {side} centerline against {helpers.TRACER_DIR}: {len(A)} / {len(B)} points, distance new to "
                          f"old median {np.median(d):.3f}, max {d.max():.3f} mm")
                else:
                    print(f"  {side} centerline: not in both folders")

            surf = Path(f"{base}.lumen_surface_ostium_pruned.vtk")
            if surf.exists():
                S = helpers.read_vtk_legacy(surf.read_bytes())["points"]
                for seg in sorted(with_lumen.get(pid, ())):
                    fs = contours[(pid, seg)]
                    cl = helpers.read_vtk_legacy(fs["centerline"].read_bytes())["points"] if "centerline" in fs else None
                    rings, how = helpers.read_rings(fs["lumen"], cl)
                    R = np.concatenate(rings)
                    d = np.ravel(helpers.nearest(R, S)[0])
                    diam = [contour_diameter(r) for r in rings if len(r) >= 3]
                    print(f"  Medis lumen {seg}: {len(rings)} rings ({how}), bounds {bounds(R)}; ring points to the "
                          f"nearest predicted surface vertex median {np.median(d):.2f}, 90th pct {np.percentile(d, 90):.2f} mm; "
                          f"Medis ring diameter median {np.median(diam):.2f} mm")
                print(f"  predicted lumen surface bounds {bounds(S)}")
        except Exception as ex:  # noqa: BLE001 - shown, the next participant goes on
            import traceback
            print(f"  stopped here: {type(ex).__name__}: {ex}")
            print("\n".join("    " + l for l in traceback.format_exc().splitlines()[-6:]))
        print()


def main_lumen_probe():
    ap = argparse.ArgumentParser(description=DOC_LUMEN_PROBE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=PRED_DIR)
    ap.add_argument("--medis", default=str(Path(helpers.ROOT) / helpers.MEDIS_DIR))
    ap.add_argument("--n", type=int, default=3)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "lumen_probe.md"))
    args = ap.parse_args()
    buf = io.StringIO()
    stdout = sys.stdout
    sys.stdout = Tee(stdout, buf)
    try:
        probe_lumen_probe(args)
    finally:
        sys.stdout = stdout
        Path(args.out).write_text("# Lumen prediction format (lumen_probe.py)\n\n```\n" + buf.getvalue() + "```\n")
        print(f"written to {args.out}")


# ====================================================================================================
# trace_origin: was CGPS_data/thesis_final/trace_origin.py
# ====================================================================================================

DOC_TRACE_ORIGIN = """Where do the tracer points of the divided LM, LAD and LCx come from? Tells whether a wrongly labelled
bifurcation is the tracer's own labelling or a result of how tracer_io and split_trunks join the tree.

    python CGPS_data/thesis_final/s01_extraction.py trace_origin --id 1160 [--mm 15]

For one participant: reads the two pruned tracer files as they are (helpers.read_side), builds the tree
as medis_compare does (helpers.tracer_tree -> helpers.graph -> split) and prints
  1. whether graph() joined the left and the right file into one connected piece (bridging),
  2. for the LM (ostium to O) and the first --mm mm of the LAD and LCx: how many points come from the left
     and from the right file, which raw tracer codes they carry, and the largest distance to a raw point,
  3. a reading of 1 and 2.
Codes of the left file: 1 LM, 2 LAD, 3 LCx, 4-8 side branches; right file: 9 RCA, 10 PDA, 11 PLA
(helpers.CODES). Server only (reads the tracer files); prints the id given, no other data.
"""


def main_trace_origin():
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    from helpers import graph, split, trunk_path

    ap = argparse.ArgumentParser(description=DOC_TRACE_ORIGIN, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--id", required=True, help="study id")
    ap.add_argument("--mm", type=float, default=15.0, help="length of the LAD and LCx to check, from O")
    ap.add_argument("--src", default=helpers.TRACER_DIR)
    args = ap.parse_args()

    raw = [(side, P, code) for side, f in zip(helpers.SIDES, helpers.tracer_files(args.id, args.src))
           for P, code in helpers.read_side(f)]
    pts = np.concatenate([P for _, P, _ in raw])
    side = np.concatenate([[s] * len(P) for s, P, _ in raw])
    code = np.concatenate([c for _, _, c in raw])
    near = cKDTree(pts)

    from helpers import has_lm

    tree = helpers.tracer_tree(args.id, args.src)
    roots = helpers.tracer_ostia(args.id, args.src)
    X, lab, G = graph(tree)
    _, comp = connected_components(G, directed=False)
    node_side = side[near.query(X)[1]]
    joined = [k for k in np.unique(comp) if len(set(node_side[comp == k])) > 1]
    print(f"participant {args.id}")
    print(f"1. connected pieces after graph(): {comp.max() + 1}; pieces holding points of both files: "
          f"{len(joined)} ({'left and right tree JOINED by bridging' if joined else 'left and right kept apart'})")

    print(f"   LM label (code 1) present: {has_lm(tree)}; tracer ostia passed as roots: {sorted(roots)}")
    arteries = split(X, lab, G, roots=roots)
    if "LAD" not in arteries or "CX" not in arteries:
        print("2. no LAD or no LCx after split(): " + ", ".join(sorted(arteries)))
        return
    O = arteries["LAD"][4][0]
    r = int(np.argmin(np.linalg.norm(X - roots["LAD"], axis=1))) if "LAD" in roots else None
    lad_path = X[trunk_path(X, lab, G, "LAD", r)]
    lm = lad_path[: int(np.argmin(np.linalg.norm(lad_path - O, axis=1))) + 1]
    parts = {"LM": lm}
    for a in ("LAD", "CX"):
        *_, Y, s = arteries[a]
        parts["LCx" if a == "CX" else a] = Y[s <= args.mm]

    print(f"2. origin of the points (LM = ostium to O; LAD and LCx = first {args.mm:g} mm from O):")
    verdict = []
    for name, Y in parts.items():
        if len(Y) == 0:
            print(f"   {name}: no points")
            continue
        d, j = near.query(Y)
        sides = {str(k): int(v) for k, v in zip(*np.unique(side[j], return_counts=True))}
        codes = {int(k): int(v) for k, v in zip(*np.unique(code[j], return_counts=True))}
        print(f"   {name}: {len(Y)} points; file {sides}; raw codes {codes}; largest distance {d.max():.2f} mm")
        expected = {"LM": 1, "LAD": 2, "LCx": 3}[name]
        if sides.get("right"):
            verdict.append(f"{name} runs through points of the RIGHT file: our joining (tracer_io merges the "
                           f"two files, split_trunks.graph bridges gaps up to 3 mm) -> our code")
        elif codes.get(expected, 0) < 0.5 * len(Y):
            verdict.append(f"{name} is mostly left-file points without code {expected}: the path runs through "
                           f"other branches -> check the tracer codes there (tracer) or the path choice (our code)")
    print("3. reading:")
    for v in verdict or ["the LM, LAD and LCx run through left-file points with their own codes (1, 2, 3). If the "
                         "plot still shows right-side vessels, the TRACER labelled them 1, 2, 3 -> tracer"]:
        print("   " + v)


# ====================================================================================================
# bifurcation_point: was CGPS_data/thesis_final/bifurcation_point_probe.py
# ====================================================================================================

DOC_BIFURCATION_POINT = """What is the bifurcation point O in Kit's delivered centerlines? Checks the sentence of sec:method-angle
"O is the last centerline point shared by the two arteries" against the raw tracer files.

    python CGPS_data/thesis_final/s01_extraction.py bifurcation_point [--src TRACER_FOLDER] [--n N]

Two parts, on the left _ostium_pruned file of every BL participant with both tracer files:
  1. The raw file. Each LINES cell is one branch with a parent branch (cell data branch_id, parent). For every
     child branch: is its first point the same point as a point of its parent (within 0.01 mm), and does it
     leave from the parent's last point or from inside the parent? And the cell code of the root branch.
  2. O as the thesis code finds it (helpers.tracer_tree -> helpers.graph -> split with the tracer's own
     ostia, as medis_compare and bifurcation_angle do). Where O lies in the raw file: the last point of the
     root branch (the LM), a point repeated as the first point of the LAD and LCx branches, a point inside a
     branch, or none of these; the raw code at O; and how many LM-coded points the LAD and LCx paths carry past O.
Aggregate counts only (helpers.count hides 1-4); no study_id is printed. Server only (reads the tracer files).
Output also written to results/bifurcation_point_probe.md (--out to change).
"""


SAME = 0.01


CODE = {1: "LM", 2: "LAD", 3: "LCx"}


def left_cells(pid, src):
    """[(points, codes, branch_id, parent)] of the left pruned file, one per LINES cell."""
    v = helpers.read_vtk_legacy(Path(helpers.tracer_files(pid, src)[0]).read_bytes())
    P, code = v["points"], np.asarray(v["point_data"]["segment_voted"]).astype(int)
    bid = np.asarray(v["cell_data"]["branch_id"]).astype(int)
    par = np.asarray(v["cell_data"]["parent"]).astype(int)
    return [(P[np.asarray(c)], code[np.asarray(c)], b, p)
            for c, b, p in zip(v["cells"].get("LINES", []), bid, par) if len(c) >= 2]


def cell_code(codes):
    return CODE.get(Counter(codes.tolist()).most_common(1)[0][0], "other")


def attachments(cells, tally):
    """Part 1: how each child branch meets its parent."""
    by_id = {b: (P, c) for P, c, b, _ in cells}
    roots = [(P, c) for P, c, _, p in cells if p == -1]
    tally["root branches per file"][len(roots)] += 1
    if roots:
        tally["code of the root branch"][cell_code(roots[0][1])] += 1
    for P, c, _, p in cells:
        if p == -1:
            continue
        if p not in by_id:
            tally["child meets parent"]["parent branch not in the file"] += 1
            continue
        Q = by_id[p][0]
        d = np.linalg.norm(Q - P[0], axis=1)
        j = int(d.argmin())
        where = "at the parent's last point" if j == len(Q) - 1 else \
            "at the parent's first point" if j == 0 else "inside the parent"
        gap = "same point" if d[j] <= SAME else "within 0.5 mm" if d[j] <= 0.5 else \
            "within 1 mm" if d[j] <= 1.0 else "more than 1 mm away"
        tally["child meets parent"][f"{gap}, {where}"] += 1
        if cell_code(by_id[p][1]) == "LM":
            tally["children of an LM-coded branch, by own code"][cell_code(c)] += 1


def locate_o(cells, pid, src, tally):
    """Part 2: where the O of split() lies in the raw left file."""
    tree = helpers.tracer_tree(pid, src)
    arts = split(*graph(tree), roots=helpers.tracer_ostia(pid, src))
    if "LAD" not in arts or "CX" not in arts:
        tally["O"]["no LAD or no LCx after split"] += 1
        return
    O = arts["LAD"][4][0]
    if np.linalg.norm(arts["CX"][4][0] - O) > SAME:
        tally["O"]["LAD and LCx do not start at the same point (no shared start)"] += 1
        return
    hits = []  # (role of O in the cell, code of the cell)
    for P, c, _, p in cells:
        for i in np.where(np.linalg.norm(P - O, axis=1) <= SAME)[0]:
            role = "first" if i == 0 else "last" if i == len(P) - 1 else "inside"
            hits.append((role, cell_code(c), p == -1, int(c[i])))
    if not hits:
        tally["O"]["not a raw point of the left file"] += 1
        return
    roles = sorted({(r, k) for r, k, _, _ in hits})
    tally["O, as (position in branch, branch code) for every branch holding it"][
        "; ".join(f"{r} of {k}" for r, k in roles)] += 1
    tally["O is the last point of the root branch"]["yes" if any(r == "last" and root for r, _, root, _ in hits)
                                                    else "no"] += 1
    tally["raw code at O"][CODE.get(hits[0][3], "other")] += 1
    near = cKDTree(np.concatenate([P for P, *_ in cells]))
    codes = np.concatenate([c for _, c, *_ in cells])
    for a, name in (("LAD", "LAD"), ("CX", "LCx")):
        d, j = near.query(arts[a][4][1:11])  # the first 5 mm past O
        lm = int(np.sum((codes[j] == 1) & (d <= SAME)))
        tally[f"LM-coded points among the first 10 {name} points past O"][
            "0" if lm == 0 else "1-3" if lm <= 3 else "4-10"] += 1


def main_bifurcation_point():
    ap = argparse.ArgumentParser(description=DOC_BIFURCATION_POINT, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=helpers.TRACER_DIR)
    ap.add_argument("--n", type=int, default=None, help="only the first N participants")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "bifurcation_point_probe.md"))
    args = ap.parse_args()

    ids = sorted(helpers.tracer_ids(args.src), key=int)[: args.n]
    tally = {k: Counter() for k in (
        "root branches per file", "code of the root branch", "child meets parent",
        "children of an LM-coded branch, by own code", "O",
        "O, as (position in branch, branch code) for every branch holding it",
        "O is the last point of the root branch", "raw code at O",
        "LM-coded points among the first 10 LAD points past O",
        "LM-coded points among the first 10 LCx points past O")}
    failed = 0
    for pid in ids:
        try:
            cells = left_cells(pid, args.src)
            attachments(cells, tally)
            locate_o(cells, pid, args.src, tally)
        except Exception:  # noqa: BLE001 - counted
            failed += 1

    out = io.StringIO()
    print("# Bifurcation point O in the tracer centerlines (bifurcation_point_probe.py)\n", file=out)
    print(f"{count(len(ids))} participants with both pruned BL files, left file; {count(failed)} could not be "
          f"read or divided. Same point = within {SAME} mm. Counts 1-4 hidden.\n", file=out)
    for title, c in tally.items():
        if not c:
            continue
        print(f"## {title}\n\n| | n |\n|---|---|", file=out)
        for k, v in c.most_common():
            print(f"| {k} | {count(v)} |", file=out)
        print(file=out)
    text = out.getvalue()
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    print(f"written to {args.out}")


# ====================================================================================================
# split_check: was CGPS_data/thesis_final/split_check.py
# ====================================================================================================

DOC_SPLIT_CHECK = """Does the trunk split (s01_extraction.py (split)) put each segment where Medis and the visual analysis have it?

    python CGPS_data/thesis_final/s01_extraction.py split_check [--medis MEDIS_FOLDER] [--trees medis|tracer] [--src TREES] [--out MD]

--trees tracer splits the in-house tracer centerlines (landmark rule) instead of the Medis trees, so
the check asks whether the tracer split puts each visual-plaque segment where a Medis contour lies.

Medis has a contour set (centerline, lumen, outer wall) for each diseased BL segment, named by
segment (BL_996_pLAD_lumen.vtk). Each contour is projected onto the split trunk of its artery
(nearest trunk point; off the trunk if the median distance is > 2 mm), giving its extent in mm along
the trunk (5th to 95th percentile of the projected lumen-ring centres; the contour's centerline file
covers the whole vessel and is not used for the extent).

1. Contour vs split: which split segment holds most of each contour, the share of the contour inside
   the segment of the same name, and how far the contour ends lie from the split boundaries, by
   boundary source (Medis labels / landmark rule). Medis 'LCx' contours (cx) cover mcx + dcx.
2. Visual analysis: per tree and trunk segment, the BL visual grade against a Medis contour with the
   segment's name, and against a contour the split puts in the segment. If the split matches the
   visual read, contours by location agree with the visual plaque at least as well as by name.
3. The BL ct_cag_<segment>_medis_finished / _medis_egnet columns against contours by name.
4. Miss rate: of segments with visual plaque at BL that were analysed in Medis (medis_finished == 1),
   the share without a contour overlapping the split segment by >= MIN_OVERLAP mm, per segment and
   grade, and where the contour named after the segment lay instead.
Aggregates only (counts 1-4 hidden); writes split_check.md.
"""


TRACER_GLOB = "BL_*.coronary_left_centerline_ostium_pruned.vtk"


def tracer_tree(path):
    """Tracer tree of the participant of path (one of its pruned BL files) in the structure of hq.tree_points,
    read by tracer_io (both sides, codes mapped to split_trunks names)."""

    return helpers.tracer_tree(helpers.id_from_name(Path(path).name.split(".", 1)[0]), Path(path).parent)


def crosstab(rows, cols, row_order=None, col_order=None):
    t = pd.crosstab(rows, cols)
    if row_order:
        t = t.reindex([r for r in row_order if r in t.index])
    if col_order:
        t = t.reindex(columns=col_order, fill_value=0)
    return t


def agreement(seg, col):
    """Of visual-plaque segments: share with a contour; of segments with a contour: share visual plaque."""
    ev = seg[seg["visual"].isin(["plaque", "none"])]
    vp, c = ev["visual"] == "plaque", ev[col]
    show = lambda v: "" if v is None else v
    return (show(pct((vp & c).sum(), vp.sum())), count(vp.sum()), show(pct((vp & c).sum(), c.sum())), count(c.sum()))


def report(cons, seg, n_trees, n_contours):
    q = lambda d, k: "" if d.get(k) is None else f"{d[k]:.1f}"
    iqr = lambda d: f"{q(d, 'p25')} to {q(d, 'p75')}" if d.get("p25") is not None else ""
    L = ["# Trunk split vs Medis contours and the visual analysis (split_check.py)\n",
         "Aggregates only; counts 1-4 shown as <5, percentages hidden where they would reveal them.\n",
         f"Trees: {count(n_trees)}; BL Medis contour sets: {count(n_contours)}.\n"]
    if not len(cons):
        return "\n".join(L + ["_No contours matched a tree._\n"])
    st = cons["status"].value_counts()
    L += ["## Contours\n", table(["status", "contours"], [(k, count(v)) for k, v in st.items()])]
    on = cons[cons["status"] == "on trunk"]
    if len(on):
        names = [n for n in (*helpers.ORDER, "lad", "cx", "rca") if n in set(on["name"])]
        t = crosstab(on["name"], on["assigned"], names, helpers.ORDER)
        t = t.loc[:, (t > 0).any()]
        L += ["## 1. Which split segment holds most of each contour\n",
              "Rows: the Medis contour's segment name; columns: the split segment with the largest overlap. "
              "A good split puts the counts on the diagonal (cx = Medis LCx, expected in mcx or dcx).\n",
              table(["contour", *t.columns], [(r, *v) for r, v in zip(t.index, suppress(t.to_numpy()))])]
        rows = []
        for (name, src), g in on.groupby(["name", "source"]):
            d, a, b = describe(g["frac_named"] * 100), describe(g.get("start_off", pd.Series(dtype=float))), \
                describe(g.get("end_off", pd.Series(dtype=float)))
            ln = describe(g["length"])
            rows.append((name, src, d["n"], q(ln, "median"), q(d, "median"), q(a, "median"), iqr(a), q(b, "median"), iqr(b)))
        rows.sort(key=lambda r: ((helpers.ORDER + ["lad", "cx", "rca"]).index(r[0]) if r[0] in helpers.ORDER + ["lad", "cx", "rca"] else 99, r[1]))
        L += ["Share of each contour inside the split segment(s) of its name, and the contour ends minus the "
              "split boundaries (mm; negative = contour starts / ends before the split boundary). Medis "
              "contours may cover only the diseased part of a segment, so the ends need not reach the "
              "boundaries; a consistent shift in one direction points at the split.\n",
              table(["contour", "split from", "contours", "median length (mm)", "median % inside", "start offset median", "p25 to p75",
                     "end offset median", "p25 to p75"], rows)]
        t = crosstab(on["visual_named"], on["visual_assigned"], ["plaque", "none", "unevaluable", "no read"],
                     ["plaque", "none", "unevaluable", "no read"])
        L += ["Visual BL grade of the segment the contour is named after (rows) and of the split segment that holds "
              "it (columns). Medis contours are drawn on diseased segments, so both should mostly be plaque.\n",
              table(["named \\ split", *t.columns], [(r, *v) for r, v in zip(t.index, suppress(t.to_numpy()))])]
    if len(seg):
        L += ["## 2. Split segments vs the visual analysis\n",
              "One row per tree and split trunk segment. A contour by name = a Medis contour named after the "
              "segment (a Medis LCx contour counts for both mcx and dcx); by location = a contour the split puts mostly "
              "in this segment.\n"]
        for col, title in (("by_name", "Medis contour by name"), ("by_location", "Medis contour by location")):
            t = crosstab(seg["visual"], seg[col].map({True: "contour", False: "no contour"}),
                         ["plaque", "none", "unevaluable", "no read"], ["contour", "no contour"])
            L += [f"{title}:\n", table(["visual BL", *t.columns], [(r, *v) for r, v in zip(t.index, suppress(t.to_numpy()))])]
        rows = [(title, *agreement(seg, col)) for col, title in (("by_name", "by name"), ("by_location", "by location"))]
        rows += [(f"by location, split from {s}", *agreement(seg[seg["source"] == s], "by_location"))
                 for s in ("medis_label", "landmark", "fraction") if (seg["source"] == s).any()]
        L += ["Agreement (visually evaluable segments only):\n",
              table(["contour", "% of visual plaque with a contour", "visual plaque", "% of contours with visual plaque",
                     "contours"], rows),
              "Visual grade at BL: share of segments with a contour the split puts in them (by location) "
              "and with a contour named after them (by name). If the split is right, moderate or worse should "
              "almost always have a contour by location:\n",
              table(["BL grade", "segments", "% with contour by location", "% with contour by name"],
                    [(lab, count(m.sum()), pct((m & seg["by_location"]).sum(), m.sum()) or "",
                      pct((m & seg["by_name"]).sum(), m.sum()) or "")
                     for lab, m in (("none", seg["grade"] == "none"), ("minimal", seg["grade"] == "minimal"),
                                    ("mild", seg["grade"] == "mild"),
                                    ("moderate or worse", seg["grade"].isin(["moderate", "severe", "occlusion"])))]),
              "Per segment, by location:\n",
              table(["segment", "% of visual plaque with a contour", "visual plaque", "% of contours with visual plaque",
                     "contours"], [(s, *agreement(seg[seg["segment"] == s], "by_location")) for s in helpers.ORDER
                                   if (seg["segment"] == s).any()])]
        rows = []
        for k in ("medis_finished", "medis_egnet"):
            if seg[k].notna().any():
                t = crosstab(seg[k].map({1.0: "yes", 0.0: "no"}).fillna("empty"),
                             seg["by_name"].map({True: "contour", False: "no contour"}), ["yes", "no", "empty"],
                             ["contour", "no contour"])
                rows.append(f"`{k}`:\n")
                rows.append(table([k, *t.columns], [(r, *v) for r, v in zip(t.index, suppress(t.to_numpy()))]))
        if rows:
            L += ["## 3. Visual-analysis Medis status vs contours by name\n",
                  "The BL sheet fills these columns only for segments with plaque (empty otherwise).\n", *rows]
        L += misses(seg)
    return "\n".join(L)


def misses(seg):
    """Section 4: Medis-analysed visual-plaque segments without a contour in the split segment, and where
    it lay. Only segments with medis_finished == 1 count: plaque Medis never contoured is no split error."""
    allvp = seg[seg["visual"] == "plaque"]
    vp = allvp[allvp["medis_finished"] == 1]
    if not len(vp):
        return []
    miss = ~vp["by_overlap"].astype(bool)
    show = lambda v: "" if v is None else v  # pct is None for n = 0; keep 0.0
    row = lambda lab, m: (lab, count(m.sum()), count((m & miss).sum()), show(pct((m & miss).sum(), m.sum())))
    rows = [row(s, vp["segment"] == s) for s in helpers.ORDER if (vp["segment"] == s).any()]
    rows += [row("all", vp["segment"].notna())]
    rows += [row(f"grade {lab}", m) for lab, m in (
        ("minimal", vp["grade"] == "minimal"), ("mild", vp["grade"] == "mild"),
        ("moderate or worse", vp["grade"].isin(["moderate", "severe", "occlusion"])))]
    m = vp[miss]
    cols = [c for c in (*helpers.ORDER, "off trunk", "unreadable", "artery not split", "no contour named") if (m["landed"] == c).any()]
    t = crosstab(m["segment"], m["landed"], helpers.ORDER, cols)
    return ["## 4. Miss rate: visual plaque without a contour in the split segment\n",
            f"A contour lies in a split segment when it overlaps it by at least {helpers.MIN_OVERLAP:g} mm. Miss = the "
            "visual read has plaque in the segment and the segment was analysed in Medis "
            "(`medis_finished` = 1), but no Medis contour lies in the split segment of that name. "
            f"Visual-plaque segments: {count(len(allvp))}; Medis-analysed: {count(len(vp))} "
            f"({show(pct(len(vp), len(allvp)))} %).\n",
            table(["segment", "Medis-analysed visual plaque", "misses", "% missed"], rows),
            "Where the Medis contour named after a missed segment lay instead (rows: missed segment):\n",
            table(["missed \\ landed in", *t.columns], [(r, *v) for r, v in zip(t.index, suppress(t.to_numpy()))])
            if len(m) else "_No misses._\n"]


def main_split_check():
    ap = argparse.ArgumentParser(description=DOC_SPLIT_CHECK, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--medis", default=str(Path(helpers.ROOT) / helpers.MEDIS_DIR))
    ap.add_argument("--trees", choices=("medis", "tracer"), default="medis")
    ap.add_argument("--src", help="tree folder (default: the Medis centerline trees; required for tracer)")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    if args.trees == "tracer" and not args.src:
        ap.error("--trees tracer needs --src")
    src = Path(args.src or Path(args.medis) / "Analysis_Processed" / "centerline_tree")
    trees = sorted(src.rglob("*.vtk" if args.trees == "medis" else TRACER_GLOB))
    args.out = args.out or str(Path(OUT_DIR) / ("split_check.md" if args.trees == "medis" else "split_check_tracer.md"))
    if args.trees == "medis":
        helpers.read_label_codes((f, f) for f in trees)  # names for codes a file leaves unnamed
    contours = helpers.contour_files(args.medis)
    bl = helpers.load_sheets(helpers.ROOT)["BL"]
    bl = bl.assign(id=bl["study_id"].map(helpers.norm_id)).drop_duplicates("id").set_index("id")
    cons, seg = helpers.build(trees, contours, bl, helpers.tree_points if args.trees == "medis" else tracer_tree)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(report(cons, seg, len(trees), len(contours)), encoding="utf-8")
    print(f"{len(trees)} trees, {len(contours)} BL contour sets -> {args.out}")


# ====================================================================================================
# split_figure: was CGPS_data/split_example_figure.py
# ====================================================================================================

DOC_SPLIT_FIGURE = """Is the visual-analysis plaque in a split segment with a Medis contour? Two Medis trees side by
side, one where every segment with visual plaque holds a contour and one where one does not
(the figure for data_chapter.py (contour_coverage)).

    python CGPS_data/thesis_final/s01_extraction.py split_figure [--artery LAD] [--seed 0]
                                             [--good STUDY_ID] [--bad STUDY_ID] [--out DIR]

Top: the split trunk in 3D (LPS mm), coloured by segment, with a grey sleeve where a Medis contour
lies and a red sleeve on a segment with visual plaque but no contour. Bottom: the straightened trunk
with each contour's extent and the BL visual grade per segment.

A segment holds a contour when a contour on the trunk has its largest overlap there (by location, as
in s01_extraction.py (split_check)). Good = at least two segments with visual plaque, all holding a contour. Poor = a
segment with visual plaque holds no contour, while another contour lies on the trunk (so Medis did
analyse this artery). Without --good / --bad the trees are picked at random (seeded) among the trunks
split from the Medis labels. Runs on dtu-gpu-7 and only draws a figure
there: no coordinates are written, and the IDs are printed to the terminal only, never put in the
image or its file name. The figure still shows two patients' anatomy: check with Kit before it
leaves the server.
"""


SURF, INK, INK2, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"


COLORS = ("#2a78d6", "#eb6834", "#1baf7a")


MISMATCH = "#e34948"


pretty = lambda seg: seg.replace("lad", "LAD").replace("rca", "RCA").replace("cx", "CX")


def example(f, artery, contours_of, bl):
    """Everything to draw one tree, with kind 'good' / 'bad' / None."""
    try:
        X, lab, G = graph(helpers.tree_points(f))
        info = {}
        res = split(X, lab, G, info=info)
    except Exception:  # noqa: BLE001 - not an example
        return None
    if artery not in res or info[artery]["source"] != "medis_label":
        return None
    pm, md, end, _, Y, s = res[artery]
    bounds = dict(zip(NAMES[artery], zip((0, pm, md), (pm, md, end))))
    pid = helpers.id_from_name(f.name)
    grades = {seg: visual(bl, pid, seg) for seg in NAMES[artery]}
    cons = []
    for name, files in contours_of.items():
        if ARTERY_OF.get(name, "").upper() != artery or not set(COVERS.get(name, ())) & set(NAMES[artery]):
            continue
        try:
            P = contour_points(files)
        except Exception:  # noqa: BLE001 - contour skipped
            continue
        if len(P) < 2 or np.median(helpers.nearest(P, Y)[0]) > OFF_TRUNK:
            continue
        lo, hi = np.percentile(s[np.ravel(helpers.nearest(P, Y)[1])], [5, 95])
        overlap = {g: max(0.0, min(hi, bh) - max(lo, bl_)) for g, (bl_, bh) in bounds.items()}
        cons.append({"name": name, "extent": (lo, hi), "assigned": max(overlap, key=overlap.get)})
    plaque = [seg for seg, g in grades.items() if g == "plaque"]
    if not cons or not plaque:
        return None
    missed = [seg for seg in plaque if seg not in {c["assigned"] for c in cons}]
    kind = "bad" if missed else "good" if len(plaque) >= 2 else None
    return {"pid": pid, "kind": kind, "X": X, "G": G, "Y": Y, "s": s, "bounds": bounds, "grades": grades,
            "cons": cons, "missed": missed}


def draw_3d(ax, e, artery):
    X, G, Y, s = e["X"], e["G"], e["Y"], e["s"]
    color = dict(zip(NAMES[artery], COLORS))
    c, reach = Y.mean(0), np.ptp(Y, axis=0).max()
    rows, cols = G.nonzero()
    for i, j in zip(rows, cols):  # the rest of the tree around this trunk, faint
        if i < j and np.linalg.norm(X[i] - c) < reach:
            ax.plot(*X[[i, j]].T, color=GRID, lw=1.2)
    for con in e["cons"]:  # sleeve where a Medis contour lies
        lo, hi = con["extent"]
        m = (s >= lo) & (s <= hi)
        ax.plot(*Y[m].T, color=INK2, lw=11, alpha=0.25, solid_capstyle="round")
    for seg in e["missed"]:  # visual plaque, no contour
        lo, hi = e["bounds"][seg]
        m = (s >= lo) & (s <= hi)
        ax.plot(*Y[m].T, color=MISMATCH, lw=11, alpha=0.35, solid_capstyle="round")
    for seg, (lo, hi) in e["bounds"].items():
        m = (s >= lo) & (s <= hi)
        ax.plot(*Y[m].T, color=color[seg], lw=3.5, solid_capstyle="round")
        k = np.argmin(abs(s - (lo + hi) / 2))
        ax.text(*(Y[k] + [0, 0, 6]), pretty(seg), color=INK, fontweight="bold", fontsize=9, ha="center")
    ax.set_box_aspect(np.ptp(Y, axis=0) + 1e-6, zoom=1.35)
    ax.view_init(elev=20, azim=-60)
    ax.set_axis_off()


def draw_straight(ax, e, artery):
    bounds, s = e["bounds"], e["s"]
    end = s[-1] if len(s) else 1
    color = dict(zip(NAMES[artery], COLORS))
    gap = 0.004 * end  # surface gap between neighbouring boxes
    for label, yy in (("split\nsegments", 3), ("Medis\ncontours", 2), ("visual\nanalysis", 1)):
        ax.text(-0.03 * end, yy, label, ha="right", va="center", color=INK2, fontsize=8)
    for seg, (lo, hi) in bounds.items():
        ax.add_patch(FancyBboxPatch((lo + gap, 2.75), max(hi - lo - 2 * gap, 0.1), 0.5,
                                    boxstyle="round,pad=0,rounding_size=0.15", fc=color[seg], ec="none"))
        ax.text((lo + hi) / 2, 3, pretty(seg), ha="center", va="center", color="white", fontweight="bold", fontsize=8)
        g, missed = e["grades"][seg], seg in e["missed"]
        ax.add_patch(FancyBboxPatch((lo + gap, 0.75), max(hi - lo - 2 * gap, 0.1), 0.5,
                                    boxstyle="round,pad=0,rounding_size=0.15",
                                    fc=MISMATCH if missed else INK2 if g == "plaque" else SURF,
                                    ec=MISMATCH if missed else INK2, lw=1))
        ax.text((lo + hi) / 2, 1, "plaque,\nno contour" if missed else g, ha="center", va="center",
                color="white" if g == "plaque" else INK2, fontsize=7.5 if missed else 8)
    for k, con in enumerate(sorted(e["cons"], key=lambda c: c["extent"][0])):
        lo, hi = con["extent"]
        seg = COVERS[con["name"]][0]
        yy = 2 + (0.13 if k % 2 else -0.13)
        ax.plot([lo, hi], [yy, yy], color=color.get(seg, MUTED), lw=6, solid_capstyle="butt")
        ax.text((lo + hi) / 2, yy + 0.17, pretty(con["name"]), ha="center", va="bottom", color=INK, fontsize=7.5)
    for lo, _ in list(bounds.values())[1:]:
        ax.axvline(lo, color=GRID, lw=1, zorder=0)
    cuts = [0] + [lo for lo, _ in list(bounds.values())[1:]] + [end]
    ax.set_xticks(cuts); ax.set_xticklabels([f"{v:.0f}" for v in cuts[:-1]] + [f"{end:.0f} mm"], color=INK2, fontsize=7.5)
    ax.set_xlim(-0.3 * end, 1.03 * end); ax.set_ylim(0.4, 3.6)
    ax.tick_params(length=0); [sp.set_visible(False) for sp in ax.spines.values()]; ax.set_yticks([])


def figure(good, bad, artery, out):
    fig = plt.figure(figsize=(12, 8), facecolor=SURF)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.2, 1], hspace=0.0, wspace=0.08)
    titles = {"good": "Good overlap: every segment with visual plaque\nholds a Medis contour",
              "bad": "Poor overlap: a segment with visual plaque\nholds no Medis contour"}
    for col, (kind, e) in enumerate((("good", good), ("bad", bad))):
        ax = fig.add_subplot(gs[0, col], projection="3d"); ax.set_facecolor(SURF)
        draw_3d(ax, e, artery)
        ax.set_title(f"{'AB'[col]}  {titles[kind]}", loc="left", fontsize=10, fontweight="bold", color=INK)
        ax = fig.add_subplot(gs[1, col]); ax.set_facecolor(SURF)
        draw_straight(ax, e, artery)
    handles = [Line2D([], [], color=INK2, lw=8, alpha=0.25, label="Medis contour"),
               Line2D([], [], color=MISMATCH, lw=8, alpha=0.35, label="visual plaque, no Medis contour")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURF)
    plt.close(fig)


def main_split_figure():
    ap = argparse.ArgumentParser(description=DOC_SPLIT_FIGURE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--artery", default="LAD", choices=list(NAMES))
    ap.add_argument("--good", help="study_id of the good example (default: random)")
    ap.add_argument("--bad", help="study_id of the poor example (default: random)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--medis", default=str(Path(helpers.ROOT) / helpers.MEDIS_DIR))
    ap.add_argument("--out", default=str(Path(OUT_DIR) / "split_example"))
    args = ap.parse_args()
    trees = sorted((Path(args.medis) / "Analysis_Processed" / "centerline_tree").rglob("*.vtk"))
    helpers.read_label_codes((f, f) for f in trees)  # names for codes a file leaves unnamed
    by_id = {}
    for (pid, name), files in contour_files(args.medis).items():
        by_id.setdefault(pid, {})[name] = files
    bl = helpers.load_sheets(helpers.ROOT)["BL"]
    bl = bl.assign(id=bl["study_id"].map(helpers.norm_id)).drop_duplicates("id").set_index("id")
    random.Random(args.seed).shuffle(trees)
    wanted = {k: helpers.norm_id(v) for k, v in (("good", args.good), ("bad", args.bad)) if v}
    found = {}
    for f in trees:
        pid = helpers.id_from_name(f.name)
        kinds = [k for k in ("good", "bad") if k not in found and wanted.get(k) in (None, pid)]
        if not kinds:
            continue
        e = example(f, args.artery, by_id.get(pid, {}), bl)
        if e and e["kind"] in kinds:
            found[e["kind"]] = e
        if len(found) == 2:
            break
    missing = {"good", "bad"} - set(found)
    if missing:
        raise SystemExit(f"no {' / '.join(sorted(missing))} example found for {args.artery}")
    Path(args.out).mkdir(parents=True, exist_ok=True)
    out = Path(args.out) / f"split_example_{args.artery}_seed{args.seed}.png"
    figure(found["good"], found["bad"], args.artery, out)
    print(f"good: tree {found['good']['pid']}, poor: tree {found['bad']['pid']} (keep on the server) -> {out}")


# ====================================================================================================
# command line
# ====================================================================================================

COMMANDS = {
    "labels": main_labels,
    "split": main_split,
    "tracer_probe": main_tracer_probe,
    "lumen_probe": main_lumen_probe,
    "trace_origin": main_trace_origin,
    "bifurcation_point": main_bifurcation_point,
    "split_check": main_split_check,
    "split_figure": main_split_figure,
}
CHECKS = ("split",)  # the commands with a --check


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
