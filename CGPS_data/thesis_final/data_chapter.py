"""Data chapter (Thesis_coronary/content/data/): quality checks of the HØ_10Y files, the outcome statistics, the clean baseline and the Medis numbers.

    python CGPS_data/thesis_final/data_chapter.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/data_chapter.py --check               # every check of this section, no data

Commands (each was a script of its own until 2026-12-06; its docstring is DOC_<COMMAND> below):
  centerline_qc          Explore and quality-check the Medis-derived coronary centerlines (Herlev-Østerbro / CGPS
  hoe10y_qc              Quality check of the HØ_10Y dataset that Kit uploaded to dtu-gpu-7:/data/kimbr/HØ_10Y/:
  stats                  Aggregate statistics on the CGPS baseline (BL) and follow-up (FU) tables, for choosing the
  clean_count            How many scans are left in the clean-baseline cohort (BL ct_cag_sis == 0 and ct_cag_sss == 0).
  clean_location         Where does plaque appear at FU in patients with a clean baseline (BL ct_cag_sis == 0 and ct_cag_sss == 0)?
  medis_match            Match the Medis centerline trees to the visual reads and count the outcome groups.
  medis_missing          Which patients with plaque at BL (visual read) have no Medis centerline tree, and where is their plaque?
  contour_coverage       How much of the visual-analysis plaque has a Medis contour?
  sheets_probe           What is in each .xlsx of the visual-analysis folder (rows, ids, dates, stenosis coding).
  outcome_counts         Results 01 counts on the corrected sheets: linked to centerlines and lumen, outcome per BL group.
  sheet_coverage         How many participants with CoronaryExplorer centerlines are missing from the visual-analysis sheets.
  data_counts            The Data chapter counts: CCTA volumes per visit, Medis trees and contour segments.

Shared functions are in helpers.py.
"""


from __future__ import annotations

import argparse
import fnmatch
import io
import json
import random
import re
import sys
import traceback
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

import helpers
from helpers import (BL_PATH, build, contour_files, count, count_of, COVERS, FU_PATH, load, num, ORDER, OUT_DIR, pct,
    SEGMENTS, suppress, table, yes)


# ====================================================================================================
# centerline_qc: was CGPS_data/centerline_qc.py
# ====================================================================================================

DOC_CENTERLINE_QC = """Explore and quality-check the Medis-derived coronary centerlines (Herlev-Østerbro / CGPS
baseline cohort, 744 cases) that Kit uploaded to /data/kimbr/centerlines_hø_10Y.zip.

    python CGPS_data/thesis_final/data_chapter.py centerline_qc                                # uses ZIP_PATH and OUT_DIR below
    python CGPS_data/thesis_final/data_chapter.py centerline_qc --src /path/to/zip_or_folder --out ~/centerline_qc
    python CGPS_data/thesis_final/data_chapter.py centerline_qc --inspect                      # only list what is in the zip
    python CGPS_data/thesis_final/data_chapter.py centerline_qc --limit 20                     # quick trial on the first 20 cases

Needs numpy, pandas and matplotlib (all in the base conda env). scipy is used if present (faster
nearest-neighbour search). Legacy .vtk files (Kit's <id>_centerline.vtk; ASCII or binary, VTK 4.x or
5.1) are read without extra packages; only binary/compressed .vtp needs `pip install vtk`.
Files that are not centerlines (e.g. analysis_processed.log) are not counted as cases; the start
of the log is shown in inventory.md.

The zip is read in place (nothing is extracted, the zip is never modified). Everything is written
to OUT_DIR:
- inventory.md        what is in the zip: file types, folder layout, guessed cases, the first lines
                      / data arrays of one example file per type. Start here: if the parser did
                      not understand the files, this shows why (and what to change).
- report.md           the quality report: segment presence, lengths per segment, unlabelled
                      length, branch points, connected components, expected segment
                      connections (LM->LAD/LCX, LAD->D1, ...), unexpected contacts, red flags.
- per_case.csv        one row per case with all per-case metrics and flags.
- segment_lengths.csv one row per case x segment (length in mm).
- label_values.csv    every raw label value seen and how it was mapped to a segment name.
- figures/*.png       length distributions per segment, unlabelled %, branch points, presence.
The report and CSVs contain case IDs (file / folder names); keep them on the DTU machine.

How the checks work
- Every file is turned into polylines (ordered 3D points in mm) with a segment label per point.
  Labels come from a point/cell array or JSON/CSV field whose name looks like a label
  (label, segment, class, name, vessel, ...), or from the JSON key / file name they sit under.
- Polylines are joined into one graph per case: points closer than DEDUP_TOL are the same node,
  and a polyline end is joined to the nearest point of another polyline if it is within
  JOIN_TOL mm. Branch points = nodes with >= 3 neighbours, end points = 1 neighbour.
- Lengths are summed over unique graph edges, so overlapping polylines (e.g. every branch
  exported from the ostium) are not double counted; the overlap itself is reported.
- Two segments are "connected" if a graph edge joins them directly, or "via unlabelled" if they
  both touch the same stretch of unlabelled points.
Raw labels are mapped to SCCT-style names (LM, pLAD, mLAD, dLAD, D1, D2, IM, pCX, mCX, dCX, OM1,
OM2, pRCA, mRCA, dRCA, PDA, PLA) by normalise_label(); check label_values.csv that the mapping is
right. Numeric labels 1-18 are read as the SCCT 18-segment numbers when LABEL_NUMBERING = "auto"
and every numeric label is in 0-18 (0 = unlabelled) - confirm this with Kit.
"""


# ---- edit these before running (or override with --src / --out) ----
ZIP_PATH = "/data/kimbr/centerlines_hø_10Y.zip"


OUT_DIR_CENTERLINE_QC = "/home/s254124/thesis/data_exploration/results/centerline_qc"


EXPECTED_CASES = 744


DEDUP_TOL = 0.01


JOIN_TOL = 1.0


GAP_FACTOR = 5.0


GAP_MIN = 3.0


OVERLAP_TOL = 0.5


SHORT_SEGMENT = 2.0


COMPLETE_RCA_NEEDS_DRCA = True


CASE_FROM = "auto"


SKIP = ("__MACOSX/*", "*/.DS_Store", ".DS_Store", "*/._*", "._*", "*/Thumbs.db")


TEXT_EXT = {".json", ".csv", ".txt", ".tsv", ".dat", ".xml", ".vtk", ".vtp", ".ctl", ".cl"}


PARSEABLE = {".json", ".csv", ".txt", ".tsv", ".dat", ".xml", ".vtk", ".vtp", ".npy", ".npz",
             ".ctl", ".cl"}


# ---- segment names ----
SEGMENTS_CENTERLINE_QC = ("LM", "pLAD", "mLAD", "dLAD", "LAD", "D1", "D2", "D3", "IM",
            "pCX", "mCX", "dCX", "CX", "OM1", "OM2", "OM3",
            "pRCA", "mRCA", "dRCA", "RCA", "PDA", "PLA")


LAD = {"pLAD", "mLAD", "dLAD", "LAD"}


CX = {"pCX", "mCX", "dCX", "CX"}


RCA = {"pRCA", "mRCA", "dRCA", "RCA"}


# (child, allowed parents): the child should touch at least one of them
EXPECTED = [
    ("pLAD", {"LM"}), ("pCX", {"LM"}), ("mLAD", {"pLAD"}), ("dLAD", {"mLAD"}),
    ("mCX", {"pCX"}), ("dCX", {"mCX"}), ("mRCA", {"pRCA"}), ("dRCA", {"mRCA"}),
    ("LAD", {"LM", "pLAD"}), ("CX", {"LM", "pCX"}),  # unsplit trunk, e.g. Kit's "13:LCx" after pCx
    ("D1", LAD), ("D2", LAD), ("D3", LAD), ("IM", {"LM", "pLAD", "pCX", "LAD", "CX"}),
    ("OM1", CX), ("OM2", CX), ("OM3", CX),
    ("PDA", RCA | CX), ("PLA", RCA | CX | {"PDA"}),
]


EXPECTED_PAIRS = {frozenset((c, p)) for c, ps in EXPECTED for p in ps}


# contacts that should never happen (whole-artery level)
TERRITORY = {**{s: "LM" for s in ("LM",)}, **{s: "LAD" for s in LAD | {"D1", "D2", "D3"}},
             **{s: "CX" for s in CX | {"OM1", "OM2", "OM3"}}, **{s: "RCA" for s in RCA},
             "IM": "IM", "PDA": "PDA", "PLA": "PLA"}


IMPOSSIBLE = {frozenset(p) for p in (("LAD", "RCA"), ("LM", "RCA"), ("CX", "RCA"))}


# ============================================================ reading the source
class Source:
    """A zip (read in place, nested zips included) or a folder; members are relative paths."""

    def __init__(self, path):
        self.path = Path(path).expanduser()
        self.nested = {}
        if self.path.is_dir():
            self.zip = None
            self.members = sorted(str(p.relative_to(self.path)) for p in self.path.rglob("*")
                                  if p.is_file())
        else:
            self.zip = zipfile.ZipFile(self.path)
            self.members = []
            for info in self.zip.infolist():
                if info.is_dir():
                    continue
                if info.filename.lower().endswith(".zip"):
                    inner = zipfile.ZipFile(io.BytesIO(self.zip.read(info)))
                    for i in inner.infolist():
                        if not i.is_dir():
                            name = info.filename[:-4] + "/" + i.filename
                            self.nested[name] = (inner, i.filename)
                            self.members.append(name)
                else:
                    self.members.append(info.filename)
        self.members = [m for m in self.members if not any(fnmatch.fnmatch(m, p) for p in SKIP)]

    def read(self, name) -> bytes:
        if name in self.nested:
            z, inner = self.nested[name]
            return z.read(inner)
        if self.zip is None:
            return (self.path / name).read_bytes()
        return self.zip.read(name)


def group_cases(members):
    """{case_id: [member, ...]}: one folder per case, or one file per case. Files the script
    cannot read (e.g. a .log) are not cases; they are listed in the inventory only."""
    members = [m for m in members if helpers.ext(m) in PARSEABLE or helpers.ext(m).endswith(".gz")]
    parts = [m.split("/") for m in members]
    root = 0  # strip folders shared by every member
    while parts and all(len(p) > root + 1 for p in parts) and len({p[root] for p in parts}) == 1:
        root += 1
    mode = CASE_FROM
    if mode == "auto":
        mode = "folder" if all(len(p) > root + 1 for p in parts) else "file"
    cases = defaultdict(list)
    for m, p in zip(members, parts):
        if mode == "folder" and len(p) > root + 1:
            cid = p[root]
        else:
            cid = re.sub(r"(\.[A-Za-z0-9]+)+$", "", p[-1])
            cid = re.sub(r"[_\-\s]?(centerlines?|centrelines?|cl)$", "", cid, flags=re.I) or cid
        cases[cid].append(m)
    natural = lambda c: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", c[0])]
    return dict(sorted(cases.items(), key=natural)), mode, "/".join(parts[0][:root]) if parts else ""


def split_gaps(polys):
    out, n_gaps = [], 0
    for p in polys:
        if len(p.pts) < 2:
            continue
        step = np.linalg.norm(np.diff(p.pts, axis=0), axis=1)
        med = np.median(step) if len(step) else 0
        cut = np.where(step > max(GAP_MIN, GAP_FACTOR * med))[0]
        n_gaps += len(cut)
        if p.explicit:  # keep the file's connectivity; just count the jumps
            out.append(p)
            continue
        bounds = [0, *(cut + 1), len(p.pts)]
        for a, b in zip(bounds[:-1], bounds[1:]):
            if b - a >= 2:
                out.append(helpers.Poly(p.pts[a:b], p.labels[a:b], None if p.radius is None else p.radius[a:b],
                                p.source, p.explicit))
    return out, n_gaps


def analyse_case(polys):
    polys, n_gaps = split_gaps(polys)
    polys = [p for p in polys if len(p.pts) >= 2 and np.isfinite(p.pts).all()]
    if not polys:
        raise ValueError("no usable polyline (all empty or non-finite)")
    P = np.concatenate([p.pts for p in polys])
    L = [helpers.normalise_label(l) for p in polys for l in p.labels]
    pid = np.concatenate([np.full(len(p.pts), i) for i, p in enumerate(polys)])

    # nodes: points closer than DEDUP_TOL are one node
    key = np.round(P / DEDUP_TOL).astype(np.int64)
    _, node, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    node = node.ravel()
    n_nodes = node.max() + 1
    node_pts = np.zeros((n_nodes, 3)); node_pts[node] = P
    node_lab = [None] * n_nodes
    for i, l in enumerate(L):
        if node_lab[node[i]] is None:
            node_lab[node[i]] = l

    edges = set()
    start = 0
    for p in polys:
        idx = node[start:start + len(p.pts)]
        edges.update((min(a, b), max(a, b)) for a, b in zip(idx[:-1], idx[1:]) if a != b)
        start += len(p.pts)
    # join polyline ends to the nearest point of another polyline
    n_joined = 0
    starts = np.cumsum([0] + [len(p.pts) for p in polys])
    for i, p in enumerate(polys):
        other = pid != i
        if not other.any():
            continue
        for e_idx in (starts[i], starts[i + 1] - 1):
            d, j = helpers.nearest(P[e_idx][None], P[other])
            j = np.where(other)[0][j[0]] if np.ndim(j) else np.where(other)[0][j]
            d = float(np.ravel(d)[0])
            a, b = node[e_idx], node[j]
            if a != b and d <= JOIN_TOL:
                if (min(a, b), max(a, b)) not in edges:
                    n_joined += 1
                edges.add((min(a, b), max(a, b)))

    E = np.array(sorted(edges)) if edges else np.zeros((0, 2), int)
    deg = np.bincount(E.ravel(), minlength=n_nodes)
    elen = np.linalg.norm(node_pts[E[:, 0]] - node_pts[E[:, 1]], axis=1) if len(E) else np.zeros(0)

    # lengths per label (an edge between two labels is split half/half)
    seg_len = defaultdict(float)
    for (a, b), l in zip(E, elen):
        la, lb = node_lab[a], node_lab[b]
        seg_len[la] += l / 2
        seg_len[lb] += l / 2
    total = float(elen.sum())
    unl = seg_len.pop(None, 0.0)

    # connected components (union-find)
    parent = np.arange(n_nodes)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in E:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    roots = np.array([find(i) for i in range(n_nodes)])
    comp_len = defaultdict(float)
    for (a, _), l in zip(E, elen):
        comp_len[roots[a]] += l
    comp_labels = defaultdict(set)
    for i, l in enumerate(node_lab):
        if l:
            comp_labels[roots[i]].add(TERRITORY.get(l, l))
    comps = set(roots)
    tiny = sum(1 for c in comps if comp_len[c] < 10)
    left_right_joined = any({"LM", "RCA"} <= s or ({"LAD", "RCA"} <= s) for s in comp_labels.values())

    # label contacts: direct, and via a stretch of unlabelled nodes
    direct = Counter()
    for a, b in E:
        la, lb = node_lab[a], node_lab[b]
        if la and lb and la != lb:
            direct[frozenset((la, lb))] += 1
    adj = defaultdict(list)
    for a, b in E:
        adj[a].append(b); adj[b].append(a)
    via = set()
    seen = np.zeros(n_nodes, bool)
    for s in range(n_nodes):
        if node_lab[s] is not None or seen[s]:
            continue
        stack, touching = [s], set()
        seen[s] = True
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if node_lab[y] is None and not seen[y]:
                    seen[y] = True; stack.append(y)
                elif node_lab[y] is not None:
                    touching.add(node_lab[y])
        touching = sorted(touching)
        via.update(frozenset((x, y)) for i, x in enumerate(touching) for y in touching[i + 1:])

    # overlap between polylines (same path exported twice, or near-parallel copies)
    overlap = 0.0
    if len(polys) > 1:
        shared = counts[node] > 1
        for i, p in enumerate(polys):
            idx = np.arange(starts[i], starts[i + 1])
            other = pid != i
            d, _ = helpers.nearest(P[idx], P[other])
            cum = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(p.pts, axis=0), axis=1))])
            inner = (cum > 2.0) & (cum < cum[-1] - 2.0)
            ov = inner & ((np.ravel(d) <= OVERLAP_TOL) | shared[idx])
            step = np.diff(cum, prepend=0)
            overlap += float(step[ov].sum())

    spacing = np.concatenate([np.linalg.norm(np.diff(p.pts, axis=0), axis=1) for p in polys])
    radius = np.concatenate([p.radius for p in polys if p.radius is not None]) if any(
        p.radius is not None for p in polys) else np.zeros(0)
    labs = {l for l in node_lab if l}
    ext_ = P.max(0) - P.min(0)
    m = {
        "n_polylines": len(polys), "n_points": len(P), "n_nodes": int(n_nodes),
        "total_mm": round(total, 2), "unlabelled_mm": round(unl, 2),
        "unlabelled_pct": round(100 * unl / total, 2) if total else np.nan,
        "n_components": len(comps), "n_tiny_components": tiny,
        "n_branch_points": int((deg >= 3).sum()), "n_end_points": int((deg == 1).sum()),
        "max_degree": int(deg.max()) if len(deg) else 0,
        "n_isolated_points": int((deg == 0).sum()),
        "n_gaps": n_gaps, "n_joins": n_joined, "overlap_mm": round(overlap, 2),
        "median_spacing_mm": round(float(np.median(spacing)), 4),
        "max_spacing_mm": round(float(spacing.max()), 3),
        "extent_x": round(float(ext_[0]), 1), "extent_y": round(float(ext_[1]), 1),
        "extent_z": round(float(ext_[2]), 1),
        "median_radius": round(float(np.nanmedian(radius)), 3) if len(radius) else np.nan,
        "unknown_labels": ";".join(sorted(l for l in labs if l[0] in "?#")),
        "left_right_joined": left_right_joined,
    }
    for c, parents in EXPECTED:
        if c not in labs or not (parents & labs):
            m[f"conn_{c}"] = "n/a"
            continue
        if any(frozenset((c, p)) in direct for p in parents):
            m[f"conn_{c}"] = "direct"
        elif any(frozenset((c, p)) in via for p in parents):
            m[f"conn_{c}"] = "via_unlabelled"
        else:
            m[f"conn_{c}"] = "missing"
    unexpected = sorted("-".join(sorted(pair)) for pair in set(direct) | via
                        if pair not in EXPECTED_PAIRS and not all(x[0] in "?#" for x in pair))
    m["unexpected_contacts"] = ";".join(unexpected)
    m["impossible_contacts"] = ";".join(
        "-".join(sorted(pair)) for pair in set(direct) | via
        if frozenset(TERRITORY.get(x, x) for x in pair) in IMPOSSIBLE)
    return m, dict(seg_len)


def flags_for(m, seg):
    has = lambda group: any(seg.get(s, 0) > 0 for s in group)
    f = []
    if not has({"LM"}): f.append("no_LM")
    if not has(LAD): f.append("no_LAD")
    if not has(CX): f.append("no_CX")
    if not has(RCA): f.append("no_RCA")
    if m["unlabelled_pct"] > 20: f.append("unlabelled>20%")
    if m["n_components"] > 2: f.append(">2_components")
    if m["n_components"] == 1 and has(RCA) and has(LAD | {"LM"}): f.append("left_and_right_in_one_tree")
    if m["left_right_joined"]: f.append("left_right_labels_joined")
    if m["impossible_contacts"]: f.append("impossible_contact")
    if any(v == "missing" for k, v in m.items() if k.startswith("conn_")): f.append("disconnected_segment")
    if any(0 < seg.get(s, 0) < SHORT_SEGMENT for s in SEGMENTS_CENTERLINE_QC): f.append(f"segment<{SHORT_SEGMENT:g}mm")
    if m["n_gaps"]: f.append("gaps_in_polyline")
    if m["unknown_labels"]: f.append("unknown_labels")
    if m["total_mm"] < 50 or m["total_mm"] > 2000: f.append("total_length_odd(units?)")
    if m["overlap_mm"] > 0.2 * m["total_mm"]: f.append("overlapping_polylines")
    return f


# ============================================================ reporting helpers
def dist_centerline_qc(x):
    x = pd.Series(x, dtype=float).dropna()
    if x.empty:
        return {"n": 0}
    q = x.quantile([0, .05, .25, .5, .75, .95, 1]).round(1).tolist()
    return {"n": len(x), "mean": round(x.mean(), 1), "min": q[0], "p5": q[1], "q1": q[2],
            "median": q[3], "q3": q[4], "p95": q[5], "max": q[6]}


def md_table(df):
    df = df.fillna("")
    cols = [str(c) for c in df.columns]
    rows = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    rows += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(rows)


def peek(src, name, n_lines=15):
    """First lines (text) or structure (binary) of one file, for the inventory."""
    data = src.read(name)
    e = helpers.ext(name)
    out = [f"### `{name}` ({len(data):,} bytes)"]
    try:
        polys, meta = helpers.parse_member(name, data)
        out.append(f"parsed: {len(polys)} polylines, {sum(len(p.pts) for p in polys):,} points; "
                   f"meta: `{json.dumps(meta, default=str)[:800]}`")
        raw = Counter(str(l) for p in polys for l in p.labels)
        out.append(f"raw label values (count of points): `{dict(raw.most_common(25))}`")
    except Exception as ex:  # noqa: BLE001 - reported, not fatal
        out.append(f"**could not parse**: {type(ex).__name__}: {ex}")
    if e in TEXT_EXT or (not e.endswith(".gz") and data[:200].isascii()):
        text = []
        for ln in data[:20000].decode("latin-1").splitlines()[:n_lines]:
            if any(ord(c) < 9 or 13 < ord(c) < 32 or ord(c) > 126 for c in ln):
                text.append("... (binary data follows)")
                break
            text.append(ln[:200])
        out.append("```\n" + "\n".join(text) + "\n```")
    return "\n\n".join(out)


def inventory_centerline_qc(src, cases, mode, root):
    exts = Counter(helpers.ext(m) for m in src.members)
    per_case = Counter(len(v) for v in cases.values())
    depth = Counter(m.count("/") for m in src.members)
    lines = [
        "# Centerline inventory", "",
        f"Source: `{src.path}`", "",
        f"- files: {len(src.members):,} (after skipping {', '.join(SKIP)})",
        f"- common root folder: `{root or '(none)'}`",
        f"- cases: {len(cases):,} (one per {mode}); expected {EXPECTED_CASES}",
        f"- files per case: {dict(sorted(per_case.items()))}",
        f"- folder depth of files: {dict(sorted(depth.items()))}",
        f"- file types: {dict(exts.most_common())}", "",
        "Example paths:", "", "```", *src.members[:15], "```", "",
        "Example case IDs: " + ", ".join(f"`{c}`" for c in list(cases)[:10]), "",
        "File names within cases (most common, case ID removed):", "",
    ]
    names = Counter()
    for cid, ms in cases.items():
        for m in ms:
            names[Path(m).name.replace(cid, "<case>")] += 1
    lines += [f"- `{k}`: {v}" for k, v in names.most_common(25)]
    lines += ["", "## One example file per type", ""]
    for e in exts:
        example = next(m for m in src.members if helpers.ext(m) == e)
        if e in PARSEABLE or e.endswith(".gz"):
            lines.append(peek(src, example))
        else:  # e.g. a processing log: not a case, but show its start
            data = src.read(example)
            text = data[:20000].decode("utf-8", errors="replace").splitlines()[:40]
            lines.append(f"### `{example}` ({len(data):,} bytes, not a centerline file - first lines)\n\n"
                         "```\n" + "\n".join(ln[:200] for ln in text) + "\n```")
        lines.append("")
    return "\n".join(lines)


TRUNKS_CENTERLINE_QC = {  # dominance-independent trunks; segments in order, each joined to the one before it
    "LAD": ["LM", "pLAD", "mLAD", "dLAD"],
    "CX": ["LM", "pCX", "CX"],
    "RCA": ["pRCA", "mRCA", "dRCA"],
    "RCA_no_dRCA": ["pRCA", "mRCA"],
}


def complete_trunks(df, seg):
    """Boolean columns complete_<trunk> and complete_trunks, one value per case (rows of df)."""
    n = len(df)
    s = seg.reindex(df["case"]).fillna(0)
    ok = lambda x: (s[x] > 0).to_numpy() if x in s.columns else np.zeros(n, bool)
    joined = lambda x: df[f"conn_{x}"].isin(["direct", "via_unlabelled"]).to_numpy() if f"conn_{x}" in df else np.zeros(n, bool)
    out = {f"complete_{k}": np.logical_and.reduce([ok(x) for x in v] + [joined(x) for x in v[1:]])
           for k, v in TRUNKS_CENTERLINE_QC.items()}
    rca = out["complete_RCA"] if COMPLETE_RCA_NEEDS_DRCA else out["complete_RCA_no_dRCA"]
    out["complete_trunks"] = out["complete_LAD"] & out["complete_CX"] & rca
    return pd.DataFrame(out, index=df.index)


def write_id_lists(df, out):
    """complete_trunks.txt (all three trunks complete) and one list per trunk, one case ID per line."""
    rca_rule = "pRCA -> mRCA -> dRCA" if COMPLETE_RCA_NEEDS_DRCA else "pRCA -> mRCA (dRCA not required)"
    lists = {
        "complete_trunks.txt": ("complete_trunks", "LAD, CX and RCA trunks all complete: LM -> pLAD -> mLAD -> dLAD, "
                           f"LM -> pCx -> LCx, {rca_rule}"),
        "complete_LAD.txt": ("complete_LAD", "LAD trunk complete: LM -> pLAD -> mLAD -> dLAD"),
        "complete_CX.txt": ("complete_CX", "CX trunk complete: LM -> pCx -> LCx"),
        "complete_RCA.txt": ("complete_RCA", "RCA trunk complete: pRCA -> mRCA -> dRCA"),
        "complete_RCA_no_dRCA.txt": ("complete_RCA_no_dRCA", "RCA trunk complete without dRCA: pRCA -> mRCA"),
    }
    for fn, (col, rule) in lists.items():
        ids = df.loc[df[col], "case"].astype(str).tolist()
        head = [f"# {rule}",
                "# complete = every segment present and joined to the one before it (directly or via unlabelled points)",
                f"# {len(ids)} of {len(df)} cases", ""]
        (out / fn).write_text("\n".join(head + ids) + "\n", encoding="utf-8")


def plots(df, seg, out, sub="all", title=""):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available - skipping figures")
        return
    fig_dir = out / "figures" / sub
    fig_dir.mkdir(parents=True, exist_ok=True)
    seg = seg.reindex(df["case"]).fillna(0)
    title = f"{title} (n = {len(df)} cases)"
    blue = "#2a6fb0"
    present = [s for s in SEGMENTS_CENTERLINE_QC if s in seg.columns and seg[s].gt(0).any()]
    others = sorted(c for c in seg.columns if c not in SEGMENTS_CENTERLINE_QC)
    cols = present + others
    if cols:
        n = len(cols)
        nc = 4
        nr = int(np.ceil(n / nc))
        fig, axes = plt.subplots(nr, nc, figsize=(4 * nc, 2.6 * nr), squeeze=False)
        for ax, s in zip(axes.ravel(), cols):
            x = seg[s][seg[s] > 0]
            ax.hist(x, bins=30, color=blue, edgecolor="white", linewidth=0.5)
            ax.set_title(f"{s}  (n={len(x)}, median {x.median():.0f} mm)", fontsize=9)
            ax.set_xlabel("length (mm)", fontsize=8)
            ax.tick_params(labelsize=7)
            ax.spines[["top", "right"]].set_visible(False)
        for ax in axes.ravel()[n:]:
            ax.axis("off")
        fig.suptitle(title, fontsize=11)
        fig.tight_layout()
        fig.savefig(fig_dir / "segment_lengths.png", dpi=130)
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(max(6, 0.45 * len(cols)), 3.2))
        pres = 100 * seg[cols].gt(0).sum() / len(seg)
        ax.bar(range(len(cols)), pres, color=blue, width=0.7)
        ax.set_xticks(range(len(cols)), cols, rotation=60, fontsize=7, ha="right")
        ax.set_ylabel("% of cases with segment")
        ax.set_ylim(0, 100)
        ax.set_title(title, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig(fig_dir / "segment_presence.png", dpi=130)
        plt.close(fig)

    for col, xl, fn in (("unlabelled_pct", "unlabelled length (% of total)", "unlabelled_pct"),
                        ("n_branch_points", "branch points per case", "branch_points"),
                        ("total_mm", "total centerline length (mm)", "total_length"),
                        ("n_components", "connected components per case", "components")):
        x = df[col].dropna()
        if x.empty:
            continue
        fig, ax = plt.subplots(figsize=(5, 3))
        discrete = col in ("n_branch_points", "n_components")
        bins = np.arange(x.min() - 0.5, x.max() + 1.5) if discrete and x.max() - x.min() < 60 else 30
        ax.hist(x, bins=bins, color=blue, edgecolor="white", linewidth=0.5)
        ax.set_xlabel(xl)
        ax.set_ylabel("cases")
        ax.set_title(title, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig(fig_dir / f"{fn}.png", dpi=130)
        plt.close(fig)


# ============================================================ main
def main_centerline_qc():
    ap = argparse.ArgumentParser(description=DOC_CENTERLINE_QC, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=ZIP_PATH, help="zip file or folder with the centerlines")
    ap.add_argument("--out", default=OUT_DIR_CENTERLINE_QC, help="output folder")
    ap.add_argument("--inspect", action="store_true", help="only write inventory.md")
    ap.add_argument("--limit", type=int, default=None, help="only analyse the first N cases")
    args = ap.parse_args()

    out = Path(args.out).expanduser()
    out.mkdir(parents=True, exist_ok=True)
    src = Source(args.src)
    cases, mode, root = group_cases(src.members)
    print(f"{len(src.members):,} files, {len(cases):,} cases (one per {mode})")

    inv = inventory_centerline_qc(src, cases, mode, root)
    (out / "inventory.md").write_text(inv, encoding="utf-8")
    print(f"wrote {out / 'inventory.md'}")
    if args.inspect:
        print(inv)
        return

    items = list(cases.items())[: args.limit] if args.limit else list(cases.items())
    parsed, errors, metas, raw_counter = {}, {}, Counter(), Counter()
    code_use = defaultdict(lambda: {"names": Counter(), "files": 0, "unnamed": 0, "points": 0})
    for k, (cid, ms) in enumerate(items, 1):
        polys, errs = [], []
        for m in ms:
            if helpers.ext(m) not in PARSEABLE and not helpers.ext(m).endswith(".gz"):
                continue
            try:
                p, meta = helpers.parse_member(m, src.read(m))
                polys += p
                helpers.count_codes(p, meta, code_use)
                metas[json.dumps({k_: v for k_, v in meta.items() if k_ != "n_lines"}, sort_keys=True, default=str)[:400]] += 1
            except Exception as ex:  # noqa: BLE001 - collected and reported
                errs.append(f"{Path(m).name}: {type(ex).__name__}: {ex}"[:300])
        if polys:
            parsed[cid] = polys
            raw_counter.update(str(l) for p in polys for l in p.labels)
        if errs or not polys:
            errors[cid] = errs or ["no parseable centerline file"]
        if k % 50 == 0:
            print(f"  read {k}/{len(items)}")

    helpers.decide_numbering(raw_counter)
    for c, u in code_use.items():  # most common name per code, over the files that name it
        if u["names"]:
            helpers._code_names[c] = u["names"].most_common(1)[0][0]
    helpers._code_names.update(helpers.CODE_NAMES)
    rows, seg_rows = [], []
    for k, (cid, polys) in enumerate(parsed.items(), 1):
        try:
            m, seg = analyse_case(polys)
        except Exception as ex:  # noqa: BLE001
            errors.setdefault(cid, []).append(f"analysis: {type(ex).__name__}: {ex}"[:300])
            continue
        m["flags"] = ";".join(flags_for(m, seg))
        rows.append({"case": cid, **m})
        seg_rows += [{"case": cid, "segment": s, "length_mm": round(v, 2)} for s, v in seg.items()]
        if k % 50 == 0:
            print(f"  analysed {k}/{len(parsed)}")

    df = pd.DataFrame(rows)
    seg_long = pd.DataFrame(seg_rows, columns=["case", "segment", "length_mm"])
    seg = (seg_long.pivot_table(index="case", columns="segment", values="length_mm", aggfunc="sum")
           .reindex(df["case"] if len(df) else []).fillna(0))
    if len(df):
        df = pd.concat([df, complete_trunks(df, seg)], axis=1)
        write_id_lists(df, out)
    df.to_csv(out / "per_case.csv", index=False)
    seg_long.to_csv(out / "segment_lengths.csv", index=False)
    lv = pd.DataFrame([(raw, helpers.normalise_label(raw if raw != "None" else None), n)
                       for raw, n in raw_counter.most_common()], columns=["raw_label", "mapped_to", "n_points"])
    lv.to_csv(out / "label_values.csv", index=False)
    if len(df):
        plots(df, seg, out, "all", "All centerlines")
        sub_df = df[df["complete_trunks"]]
        if len(sub_df):
            plots(sub_df, seg, out, "complete_trunks", "Complete trunks only")
        else:
            print("no case has all three trunks complete - figures/complete_trunks/ not made "
                  "(see the 'Complete main trunks' table in report.md)")
        print(f"complete trunks: {len(sub_df)} of {len(df)} cases")

    codes = pd.DataFrame([{"code": c, "names in segment_names (files)": "; ".join(f"{n} ({k})" for n, k in u["names"].most_common()),
                           "used as": helpers.normalise_label(c) or "(unlabelled)", "files using it": u["files"],
                           "files not naming it": u["unnamed"], "points": u["points"]}
                          for c, u in sorted(code_use.items())])
    codes.to_csv(out / "label_codes.csv", index=False)
    write_report(out, src, cases, items, df, seg, lv, errors, metas, codes)
    print(f"wrote {out / 'report.md'} and CSVs/figures in {out}")


def write_report(out, src, cases, items, df, seg, lv, errors, metas, codes=None):
    n = len(df)
    R = ["# Centerline quality report", "",
         f"Source `{src.path}`: {len(cases)} cases found (expected {EXPECTED_CASES}), "
         f"{len(items)} read, **{n} analysed**, {len(errors)} with read errors.", "",
         f"Settings: JOIN_TOL {JOIN_TOL} mm, DEDUP_TOL {DEDUP_TOL} mm, gap > max({GAP_MIN} mm, "
         f"{GAP_FACTOR}x median spacing), numeric labels read as: **{helpers._numbering}**.", ""]
    if metas:
        R += ["## How the files were read", "",
              "Most common parse results (arrays/columns found, which one was used as label):", ""]
        R += [f"- {c} files: `{k}`" for k, c in metas.most_common(8)]
        R.append("")
    if codes is not None and len(codes):
        R += ["## Label codes", "",
              "Integer codes in the label array. Each file names only some codes in its own "
              "`segment_names`; a code a file uses without naming it gets the name other files give "
              "it (most common). Codes no file names stay `#n` - ask Kit what they are.", "",
              md_table(codes), ""]
    R += ["## Label values", "",
          "Raw labels and the segment they were mapped to (`?x` = not recognised, `#n` = number "
          "not mapped, empty = unlabelled). **Check this first** - all other numbers depend on it.", "",
          md_table(lv.head(60)), ""]
    if not n:
        R += ["No case could be analysed. See inventory.md and the errors below."]
    else:
        R += ["## Overview per case", ""]
        R.append(md_table(pd.DataFrame({c: dist_centerline_qc(df[c]) for c in (
            "total_mm", "unlabelled_mm", "unlabelled_pct", "n_polylines", "n_points",
            "n_branch_points", "n_end_points", "max_degree", "n_components", "n_tiny_components",
            "n_gaps", "n_joins", "overlap_mm", "median_spacing_mm", "max_spacing_mm",
            "extent_x", "extent_y", "extent_z", "median_radius")}).T.reset_index().rename(columns={"index": "metric"})))
        R += ["", "Units: total lengths of ~200-800 mm and extents of ~50-150 mm mean mm; "
              "much smaller values suggest cm, much larger voxels.", "",
              f"Unlabelled length over all cases: {df['unlabelled_mm'].sum():.0f} of "
              f"{df['total_mm'].sum():.0f} mm (**{100 * df['unlabelled_mm'].sum() / df['total_mm'].sum():.1f} %**); "
              f"cases with any unlabelled length: {(df['unlabelled_mm'] > 0).sum()} of {n}.", ""]
        ct = pd.DataFrame({"all cases": df["n_components"].value_counts(),
                           "complete trunks": df.loc[df["complete_trunks"], "n_components"].value_counts(),
                           "complete trunks, pieces < 10 mm ignored":
                               (df["n_components"] - df["n_tiny_components"])[df["complete_trunks"]].value_counts()})
        R += ["Connected components (separate pieces) per case - expect 2: left and right tree. In complete-trunk "
              "cases the LAD/CX trunks are one piece and the RCA trunk another, so extra pieces are side branches "
              "or fragments:", "",
              md_table(ct.fillna(0).astype(int).sort_index().rename_axis("components").reset_index()), ""]

        R += ["## Segments: presence and length (mm)", ""]
        cols = [s for s in SEGMENTS_CENTERLINE_QC if s in seg.columns] + sorted(c for c in seg.columns if c not in SEGMENTS_CENTERLINE_QC)
        tab = []
        for s in cols:
            x = seg[s][seg[s] > 0]
            tab.append({"segment": s, "cases": len(x), "% cases": round(100 * len(x) / n, 1), **{
                k: v for k, v in dist_centerline_qc(x).items() if k != "n"}})
        R += [md_table(pd.DataFrame(tab)), ""]
        has = lambda g: seg[[c for c in g if c in seg.columns]].gt(0).any(axis=1) if any(c in seg.columns for c in g) else pd.Series(False, index=seg.index)
        R += ["Whole arteries present (any of their segments):", ""]
        R += [f"- {name}: {int(has(g).sum())} of {n} ({100 * has(g).mean():.1f} %)"
              for name, g in (("LM", {"LM"}), ("LAD", LAD), ("CX", CX), ("RCA", RCA))]
        R += ["", "## Complete main trunks (not dominance-dependent)", "",
              "A trunk is complete when all its segments are present and each is joined to the one "
              "before it (directly or through unlabelled points). PDA/PLB are left out as they depend "
              "on dominance; dRCA can be small in left-dominant hearts, so RCA is also shown without it.", ""]
        rows_ = [("LM + LAD (LM, pLAD, mLAD, dLAD)", df["complete_LAD"]),
                 ("LM + CX (LM, pCx, LCx)", df["complete_CX"]),
                 ("RCA (pRCA, mRCA, dRCA)", df["complete_RCA"]),
                 ("RCA without dRCA (pRCA, mRCA)", df["complete_RCA_no_dRCA"]),
                 ("All three (LAD, CX, RCA incl. dRCA)", df["complete_LAD"] & df["complete_CX"] & df["complete_RCA"]),
                 ("All three, RCA without dRCA", df["complete_LAD"] & df["complete_CX"] & df["complete_RCA_no_dRCA"])]
        R += md_table(pd.DataFrame([{"trunk": k, "complete cases": int(v.sum()), "% of cases": round(100 * v.mean(), 1)}
                                    for k, v in rows_])).splitlines()
        rule = "incl. dRCA" if COMPLETE_RCA_NEEDS_DRCA else "RCA without dRCA"
        R += ["", f"**Complete trunks** (all three, {rule}; set by COMPLETE_RCA_NEEDS_DRCA): {int(df['complete_trunks'].sum())} of {n}. "
              "Case IDs: `complete_trunks.txt`; per trunk: `complete_LAD.txt`, `complete_CX.txt`, `complete_RCA.txt`, "
              "`complete_RCA_no_dRCA.txt`. Figures: `figures/all/` (all centerlines) and `figures/complete_trunks/`."]
        R += ["", "## Expected connections", "",
              "Among cases that have both the segment and one of its parents: `direct` = an edge joins "
              "them, `via_unlabelled` = joined through unlabelled points, `missing` = not joined "
              f"(a gap > {JOIN_TOL} mm or the segment hangs elsewhere).", ""]
        conn = []
        for c, parents in EXPECTED:
            col = f"conn_{c}"
            if col not in df:
                continue
            vc = df[col].value_counts()
            k = int(vc.drop("n/a", errors="ignore").sum())
            if k:
                conn.append({"segment": c, "parent(s)": "/".join(sorted(parents)), "cases": k,
                             **{v: int(vc.get(v, 0)) for v in ("direct", "via_unlabelled", "missing")}})
        R += [md_table(pd.DataFrame(conn)) if conn else "(no labelled segment pairs found)", ""]
        un = Counter(x for s in df["unexpected_contacts"] for x in s.split(";") if x)
        R += ["Unexpected segment contacts (pairs not in the expected list; number of cases):", ""]
        R += [f"- {k}: {v}" for k, v in un.most_common(30)] or ["- none"]
        R.append("")

        R += ["## Red flags", ""]
        fl = Counter(f for s in df["flags"] for f in s.split(";") if f)
        R += [f"Cases without any flag: {(df['flags'] == '').sum()} of {n}.", "",
              md_table(pd.DataFrame([(f, c) for f, c in fl.most_common()], columns=["flag", "cases"]))
              if fl else "none", ""]
        for f, _ in fl.most_common():
            ids = df.loc[df["flags"].str.split(";").apply(lambda l: f in l), "case"].tolist()
            R.append(f"- **{f}** ({len(ids)}): " + ", ".join(map(str, ids[:40])) + (" ..." if len(ids) > 40 else ""))
        R.append("")
        R += ["Flag meanings: `no_LM/LAD/CX/RCA` = artery missing (a missing LM can be real - separate "
              "ostia - but check); `unlabelled>20%`; `>2_components` = fragments; "
              "`left_and_right_in_one_tree` = left and right trees joined (should be separate); "
              "`impossible_contact` = e.g. LAD touching RCA; `disconnected_segment` = an expected "
              f"connection is missing; `segment<{SHORT_SEGMENT:g}mm`; `gaps_in_polyline` = jump inside "
              "one polyline; `unknown_labels` = labels not mapped (see label table); "
              "`overlapping_polylines` = > 20 % of length runs on top of another polyline.", ""]
        R += ["Figures in `figures/all/` and `figures/complete_trunks/`: `segment_lengths.png`, `segment_presence.png`, `unlabelled_pct.png`, "
              "`branch_points.png`, `total_length.png`, `components.png`.", ""]
    if errors:
        R += ["## Read / analysis errors", ""]
        err_types = Counter(re.sub(r"^[^:]*: ", "", e)[:120] for es in errors.values() for e in es)
        R += [f"- {c} x `{e}`" for e, c in err_types.most_common(15)]
        R += ["", "Cases: " + ", ".join(list(errors)[:40]) + (" ..." if len(errors) > 40 else ""), ""]
    if len(cases) != EXPECTED_CASES:
        R += [f"Note: {len(cases)} cases found but {EXPECTED_CASES} expected - check CASE_FROM / "
              "the inventory (several files per case, or extra files).", ""]
    (out / "report.md").write_text("\n".join(R), encoding="utf-8")


# ====================================================================================================
# hoe10y_qc: was CGPS_data/hoe10y_qc.py
# ====================================================================================================

DOC_HOE10Y_QC = """Quality check of the HØ_10Y dataset that Kit uploaded to dtu-gpu-7:/data/kimbr/HØ_10Y/:
spreadsheets (visual analysis + patient characteristics), BL/FU NIfTI volumes, Medis BL centerline
trees and Medis vessel-wall contours (lumen + outer wall, diseased segments only), and the
extraction log.

    python CGPS_data/thesis_final/data_chapter.py hoe10y_qc --inspect          # 1. what is there and how it is named (fast)
    python CGPS_data/thesis_final/data_chapter.py hoe10y_qc --limit 20         # 2. trial run on 20 patients
    python CGPS_data/thesis_final/data_chapter.py hoe10y_qc --workers 8        # 3. full run
    python CGPS_data/thesis_final/data_chapter.py hoe10y_qc --no-voxels        # tables/files/geometry only, no volumes read
    python CGPS_data/thesis_final/data_chapter.py hoe10y_qc --out /other/dir   # results somewhere else than OUT_DIR

Run it from the repo root (it imports data_chapter.py (centerline_qc) from the same folder). Needs numpy, pandas,
matplotlib, openpyxl, nibabel and scipy. Start with --inspect and read inventory.md: if a file kind
is not recognised (0 trees, 0 contours, IDs that do not match study_id), fix the patterns under
"file naming" below before the full run.

Checks (Kit's questions in brackets)
1. Spreadsheets: rows, duplicate study_id, BL/FU overlap, columns vs header_BL/FU.xlsx, missingness,
   implausible values, BL->FU interval, SIS recomputed from the segment reads, clean baseline count.
2. Coverage per patient: spreadsheet vs NIfTI (BL, FU) vs Medis tree vs Medis contours, and the
   extraction-log lines of the patients whose files are missing ("why is a file missing").
3. Volumes: header (shape, spacing, orientation, scaling), HU range, contrast, read errors.
4. Medis trees: topology from data_chapter.analyse_case [unlabelled length, connections,
   components, impossible contacts], kinks, coordinate convention, fraction inside the volume
   [fit inside the volume], HU along the centerline, HU 3 mm off the centerline, longest dark run
   [overlay with the volume, identify errors].
5. Medis contours per segment: rings closed/planar/perpendicular to and centred on the segment
   centerline, lumen inside outer wall, areas, ring spacing; HU in lumen core, wall and 1 mm outside
   [overlay]; distance and label agreement with the tree [does it connect]; derived Medis
   quantification (MLA, diameter stenosis, plaque burden, plaque volume, calcified wall fraction).
6. Visual analysis vs Medis: visual grade x contours present [diseased visually but no contours,
   contours but visually normal], visual grade vs Medis stenosis/plaque burden, visual plaque type
   vs calcified wall fraction, *_medis_finished/*_medis_egnet vs contours.

Outputs (OUT_DIR = /home/s254124/thesis/data_exploration/results/hoe10y_qc, or --out):
- inventory.md     folder layout, file kinds, example of every file kind (header/arrays), log head.
- report.md        all checks as aggregate tables. No study_id and no row-level values, but it still
                   describes clinical data: check it against the data agreement before copying it
                   off the DTU machine.
- figures/         aggregate distributions.
- cases/           STAYS ON THE DTU MACHINE: per-patient/per-segment CSVs with study_id, ID lists per
                   problem (cases/lists/*.txt), overlay images (cases/overlays/*.png).

Coordinates: Medis exports world coordinates in mm; NIfTI maps voxels to RAS mm. The convention
(points are RAS, LPS = DICOM, z flipped, or voxel indices) is calibrated on the first CALIB_N
patients by which one puts the centerline on bright (contrast-filled) voxels, then used for all;
per patient the best convention is also stored, so a patient that disagrees is flagged.
"""


OUT_DIR_HOE10Y_QC = "/home/s254124/thesis/data_exploration/results/hoe10y_qc"


HEADER_DIR = Path(__file__).resolve().parents[1]


ID_COL = "study_id"


TREE_EXT = (".vtk", ".vtp")


LOG_EXT = (".log", ".txt", ".csv")


# ---- thresholds ----
CONVENTIONS = ("ras", "lps", "ras_negz", "lps_negz", "voxel")


CONVENTION = "auto"


CALIB_N = 20


DARK_HU = 150


OFF_MM = 3.0


PERI_MM = 1.0


CALC_HU = 350


KINK_DEG = 60


REF_RINGS = 3


FIG_RANDOM = 10


FIG_WORST = 10


PLAUSIBLE = {"scan_age": (18, 110), "clin_bmi": (12, 70), "clin_bp_sys_mean": (60, 260),
             "clin_bp_dia_mean": (30, 150), "hr_during_scan": (30, 150), "creatinine": (20, 1500),
             "egfr": (3, 200), "hba1c": (15, 200), "tot_cholesterol": (1, 20), "hdl": (0.1, 6),
             "ldl": (0.1, 15), "triglyceride": (0.1, 50), "ct_cacs_sum": (0, 10000)}


NAME_RANGES = {"height": (120, 220), "weight": (30, 250)}


SEGMENTS_HOE10Y_QC = ("lm", "plad", "mlad", "dlad", "d1", "d2", "im", "pcx", "om1", "mcx", "om2", "dcx",
            "prca", "mrca", "drca", "pda", "pla")


PLAQUE_CODES = {"calcified": 1, "mostly_calcified": 2, "mostly_noncalcified": 3, "noncalcified": 4}


TERR = {k.lower(): v for k, v in TERRITORY.items()}


def label_text(s):
    return s.astype(str).str.strip().str.lower().str.replace(r"[\s-]+", "_", regex=True)


def num_hoe10y_qc(s):
    if not pd.api.types.is_numeric_dtype(s):
        s = s.astype(str).str.strip().str.replace(",", ".", regex=False)
    return pd.to_numeric(s, errors="coerce")


def dist_hoe10y_qc(x, nd=1):
    x = pd.Series(x, dtype=float).dropna()
    if x.empty:
        return {"n": 0}
    q = x.quantile([0, .05, .25, .5, .75, .95, 1]).round(nd).tolist()
    return {"n": len(x), "mean": round(float(x.mean()), nd), "min": q[0], "p5": q[1], "q1": q[2],
            "median": q[3], "q3": q[4], "p95": q[5], "max": q[6]}


def dist_table(df, cols, nd=1):
    return pd.DataFrame({c: dist_hoe10y_qc(df[c], nd) for c in cols if c in df}).T.reset_index(names="metric")


def nanmedian(x):
    x = np.asarray(x, float)
    return float(np.median(x[np.isfinite(x)])) if np.isfinite(x).any() else np.nan


def pct_hoe10y_qc(k, n):
    return f"{k} ({100 * k / n:.1f}%)" if n else f"{k}"


def md(df, index=False):
    if df is None or len(df) == 0:
        return "_(none)_"
    d = df.reset_index() if index else df
    return md_table(d)


# ============================================================ discovery
def discover(root):
    root = Path(root)
    files = [p for p in root.rglob("*") if p.is_file() and not p.name.startswith((".", "._"))]
    medis = root / helpers.MEDIS_DIR
    niftis, trees, contours, logs, other = [], [], defaultdict(dict), [], []
    for p in files:
        rel = p.relative_to(root)
        n = p.name.lower()
        if n.endswith((".nii", ".nii.gz")):
            niftis.append({"visit": helpers.visit_from_path(rel), "id": helpers.id_from_name(p.name), "path": p})
        elif medis in p.parents and (m := helpers.CONTOUR_RE.match(p.name)):
            contours[(m["visit"].upper(), helpers.norm_id(m["id"]), helpers.seg_key(m["seg"]))][m["kind"].lower()] = p
        elif medis in p.parents and n.endswith(TREE_EXT):
            v = helpers.visit_from_path(rel)
            trees.append({"visit": "BL" if v == "?" else v, "id": helpers.id_from_name(p.name), "path": p})
        elif (n.endswith(".log") or ("log" in n and n.endswith(LOG_EXT))) and p.stat().st_size < 500e6:
            logs.append(p)
        else:
            other.append(p)
    return {"files": files, "niftis": niftis, "trees": trees, "contours": dict(contours),
            "logs": logs, "other": other}


def masked(rel):
    return re.sub(r"\d+", "#", str(rel))


def inventory_hoe10y_qc(root, found, sheets):
    root = Path(root)
    out = [f"# Inventory of {root}", ""]
    by_dir = Counter((str(p.relative_to(root).parent), "".join(p.suffixes[-2:]).lower()) for p in found["files"])
    out += ["## Files per folder and extension", "",
            md(pd.DataFrame([(d, e, n) for (d, e), n in sorted(by_dir.items())], columns=["folder", "ext", "files"])), ""]
    pats = Counter(masked(p.relative_to(root)) for p in found["files"])
    out += ["## Name patterns (digits masked as #)", "",
            md(pd.DataFrame(pats.most_common(60), columns=["pattern", "files"])), ""]
    out += ["## Recognised", "",
            f"- NIfTI: {len(found['niftis'])} (visits {dict(Counter(x['visit'] for x in found['niftis']))}, "
            f"no ID: {sum(x['id'] is None for x in found['niftis'])})",
            f"- Medis trees: {len(found['trees'])}",
            f"- Medis contour segments: {len(found['contours'])} "
            f"(file kinds {dict(Counter(k for v in found['contours'].values() for k in v))})",
            f"- logs: {[str(p.relative_to(root)) for p in found['logs']]}",
            f"- other files: {len(found['other'])} (extensions {dict(Counter(''.join(p.suffixes[-2:]).lower() for p in found['other']).most_common(10))})",
            ""]
    out += ["## Examples", ""]
    examples = []
    if found["trees"]:
        examples.append(("tree", found["trees"][0]["path"]))
    for kind in ("centerline", "lumen", "outer"):
        p = next((v[kind] for v in found["contours"].values() if kind in v), None)
        if p:
            examples.append((f"contour {kind}", p))
    for label, p in examples:
        out.append(f"### {label}: `{masked(p.relative_to(root))}` ({p.stat().st_size:,} bytes)")
        try:
            v = helpers.read_vtk_legacy(p.read_bytes())
            arr = lambda d: {k: list(np.shape(a)) for k, a in d.items()}
            out.append(f"- header {v['header']}; keywords {v['keywords']}")
            out.append(f"- points {v['points'].shape}, extent min {np.round(v['points'].min(0), 1).tolist()} "
                       f"max {np.round(v['points'].max(0), 1).tolist()}")
            out.append(f"- cells {{type: (n cells, median points per cell)}}: "
                       f"{ {t: (len(c), int(np.median([len(x) for x in c])) if c else 0) for t, c in v['cells'].items()} }")
            out.append(f"- point arrays {arr(v['point_data'])}; cell arrays {arr(v['cell_data'])}; "
                       f"field data {[(k, (list(a)[:20] if np.asarray(a).dtype == object else list(np.shape(a)))) for k, a in v['field_data'].items()]}")
        except Exception as ex:  # noqa: BLE001
            out.append(f"- **could not parse**: {type(ex).__name__}: {ex}")
        out.append("")
    if found["niftis"]:
        try:
            import nibabel as nib
            p = found["niftis"][0]["path"]
            img = nib.load(str(p))
            out += [f"### NIfTI `{masked(p.relative_to(root))}`",
                    f"- shape {img.shape}, zooms {tuple(round(float(z), 3) for z in img.header.get_zooms())}, "
                    f"dtype {img.get_data_dtype()}, axcodes {nib.aff2axcodes(img.affine)}, "
                    f"slope/inter {img.header.get_slope_inter()}, qform/sform code "
                    f"{int(img.header['qform_code'])}/{int(img.header['sform_code'])}",
                    "```", np.array2string(img.affine, precision=3), "```", ""]
        except Exception as ex:  # noqa: BLE001
            out.append(f"NIfTI header not read: {ex}")
    for p in found["logs"]:
        lines = p.read_text(errors="replace").splitlines()
        out += [f"### log `{p.relative_to(root)}` ({len(lines):,} lines, digits masked)", "```",
                *[masked(ln)[:200] for ln in lines[:25]], "```", ""]
    for v, df in sheets.items():
        out += [f"### {v} spreadsheet: {df.shape[0]} rows x {df.shape[1]} columns",
                f"`{', '.join(map(str, df.columns[:400]))}`", ""]
    return "\n".join(out)


def sheet_checks(sheets):
    rep, lists = [], {}
    ids = {}
    for v, df in sheets.items():
        if ID_COL not in df:
            rep.append(f"**{v}: no `{ID_COL}` column** - columns start {list(df.columns[:10])}")
            continue
        sid = df[ID_COL].map(helpers.norm_id)
        ids[v] = set(sid.dropna())
        dup = sid[sid.duplicated(keep=False) & sid.notna()]
        lists[f"sheet_{v}_duplicate_id"] = sorted(set(dup))
        rep += [f"### {v}", "",
                f"- {len(df)} rows, {sid.nunique()} unique study_id, {sid.isna().sum()} rows without ID, "
                f"{dup.nunique()} IDs on more than one row"]
        hdr = HEADER_DIR / f"header_{v}.xlsx"
        if hdr.exists():
            expected = [str(c).strip() for c in pd.read_excel(hdr, nrows=0).columns]
            new, gone = sorted(set(df.columns) - set(expected)), sorted(set(expected) - set(df.columns))
            rep.append(f"- columns: {df.shape[1]} (header_{v}.xlsx: {len(expected)}); "
                       f"new: {len(new)} `{', '.join(new[:60])}`; missing: {len(gone)} `{', '.join(gone[:60])}`")
        miss = df.isna().mean().mul(100).round(1)
        rep.append(f"- columns fully empty: {(miss == 100).sum()}; > 50% empty: {(miss > 50).sum()}")
        rows = []
        for c, (lo, hi) in {**PLAUSIBLE, **{c: r for c in df.columns for k, r in NAME_RANGES.items()
                                             if k in c.lower()}}.items():
            if c in df:
                x = num_hoe10y_qc(df[c])
                rows.append({"column": c, "n": int(x.notna().sum()), "range": f"{lo}-{hi}",
                             "below": int((x < lo).sum()), "above": int((x > hi).sum()),
                             "text (not numeric)": int((df[c].notna() & x.isna()).sum())})
                lists[f"sheet_{v}_implausible_{c}"] = sorted(set(sid[(x < lo) | (x > hi)].dropna()))
        rep += ["", "Implausible values:", "", md(pd.DataFrame(rows)), ""]
        # segment reads
        g = pd.DataFrame({s: df[f"ct_cag_{s}_stenosis"].map(helpers.grade_of) for s in SEGMENTS_HOE10Y_QC
                          if f"ct_cag_{s}_stenosis" in df})
        if len(g.columns):
            vc = g.apply(lambda c: c.value_counts()).fillna(0).astype(int).T
            rep += ["Segment stenosis reads (segments x grade):", "", md(vc, index=True), ""]
            code = g.apply(lambda c: c.map({k: i for i, k in enumerate(helpers.GRADES)}))
            any_read = g.isin(helpers.GRADES).any(axis=1)
            sis = (code >= 1).sum(axis=1).where(any_read)
            if "ct_cag_sis" in df:
                s0 = num_hoe10y_qc(df["ct_cag_sis"])
                both = sis.notna() & s0.notna()
                agree = (sis[both] == s0[both])
                rep.append(f"- SIS recomputed (segments with >= minimal) equals `ct_cag_sis`: "
                           f"{pct_hoe10y_qc(int(agree.sum()), int(both.sum()))}")
                lists[f"sheet_{v}_sis_mismatch"] = sorted(set(sid[both & (sis != s0)].dropna()))
                no_read = ~any_read & s0.notna()
                rep.append(f"- rows with SIS but no segment read: {int(no_read.sum())} "
                           f"(of which SIS = 0: {int((no_read & (s0 == 0)).sum())})")
            if "ct_cag_sss" in df:
                s0 = num_hoe10y_qc(df["ct_cag_sss"])
                both = code.sum(axis=1).where(any_read).notna() & s0.notna()
                rep.append(f"- Spearman(sum of segment grades, `ct_cag_sss`) = "
                           f"{code.sum(axis=1)[both].corr(s0[both], method='spearman'):.3f}")
            if v == "BL" and {"ct_cag_sis", "ct_cag_sss"} <= set(df):
                clean = (num_hoe10y_qc(df["ct_cag_sis"]) == 0) & (num_hoe10y_qc(df["ct_cag_sss"]) == 0)
                rep.append(f"- clean baseline (SIS = SSS = 0): {int(clean.sum())} of {len(df)} "
                           f"(with a segment read: {int((clean & any_read).sum())})")
            rep.append("")
    if {"BL", "FU"} <= set(ids):
        rep.append(f"- BL and FU: {len(ids['BL'] & ids['FU'])} in both, {len(ids['BL'] - ids['FU'])} BL only, "
                   f"{len(ids['FU'] - ids['BL'])} FU only")
        b, f = sheets["BL"], sheets["FU"]
        if "scandate" in b and "scandate" in f:
            d = pd.merge(b[[ID_COL, "scandate"]].assign(k=b[ID_COL].map(helpers.norm_id)),
                         f[[ID_COL, "scandate"]].assign(k=f[ID_COL].map(helpers.norm_id)), on="k")
            yrs = (pd.to_datetime(d["scandate_y"], errors="coerce") -
                   pd.to_datetime(d["scandate_x"], errors="coerce")).dt.days / 365.25
            rep.append(f"- BL->FU interval (years): {dist_hoe10y_qc(yrs)}; FU before BL: {int((yrs < 0).sum())}")
            lists["sheet_FU_before_BL"] = sorted(set(d["k"][yrs < 0]))
    return "\n".join(rep), lists, ids


# ============================================================ geometry helpers
def to_voxel(pts, inv, conv):
    p = np.asarray(pts, float).copy()
    if conv == "voxel":
        return p
    if conv.startswith("lps"):
        p[:, :2] *= -1
    if conv.endswith("negz"):
        p[:, 2] *= -1
    return p @ inv[:3, :3].T + inv[:3, 3]


def sample(vol, ijk):
    from scipy.ndimage import map_coordinates
    if vol is None or len(ijk) == 0:
        return np.full(len(ijk), np.nan)
    return map_coordinates(vol, np.asarray(ijk).T, order=1, mode="constant", cval=np.nan)


def inside(vol_shape, ijk):
    s = np.asarray(vol_shape[:3]) - 1
    return np.all((ijk >= 0) & (ijk <= s), axis=1)


def tangents(pts):
    t = np.gradient(pts, axis=0) if len(pts) > 1 else np.array([[0, 0, 1.0]])
    n = np.linalg.norm(t, axis=1, keepdims=True)
    return t / np.where(n > 0, n, 1)


def perp_offsets(pts, mm):
    """Four points mm away from each centerline point, perpendicular to the local tangent."""
    t = tangents(pts)
    a = np.where(np.abs(t[:, [0]]) < 0.9, [[1, 0, 0]], [[0, 1, 0]])
    u = np.cross(t, a); u /= np.linalg.norm(u, axis=1, keepdims=True)
    v = np.cross(t, u)
    return [pts + s * mm * d for d in (u, v) for s in (1, -1)]


def arclen(pts):
    return np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])


def kinks(pts, step=1.0):
    """Turns > KINK_DEG between consecutive 1 mm steps (and > 150 deg: back-and-forth)."""
    s = arclen(pts)
    if s[-1] < 3 * step:
        return 0, 0
    q = np.stack([np.interp(np.arange(0, s[-1], step), s, pts[:, k]) for k in range(3)], 1)
    d = np.diff(q, axis=0)
    d /= np.maximum(np.linalg.norm(d, axis=1, keepdims=True), 1e-9)
    ang = np.degrees(np.arccos(np.clip((d[1:] * d[:-1]).sum(1), -1, 1)))
    return int((ang > KINK_DEG).sum()), int((ang > 150).sum())


def longest_run(mask, s):
    best = cur = 0.0
    for i in range(1, len(mask)):
        cur = cur + (s[i] - s[i - 1]) if mask[i] and mask[i - 1] else 0.0
        best = max(best, cur)
    return best


# ============================================================ per-patient worker
_W = {}


def init_worker(numbering, code_names, conv, out):
    helpers._numbering = numbering
    helpers._code_names.update(code_names)
    _W["conv"], _W["out"] = conv, out


def load_volume(path, voxels=True):
    import nibabel as nib
    img = nib.load(str(path))
    h = img.header
    info = {"shape": "x".join(map(str, img.shape)), "ndim": len(img.shape),
            "dx": float(h.get_zooms()[0]), "dy": float(h.get_zooms()[1]), "dz": float(h.get_zooms()[2]),
            "dtype": str(img.get_data_dtype()), "axcodes": "".join(nib.aff2axcodes(img.affine)),
            "qform_code": int(h["qform_code"]), "sform_code": int(h["sform_code"]),
            "slope": h.get_slope_inter()[0], "inter": h.get_slope_inter()[1],
            "affine_det": float(np.linalg.det(img.affine[:3, :3])), "size_mb": round(Path(path).stat().st_size / 1e6, 1)}
    info["fov_x_mm"] = img.shape[0] * info["dx"]
    info["fov_z_mm"] = img.shape[2] * info["dz"]
    vol = None
    if voxels:
        vol = img.get_fdata(dtype=np.float32)
        if vol.ndim > 3:
            vol = vol[..., 0]
        sub = vol[::2, ::2, ::2]
        q = np.nanpercentile(sub, [0.1, 1, 50, 99, 99.9])
        info.update({"hu_min": float(np.nanmin(sub)), "hu_p0.1": q[0], "hu_p1": q[1], "hu_p50": q[2],
                     "hu_p99": q[3], "hu_p99.9": q[4], "hu_max": float(np.nanmax(sub)),
                     "frac_at_min": float((sub == np.nanmin(sub)).mean()),
                     "n_nan": int(np.isnan(sub).sum())})
    return vol, img.affine, info


def volume_flags(i):
    f = []
    if i["ndim"] != 3: f.append("not_3d")
    if max(i["dx"], i["dy"]) > 1.0: f.append("xy_spacing>1mm")
    if i["dz"] > 3.0: f.append("z_spacing>3mm")
    if int(i["shape"].split("x")[2]) < 40: f.append("few_slices")
    if abs(i["affine_det"]) < 1e-6: f.append("degenerate_affine")
    if "hu_min" in i:
        if i["hu_min"] >= 0: f.append("min>=0(HU_offset?)")
        if i["hu_p1"] > -500: f.append("p1>-500(no_air?)")
        if i["hu_p99.9"] < 300: f.append("p99.9<300(no_contrast?)")
        if i["hu_max"] > 10000: f.append("max>10000")
        if i["n_nan"]: f.append("nan_voxels")
    return f


def calibrate(task):
    """Per convention: fraction of Medis points inside the volume and their median HU."""
    try:
        pts = []
        if task.get("tree"):
            pts += [p for p, _ in helpers.tree_points(task["tree"])]
        for files in task["contours"].values():
            if "centerline" in files:
                pts.append(helpers.read_vtk_legacy(files["centerline"].read_bytes())["points"])
        if not pts or not task.get("nifti"):
            return None
        P = np.concatenate(pts)
        vol, aff, _ = load_volume(task["nifti"])
        inv = np.linalg.inv(aff)
        out = {}
        for conv in CONVENTIONS:
            out[conv] = conv_score(vol, inv, P, conv)
        return out
    except Exception as ex:  # noqa: BLE001 - shown by main() if no patient calibrates
        return {"error": f"{task['visit']} {task['id']}: {type(ex).__name__}: {ex}"[:400],
                "trace": traceback.format_exc()[-1500:]}


def conv_score(vol, inv, P, conv):
    """(fraction inside the volume, fraction on bright voxels >= DARK_HU, median HU inside)."""
    ijk = to_voxel(P, inv, conv)
    ins = inside(vol.shape, ijk)
    hu = sample(vol, ijk[ins])
    return (float(ins.mean()), float((hu >= DARK_HU).sum() / len(P)) if len(P) else 0.0,
            float(np.nanmedian(hu)) if ins.any() else np.nan)


def best_conv(scores):
    return max(scores, key=lambda c: (scores[c][1], scores[c][0]))


def process(task):
    """One patient-visit: volume stats, tree HU/geometry, contour rings. Never raises."""
    pid, visit = task["id"], task["visit"]
    res = {"id": pid, "visit": visit, "volume": None, "tree": None, "segments": [], "rings": [], "errors": []}
    vol = inv = None
    try:
        if task.get("nifti"):
            vol, aff, info = load_volume(task["nifti"], task["voxels"])
            inv = np.linalg.inv(aff)
            info["flags"] = ";".join(volume_flags(info))
            res["volume"] = {"id": pid, "visit": visit, "file": task["nifti"].name, **info}
    except Exception as ex:  # noqa: BLE001
        res["errors"].append(f"volume: {type(ex).__name__}: {ex}"[:300])
    conv = _W.get("conv", "ras")

    tree, tree_P, tree_L = None, None, None
    if task.get("tree"):
        try:
            tree = helpers.tree_points(task["tree"])
            tree_P = np.concatenate([p for p, _ in tree])
            tree_L = [l for _, ls in tree for l in ls]
            r = {"id": pid, "visit": visit}
            k = [kinks(p) for p, _ in tree]
            r["n_kinks"], r["n_reversals"] = sum(a for a, _ in k), sum(b for _, b in k)
            if vol is not None:
                scores = {c: conv_score(vol, inv, tree_P, c) for c in CONVENTIONS}
                r["best_convention"] = best_conv(scores)
                r["inside_frac"] = round(scores[conv][0], 4)
                hu_all, off_all, dark_run, per_lab = [], [], 0.0, defaultdict(list)
                for pts, labs in tree:
                    hu = sample(vol, to_voxel(pts, inv, conv))
                    off = np.nanmedian(np.stack([sample(vol, to_voxel(q, inv, conv)) for q in perp_offsets(pts, OFF_MM)]), 0)
                    hu_all.append(hu); off_all.append(off)
                    dark_run = max(dark_run, longest_run(~(hu >= DARK_HU), arclen(pts)))
                    for h, l in zip(hu, labs):
                        per_lab[TERR.get(l, "unlabelled" if l is None else "other")].append(h)
                hu, off = np.concatenate(hu_all), np.concatenate(off_all)
                r.update({"hu_median": np.nanmedian(hu), "hu_p10": np.nanpercentile(hu, 10) if np.isfinite(hu).any() else np.nan,
                          "dark_frac": float(np.mean(~(hu >= DARK_HU))), "longest_dark_mm": round(dark_run, 1),
                          "off3mm_hu_median": np.nanmedian(off), "center_minus_off3mm": np.nanmedian(hu - off)})
                for t in ("LM", "LAD", "CX", "RCA", "unlabelled"):
                    r[f"hu_{t}"] = np.nanmedian(per_lab[t]) if per_lab[t] else np.nan
                if task.get("figs"):
                    fig_tree(task, vol, inv, conv, tree)
            res["tree"] = r
        except Exception as ex:  # noqa: BLE001
            res["errors"].append(f"tree: {type(ex).__name__}: {ex}"[:300])

    for seg, files in task["contours"].items():
        try:
            s, rings = contour_segment(pid, visit, seg, files, vol, inv, conv, tree_P, tree_L, task.get("figs"))
            res["segments"].append(s)
            res["rings"] += rings
        except Exception as ex:  # noqa: BLE001
            res["errors"].append(f"contour {seg}: {type(ex).__name__}: {ex}"[:300])
            res["segments"].append({"id": pid, "visit": visit, "segment": seg, "error": str(ex)[:200],
                                    "files": ",".join(sorted(files))})
    return res


def contour_segment(pid, visit, seg, files, vol, inv, conv, tree_P, tree_L, figs=False):
    s = {"id": pid, "visit": visit, "segment": seg, "files": ",".join(sorted(files))}
    cl = helpers.read_vtk_legacy(files["centerline"].read_bytes())["points"] if "centerline" in files else None
    if cl is not None:
        s["cl_points"], s["cl_length_mm"] = len(cl), round(float(arclen(cl)[-1]), 2)
        s["cl_n_kinks"] = kinks(cl)[0]
        if tree_P is not None:
            d, j = helpers.nearest(cl, tree_P)
            d, j = np.ravel(d), np.ravel(j)
            s["cl_to_tree_median_mm"], s["cl_to_tree_max_mm"] = float(np.median(d)), float(d.max())
            labs = [tree_L[k] for k in j]
            s["tree_label_same_segment"] = float(np.mean([l == seg for l in labs]))
            s["tree_label_same_artery"] = float(np.mean([TERR.get(l) == TERR.get(seg) and l is not None for l in labs]))
            s["tree_label_unlabelled"] = float(np.mean([l is None for l in labs]))
            s["tree_label_mode"] = Counter(labs).most_common(1)[0][0]
        if vol is not None:
            ijk = to_voxel(cl, inv, conv)
            s["cl_inside_frac"] = float(inside(vol.shape, ijk).mean())
            hu = sample(vol, ijk)
            s["cl_hu_median"] = float(np.nanmedian(hu)) if np.isfinite(hu).any() else np.nan
    rings = {}
    for kind in ("lumen", "outer"):
        if kind in files:
            rr, how = helpers.read_rings(files[kind], cl)
            rings[kind] = [helpers.ring_geom(r) | {"pts": r} for r in rr if len(r) >= 3]
            s[f"n_{kind}_rings"], s[f"{kind}_ring_source"] = len(rings[kind]), how
    lum, out = rings.get("lumen", []), rings.get("outer", [])
    if cl is not None:
        s["rings_per_cl_point"] = round(len(lum) / len(cl), 3) if lum else np.nan
    ring_rows = []
    if lum:
        oc = np.array([o["c"] for o in out]) if out else None
        s_cl = arclen(cl) if cl is not None else None
        for i, L in enumerate(lum):
            row = {"id": pid, "segment": seg, "ring": i, "lumen_area": L["area"],
                   "lumen_eq_diam": 2 * np.sqrt(L["area"] / np.pi), "lumen_planarity": L["planarity"],
                   "lumen_open_gap": L["open_gap"], "lumen_n_pts": len(L["pts"])}
            if cl is not None:
                d, j = helpers.nearest(L["c"][None], cl)
                j = int(np.ravel(j)[0])
                row["centroid_to_cl_mm"] = float(np.ravel(d)[0])
                row["pos_mm"] = float(s_cl[j])
                row["cos_normal_tangent"] = float(abs(np.dot(L["normal"], tangents(cl)[j])))
            if oc is not None:
                d, k = helpers.nearest(L["c"][None], oc)
                O = out[int(np.ravel(k)[0])]
                row["lumen_to_outer_centroid_mm"] = float(np.ravel(d)[0])
                row["outer_area"] = O["area"]
                row["plaque_burden"] = 100 * (1 - L["area"] / O["area"]) if O["area"] > 0 else np.nan
                from matplotlib.path import Path as MPath
                luv = (L["pts"] - O["c"]) @ O["basis"][:2].T
                row["lumen_inside_outer_frac"] = float(MPath(O["uv"]).contains_points(luv).mean()) if len(O["uv"]) >= 3 else np.nan
                if vol is not None:
                    core = L["c"] + 0.5 * (L["pts"] - L["c"])
                    _, m = helpers.nearest(O["pts"], L["pts"])
                    wall = 0.5 * (O["pts"] + L["pts"][np.ravel(m)])
                    dirs = O["pts"] - O["c"]
                    peri = O["pts"] + PERI_MM * dirs / np.maximum(np.linalg.norm(dirs, axis=1, keepdims=True), 1e-6)
                    hc, hw, hp = (sample(vol, to_voxel(x, inv, conv)) for x in (core, wall, peri))
                    row.update({"hu_lumen_core": np.nanmedian(hc), "hu_wall": np.nanmedian(hw), "hu_peri": np.nanmedian(hp),
                                "wall_calc_frac": float(np.mean(hw > CALC_HU)) if np.isfinite(hw).any() else np.nan})
            ring_rows.append(row)
    R = pd.DataFrame(ring_rows)
    if len(R):
        if "pos_mm" in R:
            R = R.sort_values("pos_mm")
            sp = np.diff(R["pos_mm"].to_numpy())
            s["ring_spacing_median_mm"] = float(np.median(sp)) if len(sp) else np.nan
            s["ring_spacing_max_mm"] = float(sp.max()) if len(sp) else np.nan
        a = R["lumen_area"].to_numpy()
        ref = max(a[:REF_RINGS].mean(), a[-REF_RINGS:].mean())
        s.update({"mla_mm2": a.min(), "max_lumen_area_mm2": a.max(), "ref_area_mm2": ref,
                  "medis_area_stenosis_pct": 100 * (1 - a.min() / ref) if ref > 0 else np.nan,
                  "medis_diam_stenosis_pct": 100 * (1 - np.sqrt(a.min() / ref)) if ref > 0 else np.nan,
                  "min_lumen_eq_diam": R["lumen_eq_diam"].min(), "max_lumen_eq_diam": R["lumen_eq_diam"].max(),
                  "max_planarity": R["lumen_planarity"].max(), "n_open_rings": int((R["lumen_open_gap"] > 3).sum())})
        for c, agg in (("centroid_to_cl_mm", "median"), ("centroid_to_cl_mm", "max"), ("cos_normal_tangent", "min"),
                       ("cos_normal_tangent", "median"), ("lumen_inside_outer_frac", "min"), ("plaque_burden", "max"),
                       ("plaque_burden", "median"), ("lumen_to_outer_centroid_mm", "max"), ("hu_lumen_core", "median"),
                       ("hu_wall", "median"), ("hu_peri", "median"), ("wall_calc_frac", "mean")):
            if c in R:
                s[f"{c}_{agg}"] = float(getattr(R[c], agg)())
        if "outer_area" in R:
            s["n_rings_lumen>outer"] = int((R["lumen_area"] > R["outer_area"]).sum())
            step = s.get("ring_spacing_median_mm", np.nan)
            s["plaque_volume_mm3"] = float(((R["outer_area"] - R["lumen_area"]).clip(lower=0) * step).sum()) if np.isfinite(step) else np.nan
        if "hu_lumen_core" in R:
            s["lumen_minus_peri_hu"] = float((R["hu_lumen_core"] - R["hu_peri"]).median())
        if figs and vol is not None and out:
            fig_ring(pid, seg, lum, out, R, vol, inv, conv)
    s["flags"] = ";".join(segment_flags(s))
    return s, R.to_dict("records")


def segment_flags(s):
    f = []
    g = lambda k: s.get(k, np.nan)
    if not {"centerline", "lumen", "outer"} <= set(s["files"].split(",")): f.append("incomplete_file_set")
    if g("cl_to_tree_median_mm") > 1: f.append("cl_off_tree>1mm")
    if g("tree_label_same_artery") < 0.5: f.append("tree_label_other_artery")
    if g("cl_inside_frac") < 1: f.append("cl_outside_volume")
    if g("cl_hu_median") < DARK_HU: f.append("cl_dark")
    if g("centroid_to_cl_mm_max") > 2: f.append("ring_off_centerline>2mm")
    if g("cos_normal_tangent_min") < 0.7: f.append("ring_tilted>45deg")
    if g("lumen_inside_outer_frac_min") < 0.9: f.append("lumen_outside_outer")
    if g("n_rings_lumen>outer") > 0: f.append("lumen_area>outer")
    if g("min_lumen_eq_diam") < 0.5 or g("max_lumen_eq_diam") > 7: f.append("lumen_diam_odd")
    if g("n_open_rings") > 0: f.append("open_rings")
    if g("max_planarity") > 0.2: f.append("non_planar_ring")
    if g("ring_spacing_max_mm") > 3: f.append("ring_gap>3mm")
    if g("lumen_minus_peri_hu") < 100: f.append("low_lumen_contrast(misregistered?)")
    if g("n_lumen_rings") != g("n_outer_rings") and "outer" in s["files"]: f.append("lumen_outer_ring_count_differ")
    return f


# ============================================================ overlay figures (stay on server)
def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def fig_tree(task, vol, inv, conv, tree):
    plt = _plt()
    out = Path(task["out"]) / "cases" / "overlays"
    out.mkdir(parents=True, exist_ok=True)
    pts = np.concatenate([to_voxel(p, inv, conv) for p, _ in tree])
    labs = [TERR.get(l, "none" if l is None else "other") for _, ls in tree for l in ls]
    colors = {"LM": "#6b6b6b", "LAD": "#2a6fdb", "CX": "#d9822b", "RCA": "#1f9e74", "other": "#8e44ad",
              "none": "#c0392b"}
    names = {"none": "unlabelled", "other": "side branch / unnamed code"}
    lo, hi = np.floor(pts.min(0)).astype(int), np.ceil(pts.max(0)).astype(int)
    lo, hi = np.maximum(lo - 10, 0), np.minimum(hi + 10, np.array(vol.shape) - 1)
    fig, ax = plt.subplots(1, 2, figsize=(12, 6))
    for a, (axis, (u, v)) in zip(ax, ((2, (0, 1)), (1, (0, 2)))):
        sl = [slice(None)] * 3
        sl[axis] = slice(lo[axis], hi[axis] + 1)
        mip = np.clip(vol[tuple(sl)].max(axis), -200, 800)
        a.imshow(mip.T, cmap="gray", origin="lower")
        for t, c in colors.items():
            m = np.array([l == t for l in labs])
            if m.any():
                a.scatter(pts[m, u], pts[m, v], s=1, c=c, label=names.get(t, t))
        a.set_title(f"MIP over axis {axis}")
        a.axis("off")
    ax[0].legend(markerscale=6, loc="upper right", fontsize=8)
    fig.suptitle(f"{task['visit']} {task['id']} tree ({conv})")
    fig.tight_layout()
    fig.savefig(out / f"{task['visit']}_{task['id']}_tree.png", dpi=110)
    plt.close(fig)


def fig_ring(pid, seg, lum, out_rings, R, vol, inv, conv):
    plt = _plt()
    out = Path(_W.get("out", ".")) / "cases" / "overlays"
    out.mkdir(parents=True, exist_ok=True)
    i = int(R.loc[R["lumen_area"].idxmin(), "ring"])
    L = lum[i]
    _, k = helpers.nearest(L["c"][None], np.array([o["c"] for o in out_rings]))
    O = out_rings[int(np.ravel(k)[0])]
    half, n = 8.0, 161
    g = np.linspace(-half, half, n)
    U, V = np.meshgrid(g, g)
    plane = O["c"] + U.ravel()[:, None] * O["basis"][0] + V.ravel()[:, None] * O["basis"][1]
    img = sample(vol, to_voxel(plane, inv, conv)).reshape(n, n)
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.imshow(np.clip(img, -200, 800), cmap="gray", origin="lower", extent=(-half, half, -half, half))
    for ring, c, name in ((L, "#e74c3c", "lumen"), (O, "#f1c40f", "outer")):
        uv = (ring["pts"] - O["c"]) @ O["basis"][:2].T
        uv = np.vstack([uv, uv[:1]])
        ax.plot(uv[:, 0], uv[:, 1], c=c, lw=1.5, label=name)
    ax.legend(fontsize=8)
    ax.set_title(f"BL {pid} {seg}: MLA ring {i}, mm")
    fig.tight_layout()
    fig.savefig(out / f"BL_{pid}_{seg}_mla.png", dpi=110)
    plt.close(fig)


def tree_topology(trees):
    parsed, errors, raw = helpers.read_label_codes((t["id"], t["path"]) for t in trees)
    rows, seg_rows = [], []
    for pid, polys in parsed.items():
        try:
            m, seg = analyse_case(polys)
        except Exception as ex:  # noqa: BLE001
            errors[pid] = f"analysis: {type(ex).__name__}: {ex}"[:300]
            continue
        rows.append({"id": pid, **m, "flags": ";".join(flags_for(m, seg))})
        seg_rows += [{"id": pid, "segment": s, "length_mm": round(v, 2)} for s, v in seg.items()]
    df = pd.DataFrame(rows)
    seg = pd.DataFrame(seg_rows, columns=["id", "segment", "length_mm"])
    lv = pd.DataFrame([(r, helpers.normalise_label(r if r != "None" else None), n) for r, n in raw.most_common()],
                      columns=["raw_label", "mapped_to", "n_points"])
    return df, seg, lv, errors


# ============================================================ extraction log
def log_lines(logs, known_ids):
    """{id: Counter(masked line pattern)} for log lines that mention a known ID, and overall patterns."""
    per_id, overall = defaultdict(Counter), Counter()
    for p in logs:
        for ln in p.read_text(errors="replace").splitlines():
            if not ln.strip():
                continue
            pat = re.sub(r"\s+", " ", masked(re.sub(r"\S*[/\\]\S*", lambda m: Path(m.group().replace("\\", "/")).name, ln)))[:160]
            overall[pat] += 1
            for tok in re.findall(r"(?<![\d.])\d+(?![\d.])", ln):
                k = helpers.norm_id(tok)
                if k in known_ids:
                    per_id[k][pat] += 1
    return per_id, overall


def why_missing(ids, per_id, top=8):
    c = Counter()
    for i in ids:
        pats = per_id.get(i)
        c.update(set(pats) if pats else {"(no log line mentions this ID)"})
    return pd.DataFrame(c.most_common(top), columns=["log line (digits masked)", "patients"])


# ============================================================ figures (aggregate)
def hist(ax, x, title, vline=None, bins=40):
    x = pd.Series(x, dtype=float).dropna()
    if len(x):
        bins = bins if x.max() - x.min() > 1e-6 * max(1, abs(x.max())) else 1
        ax.hist(x, bins=bins, color="#2a6fdb", edgecolor="white", linewidth=0.5)
    if vline is not None:
        ax.axvline(vline, color="#6b6b6b", lw=1, ls="--")
    ax.set_title(f"{title} (n={len(x)})", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)


def figures(out, vols, trees, segs):
    plt = _plt()
    fd = out / "figures"
    fd.mkdir(exist_ok=True)
    if len(vols) and "hu_p99.9" in vols:
        fig, ax = plt.subplots(2, 3, figsize=(13, 7))
        for a, (c, t, v) in zip(ax.ravel(), (("dx", "in-plane spacing (mm)", None), ("dz", "slice spacing (mm)", None),
                                             ("fov_z_mm", "z coverage (mm)", None), ("hu_p1", "HU p1", -500),
                                             ("hu_p50", "HU median", None), ("hu_p99.9", "HU p99.9", 300))):
            hist(a, vols[c], t, v)
        fig.tight_layout(); fig.savefig(fd / "volumes.png", dpi=110); plt.close(fig)
    if len(trees):
        cols = [("unlabelled_pct", "unlabelled length (%)", 20), ("total_mm", "total tree length (mm)", None),
                ("n_components", "connected components", None), ("inside_frac", "fraction inside volume", None),
                ("hu_median", "median HU on centerline", DARK_HU), ("center_minus_off3mm", f"HU centre - {OFF_MM:g} mm off", 0),
                ("dark_frac", f"fraction of points < {DARK_HU} HU", None), ("longest_dark_mm", "longest dark run (mm)", None),
                ("n_kinks", f"kinks > {KINK_DEG} deg", None)]
        cols = [c for c in cols if c[0] in trees]
        fig, ax = plt.subplots(3, 3, figsize=(13, 10))
        for a, (c, t, v) in zip(ax.ravel(), cols):
            hist(a, trees[c], t, v)
        for a in ax.ravel()[len(cols):]:
            a.axis("off")
        fig.tight_layout(); fig.savefig(fd / "trees.png", dpi=110); plt.close(fig)
    if len(segs):
        cols = [("cl_to_tree_median_mm", "contour CL to tree (mm)", 1), ("centroid_to_cl_mm_max", "max ring centroid to CL (mm)", 2),
                ("cos_normal_tangent_min", "min |cos(ring normal, tangent)|", 0.7), ("lumen_inside_outer_frac_min", "min lumen-in-outer fraction", 0.9),
                ("mla_mm2", "MLA (mm2)", None), ("plaque_burden_max", "max plaque burden (%)", None),
                ("hu_lumen_core_median", "HU lumen core", None), ("hu_peri_median", f"HU {PERI_MM:g} mm outside wall", None),
                ("lumen_minus_peri_hu", "lumen - perivascular HU", 100)]
        cols = [c for c in cols if c[0] in segs]
        fig, ax = plt.subplots(3, 3, figsize=(13, 10))
        for a, (c, t, v) in zip(ax.ravel(), cols):
            hist(a, segs[c], t, v)
        for a in ax.ravel()[len(cols):]:
            a.axis("off")
        fig.tight_layout(); fig.savefig(fd / "contours.png", dpi=110); plt.close(fig)
        if "visual_grade" in segs and "medis_diam_stenosis_pct" in segs:
            d = segs[segs["visual_grade"].isin(helpers.GRADES)]
            groups = [g for g in helpers.GRADES if (d["visual_grade"] == g).any()]
            if groups:
                fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
                for a, c, t in ((ax[0], "medis_diam_stenosis_pct", "Medis diameter stenosis (%)"),
                                (ax[1], "plaque_burden_max", "Medis max plaque burden (%)")):
                    data = [d.loc[d["visual_grade"] == g, c].dropna() for g in groups]
                    a.boxplot(data, widths=0.5, medianprops={"color": "#2a6fdb"})
                    a.set_xticks(range(1, len(groups) + 1), groups)
                    a.set_xlabel("visual stenosis grade"); a.set_title(t, fontsize=9)
                    a.spines[["top", "right"]].set_visible(False)
                fig.tight_layout(); fig.savefig(fd / "visual_vs_medis.png", dpi=110); plt.close(fig)


# ============================================================ main
def main_hoe10y_qc():
    ap = argparse.ArgumentParser(description=DOC_HOE10Y_QC, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=helpers.ROOT)
    ap.add_argument("--out", default=OUT_DIR_HOE10Y_QC)
    ap.add_argument("--inspect", action="store_true", help="only write inventory.md")
    ap.add_argument("--limit", type=int, help="only the first N patients with Medis data (+ their volumes)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--no-voxels", action="store_true", help="read NIfTI headers only, no HU checks")
    ap.add_argument("--convention", default=CONVENTION, choices=("auto",) + CONVENTIONS)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    root, out = Path(args.root), Path(args.out).expanduser()
    try:
        (out / "cases" / "lists").mkdir(parents=True, exist_ok=True)
    except PermissionError:
        sys.exit(f"cannot create {out}: no write permission. Pass --out with a folder you own.")
    _W["out"] = str(out)

    found = discover(root)
    sheets = helpers.load_sheets(root)
    (out / "inventory.md").write_text(inventory_hoe10y_qc(root, found, sheets), encoding="utf-8")
    print(f"{len(found['files']):,} files: {len(found['niftis'])} NIfTI, {len(found['trees'])} trees, "
          f"{len(found['contours'])} contour segments, {len(found['logs'])} logs -> {out / 'inventory.md'}")
    if args.inspect:
        return

    rep = [f"# HØ_10Y data quality check", "", f"Root: `{root}`. Generated by `CGPS_data/hoe10y_qc.py`. "
           "Aggregate only; per-patient results are in `cases/` (keep on the DTU machine).", ""]
    lists = {}

    # ---- 1. spreadsheets
    sheet_rep, sheet_lists, sheet_ids = sheet_checks(sheets)
    lists.update(sheet_lists)
    rep += ["## 1. Spreadsheets", "", sheet_rep, ""]

    # ---- 2. coverage
    nifti = defaultdict(list)
    no_id = [x["path"] for x in found["niftis"] + found["trees"] if x["id"] is None]
    for x in found["niftis"]:
        if x["id"] is not None:
            nifti[(x["visit"], x["id"])].append(x["path"])
    tree_of = {}
    for t in found["trees"]:
        if t["id"] is not None:
            tree_of.setdefault(t["id"], []).append(t["path"])
    contours_of = defaultdict(dict)
    for (v, pid, seg), files in found["contours"].items():
        contours_of[(v, pid)][seg] = files
    if no_id:
        rep.append(f"**{len(no_id)} NIfTI/tree files without an ID in the name were skipped** "
                   f"(patterns: {dict(Counter(masked(p.name) for p in no_id).most_common(5))})\n")
    all_ids = set().union(*sheet_ids.values(), {i for _, i in nifti}, tree_of, {i for _, i in contours_of}) - {None}
    P = pd.DataFrame({"id": sorted(all_ids, key=lambda s: int(s))})
    P["in_BL_sheet"] = P["id"].isin(sheet_ids.get("BL", set()))
    P["in_FU_sheet"] = P["id"].isin(sheet_ids.get("FU", set()))
    for v in ("BL", "FU", "?"):
        P[f"nifti_{v}"] = P["id"].map(lambda i: len(nifti.get((v, i), [])))
    P["medis_tree"] = P["id"].map(lambda i: len(tree_of.get(i, [])))
    P["medis_contour_segments"] = P["id"].map(lambda i: len(contours_of.get(("BL", i), {})))
    known = set(P["id"])
    per_id, overall = log_lines(found["logs"], known)
    P["log_lines"] = P["id"].map(lambda i: sum(per_id.get(i, Counter()).values()))
    cov = []
    sheet_bl = P["in_BL_sheet"]
    for name, cond in (("in BL sheet", sheet_bl), ("in FU sheet", P["in_FU_sheet"]),
                       ("BL NIfTI", P["nifti_BL"] > 0), ("FU NIfTI", P["nifti_FU"] > 0),
                       ("NIfTI with unknown visit", P["nifti_?"] > 0), ("Medis tree", P["medis_tree"] > 0),
                       ("Medis contours", P["medis_contour_segments"] > 0),
                       ("BL sheet + BL NIfTI", sheet_bl & (P["nifti_BL"] > 0)),
                       ("BL sheet + FU sheet + BL & FU NIfTI", sheet_bl & P["in_FU_sheet"] & (P["nifti_BL"] > 0) & (P["nifti_FU"] > 0)),
                       ("Medis tree + BL NIfTI", (P["medis_tree"] > 0) & (P["nifti_BL"] > 0)),
                       ("Medis contours + BL NIfTI", (P["medis_contour_segments"] > 0) & (P["nifti_BL"] > 0)),
                       ("Medis contours + tree", (P["medis_contour_segments"] > 0) & (P["medis_tree"] > 0))):
        cov.append({"set": name, "patients": int(cond.sum())})
    problems = {
        "BL sheet, no BL NIfTI": sheet_bl & (P["nifti_BL"] == 0),
        "FU sheet, no FU NIfTI": P["in_FU_sheet"] & (P["nifti_FU"] == 0),
        "BL NIfTI, not in BL sheet": (P["nifti_BL"] > 0) & ~sheet_bl,
        "FU NIfTI, not in FU sheet": (P["nifti_FU"] > 0) & ~P["in_FU_sheet"],
        "Medis files, no BL NIfTI": ((P["medis_tree"] > 0) | (P["medis_contour_segments"] > 0)) & (P["nifti_BL"] == 0),
        "Medis files, not in BL sheet": ((P["medis_tree"] > 0) | (P["medis_contour_segments"] > 0)) & ~sheet_bl,
        "Medis contours, no tree": (P["medis_contour_segments"] > 0) & (P["medis_tree"] == 0),
        "BL sheet + BL NIfTI, no Medis tree": sheet_bl & (P["nifti_BL"] > 0) & (P["medis_tree"] == 0),
        "more than one BL NIfTI": P["nifti_BL"] > 1, "more than one tree": P["medis_tree"] > 1,
    }
    rep += ["## 2. Coverage", "", md(pd.DataFrame(cov)), "",
            md(pd.DataFrame([{"problem": k, "patients": int(v.sum())} for k, v in problems.items()])), ""]
    if not sheet_ids or not (P["in_BL_sheet"] & ((P["nifti_BL"] > 0) | (P["medis_tree"] > 0))).any():
        rep.append("**No overlap between spreadsheet IDs and file IDs: check ID_COL / id_from_name() against inventory.md.**\n")
    if found["logs"]:
        rep += ["### Why files are missing (extraction log)", "",
                f"Most common log lines overall ({sum(overall.values()):,} lines, digits masked):", "",
                md(pd.DataFrame(overall.most_common(25), columns=["log line", "count"])), ""]
        for k in ("BL sheet, no BL NIfTI", "FU sheet, no FU NIfTI", "BL sheet + BL NIfTI, no Medis tree", "Medis contours, no tree"):
            ids = P.loc[problems[k], "id"]
            if len(ids):
                rep += [f"**{k}** ({len(ids)} patients): log lines mentioning them", "", md(why_missing(ids, per_id)), ""]
        pd.DataFrame([{"id": i, "pattern": p, "n": n} for i, c in per_id.items() for p, n in c.items()]).to_csv(
            out / "cases" / "log_by_id.csv", index=False)
    if "FU" in sheets and "scandate" in sheets["FU"]:
        f = sheets["FU"].assign(id=sheets["FU"][ID_COL].map(helpers.norm_id))
        f["year"] = pd.to_datetime(f["scandate"], errors="coerce").dt.year
        f["has_nifti"] = f["id"].map(lambda i: len(nifti.get(("FU", i), [])) > 0)
        t = f.groupby("year", dropna=False)["has_nifti"].agg(["size", "sum"]).rename(columns={"size": "FU patients", "sum": "with FU NIfTI"})
        rep += ["FU NIfTI availability by FU scan year (late scans were not yet pulled):", "", md(t, index=True), ""]
    for k, v in problems.items():
        lists["coverage_" + re.sub(r"\W+", "_", k).strip("_")] = sorted(P.loc[v, "id"], key=int)
    P.to_csv(out / "cases" / "patients.csv", index=False)

    # ---- 3/4/5. per patient
    trees_main = [{"visit": "BL", "id": i, "path": ps[0]} for i, ps in tree_of.items()]
    medis_ids = sorted(set(tree_of) | {i for (v, i) in contours_of if v == "BL"}, key=int)
    if args.limit:
        medis_ids = medis_ids[: args.limit]
        trees_main = [t for t in trees_main if t["id"] in set(medis_ids)]
    print(f"tree topology for {len(trees_main)} trees ...")
    topo, seg_len, label_vals, tree_err = tree_topology(trees_main)
    topo.to_csv(out / "cases" / "tree_topology.csv", index=False)
    seg_len.to_csv(out / "cases" / "tree_segment_lengths.csv", index=False)
    label_vals.to_csv(out / "tree_label_values.csv", index=False)

    tasks = []
    vol_keys = [(v, i) for (v, i) in nifti if v in ("BL", "FU")]
    if args.limit:
        vol_keys = [k for k in vol_keys if k[1] in set(medis_ids)]
    keys = set(vol_keys) | {("BL", i) for i in medis_ids}
    for v, i in sorted(keys, key=lambda k: (k[0], int(k[1]))):
        tasks.append({"id": i, "visit": v, "nifti": (nifti.get((v, i)) or [None])[0], "voxels": not args.no_voxels,
                      "tree": tree_of[i][0] if v == "BL" and i in tree_of else None,
                      "contours": contours_of.get((v, i), {}) if v == "BL" else {}, "out": str(out), "figs": False})
    conv = args.convention
    if conv == "auto":
        calib = [t for t in tasks if t["nifti"] and (t["tree"] or t["contours"])][:CALIB_N]
        if calib and not args.no_voxels:
            with Pool(args.workers) as pool:
                results = [s for s in pool.map(calibrate, calib) if s]
            scores = [s for s in results if "error" not in s]
            failed = [s for s in results if "error" in s]
            if failed:
                print(f"calibration failed for {len(failed)} of {len(calib)} patients, e.g.:")
                for f in failed[:3]:
                    print("  " + f["error"])
                print(failed[0]["trace"])
            if not scores:
                sys.exit("no patient could be calibrated - fix the error above, or pass --convention "
                         "(ras, lps, ...) if you know the coordinate convention")
            votes = Counter(best_conv(s) for s in scores)
            conv = votes.most_common(1)[0][0] if votes else "ras"
            calib_tab = pd.DataFrame({c: [f"{np.median([s[c][0] for s in scores]):.2f} / {np.median([s[c][1] for s in scores]):.2f} / "
                                          f"{nanmedian([s[c][2] for s in scores]):.0f}"] for c in CONVENTIONS},
                                     index=[f"median: inside fraction / fraction >= {DARK_HU} HU / HU"]) if scores else None
            print(f"coordinate convention: {conv} (votes {dict(votes)})")
        else:
            conv, votes, calib_tab = "ras", Counter(), None
    else:
        votes, calib_tab = Counter(), None
    rng = random.Random(args.seed)
    fig_ids = set(rng.sample(medis_ids, min(FIG_RANDOM, len(medis_ids))))
    for t in tasks:
        t["figs"] = t["visit"] == "BL" and t["id"] in fig_ids and not args.no_voxels

    vols, trees, segs, rings, errors = [], [], [], [], {}
    init = (helpers._numbering, dict(helpers._code_names), conv, str(out))
    with Pool(args.workers, initializer=init_worker, initargs=init) as pool:
        for k, r in enumerate(pool.imap_unordered(process, tasks, chunksize=1), 1):
            vols += [r["volume"]] if r["volume"] else []
            trees += [r["tree"]] if r["tree"] else []
            segs += r["segments"]
            rings += r["rings"]
            if r["errors"]:
                errors[f"{r['visit']}_{r['id']}"] = r["errors"]
            if k % 50 == 0 or k == len(tasks):
                print(f"  {k}/{len(tasks)} patient-visits")
    V, T, S, Rg = pd.DataFrame(vols), pd.DataFrame(trees), pd.DataFrame(segs), pd.DataFrame(rings)
    if len(T) and len(topo):
        T = topo.merge(T.drop(columns="visit"), on="id", how="outer")
    elif len(topo):
        T = topo

    # worst trees get overlays too
    if not args.no_voxels and "center_minus_off3mm" in T:
        worst = T.nsmallest(FIG_WORST, "center_minus_off3mm")["id"].tolist()
        redo = [dict(t, figs=True, contours={}) for t in tasks if t["visit"] == "BL" and t["id"] in worst]
        with Pool(args.workers, initializer=init_worker, initargs=init) as pool:
            pool.map(process, redo)

    # ---- visual analysis per segment
    if "BL" in sheets and len(S):
        b = sheets["BL"].assign(id=sheets["BL"][ID_COL].map(helpers.norm_id)).set_index("id")
        b = b[~b.index.duplicated()]
        def vis(row, suffix):
            c = f"ct_cag_{row['segment']}_{suffix}"
            return b.at[row["id"], c] if c in b and row["id"] in b.index else np.nan
        S["visual_grade"] = S.apply(lambda r: helpers.grade_of(vis(r, "stenosis")), axis=1)
        S["visual_plaque_type"] = S.apply(lambda r: vis(r, "plaque_type"), axis=1)
    for d, name in ((V, "volumes"), (T, "trees"), (S, "segments"), (Rg, "rings")):
        d.to_csv(out / "cases" / f"{name}.csv", index=False)

    # ---- report 3: volumes
    rep += ["## 3. Volumes", ""]
    if len(V):
        rep += [f"{len(V)} volumes read ({V['visit'].value_counts().to_dict()}); read errors: "
                f"{sum(any(e.startswith('volume') for e in es) for es in errors.values())}", "",
                "Orientation (axcodes):", "", md(V.groupby(['visit', 'axcodes']).size().rename('n').reset_index()), "",
                "dtype / scaling:", "", md(V.groupby(['dtype', 'slope', 'inter'], dropna=False).size().rename('n').reset_index()), "",
                md(dist_table(V, ["dx", "dy", "dz", "fov_x_mm", "fov_z_mm", "size_mb", "hu_min", "hu_p1", "hu_p50", "hu_p99", "hu_p99.9", "hu_max", "frac_at_min"], 2)), "",
                "Flags:", "", md(flag_counts(V)), ""]
        add_flag_lists(lists, "volume", V)
    # ---- report 4: trees
    rep += ["## 4. Medis centerline trees", ""]
    if len(T):
        rep += [f"{len(T)} trees analysed, {len(tree_err)} unreadable. Label values and how they were mapped: "
                "`tree_label_values.csv`.", ""]
        if conv:
            rep += [f"Coordinate convention used: **{conv}** "
                    f"(calibration votes over {sum(votes.values())} patients: {dict(votes)}).", ""]
            if calib_tab is not None:
                rep += [md(calib_tab, index=True), ""]
            if "best_convention" in T:
                rep += ["Best convention per patient:", "", md(T["best_convention"].value_counts().rename_axis("convention").rename("patients").reset_index()), ""]
                lists["tree_other_convention"] = sorted(T.loc[T["best_convention"].notna() & (T["best_convention"] != conv), "id"], key=int)
        rep += [md(dist_table(T, ["total_mm", "unlabelled_mm", "unlabelled_pct", "n_components", "n_tiny_components",
                                  "n_branch_points", "n_end_points", "n_gaps", "overlap_mm", "median_spacing_mm", "n_kinks", "n_reversals",
                                  "inside_frac", "hu_median", "hu_p10", "dark_frac", "longest_dark_mm", "off3mm_hu_median",
                                  "center_minus_off3mm", "hu_LM", "hu_LAD", "hu_CX", "hu_RCA", "hu_unlabelled"], 2)), ""]
        conn = [c for c in T.columns if c.startswith("conn_")]
        if conn:
            ct = pd.DataFrame({c[5:]: T[c].value_counts() for c in conn}).fillna(0).astype(int).T
            rep += ["Expected connections (child -> parent):", "", md(ct, index=True), ""]
        if len(seg_len):
            sl = seg_len.pivot_table(index="id", columns="segment", values="length_mm", aggfunc="sum")
            rep += ["Tree segment present / length (mm):", "",
                    md(pd.DataFrame({"present": sl.notna().sum(), "median_mm": sl.median().round(1)}), index=True), ""]
        extra = T.apply(lambda r: ";".join(tree_hu_flags(r)), axis=1)
        T["flags"] = (T.get("flags", pd.Series("", index=T.index)).fillna("") + ";" + extra).str.strip(";")
        T.to_csv(out / "cases" / "trees.csv", index=False)
        rep += ["Flags:", "", md(flag_counts(T)), ""]
        add_flag_lists(lists, "tree", T)
    # ---- report 5: contours
    rep += ["## 5. Medis vessel-wall contours", ""]
    if len(S):
        rep += [f"{len(S)} contoured segments in {S['id'].nunique()} patients; unreadable: {int(S.get('error', pd.Series(dtype=object)).notna().sum())}", "",
                "Segments contoured:", "", md(S["segment"].value_counts().rename_axis("segment").rename("n").reset_index()), "",
                "File sets:", "", md(S["files"].value_counts().rename_axis("files").rename("n").reset_index()), ""]
        for c in ("lumen_ring_source", "outer_ring_source"):
            if c in S:
                rep += [f"{c}: {S[c].value_counts().to_dict()}", ""]
        rep += [md(dist_table(S, ["cl_length_mm", "cl_points", "n_lumen_rings", "n_outer_rings", "rings_per_cl_point",
                                  "ring_spacing_median_mm", "ring_spacing_max_mm", "cl_to_tree_median_mm", "cl_to_tree_max_mm",
                                  "tree_label_same_segment", "tree_label_same_artery", "tree_label_unlabelled",
                                  "cl_inside_frac", "cl_hu_median", "centroid_to_cl_mm_median", "centroid_to_cl_mm_max",
                                  "cos_normal_tangent_median", "cos_normal_tangent_min", "lumen_inside_outer_frac_min",
                                  "max_planarity", "mla_mm2", "ref_area_mm2", "min_lumen_eq_diam", "max_lumen_eq_diam",
                                  "medis_diam_stenosis_pct", "medis_area_stenosis_pct", "plaque_burden_max",
                                  "plaque_burden_median", "plaque_volume_mm3", "hu_lumen_core_median", "hu_wall_median",
                                  "hu_peri_median", "lumen_minus_peri_hu", "wall_calc_frac_mean"], 2)), ""]
        if "tree_label_mode" in S:
            ct = pd.crosstab(S["segment"], S["tree_label_mode"].fillna("unlabelled"))
            rep += ["Contour segment (file name) x most common tree label along it:", "", md(ct, index=True), ""]
        rep += ["Flags:", "", md(flag_counts(S)), ""]
        add_flag_lists(lists, "contour", S, key=lambda r: f"{r['id']}\t{r['segment']}")

    # ---- report 6: visual vs Medis
    rep += ["## 6. Visual analysis vs Medis", ""]
    if "BL" in sheets:
        rep += visual_vs_medis(sheets["BL"], S, set(tree_of) | {i for (v, i) in contours_of if v == "BL"}, lists,
                               set(medis_ids) if args.limit else None)

    if tree_err or errors:
        rep += ["## Errors", "", f"- tree files not parsed: {len(tree_err)}; patient-visits with errors: {len(errors)} "
                "(details in cases/errors.json)", ""]
        msgs = Counter(re.sub(r"\d+", "#", e)[:120] for es in errors.values() for e in es)
        msgs.update(re.sub(r"\d+", "#", e)[:120] for e in tree_err.values())
        rep += [md(pd.DataFrame(msgs.most_common(15), columns=["error", "n"])), ""]
        (out / "cases" / "errors.json").write_text(json.dumps({"trees": tree_err, "patients": {str(k): v for k, v in errors.items()}}, indent=1))

    try:
        figures(out, V, T, S)
    except Exception as ex:  # noqa: BLE001 - figures must not cost the report
        rep.append(f"Figures failed: {type(ex).__name__}: {ex}")
    rep += ["## Files", "", "- figures/volumes.png, trees.png, contours.png, visual_vs_medis.png",
            "- cases/patients.csv, volumes.csv, tree_topology.csv, trees.csv, segments.csv, rings.csv, log_by_id.csv",
            "- cases/lists/*.txt: one ID (or ID + segment) per line per problem",
            f"- cases/overlays/: tree MIP overlays and MLA cross-sections for {FIG_RANDOM} random + {FIG_WORST} worst patients", ""]
    n_lists = 0
    for k, v in lists.items():
        if len(v):
            (out / "cases" / "lists" / f"{k}.txt").write_text("\n".join(map(str, v)) + "\n")
            n_lists += 1
    (out / "report.md").write_text("\n".join(rep), encoding="utf-8")
    print(f"wrote {out / 'report.md'}, {n_lists} ID lists, figures and cases/")


def tree_hu_flags(r):
    f = []
    g = lambda k: r.get(k, np.nan)
    if g("inside_frac") < 1: f.append("points_outside_volume")
    if g("hu_median") < 200: f.append("median_HU<200")
    if g("center_minus_off3mm") < 100: f.append("not_brighter_than_surroundings(misregistered?)")
    if g("longest_dark_mm") > 10: f.append(f"dark_run>10mm")
    if g("n_reversals") > 0: f.append("back_and_forth")
    if g("n_kinks") > 5: f.append("kinks>5")
    return f


def flag_counts(df):
    c = Counter(f for fl in df.get("flags", pd.Series(dtype=str)).fillna("") for f in fl.split(";") if f)
    n = len(df)
    return pd.DataFrame([{"flag": k, "n": pct_hoe10y_qc(v, n)} for k, v in c.most_common()])


def add_flag_lists(lists, prefix, df, key=None):
    for fl in {f for x in df.get("flags", pd.Series(dtype=str)).fillna("") for f in x.split(";") if f}:
        m = df["flags"].fillna("").str.split(";").map(lambda x: fl in x)
        ids = df[m].apply(key, axis=1).tolist() if key else df.loc[m, "id"].tolist()
        lists[f"{prefix}_{re.sub(r'[^A-Za-z0-9]+', '_', fl).strip('_')}"] = ids


def visual_vs_medis(bl, S, analysed, lists, limit_ids=None):
    rep = []
    b = bl.assign(id=bl[ID_COL].map(helpers.norm_id))
    b = b[b["id"].isin(analysed if limit_ids is None else analysed & limit_ids)].drop_duplicates("id")
    has = set(zip(S["id"], S["segment"])) if len(S) else set()
    rows = []
    for s in SEGMENTS_HOE10Y_QC:
        if f"ct_cag_{s}_stenosis" not in b:
            continue
        for pid, raw in zip(b["id"], b[f"ct_cag_{s}_stenosis"]):
            row = {"id": pid, "segment": s, "visual_grade": helpers.grade_of(raw), "contours": (pid, s) in has}
            for suf in ("medis_finished", "medis_egnet", "eval", "plaque_type"):
                c = f"ct_cag_{s}_{suf}"
                row[suf] = b.loc[b["id"] == pid, c].iloc[0] if c in b else np.nan
            rows.append(row)
    D = pd.DataFrame(rows)
    if not len(D):
        return ["_no segment reads for the analysed patients_", ""]
    rep += [f"Restricted to the {b['id'].nunique()} BL patients with any Medis file (Kit only exported scans a reader "
            f"analysed), {len(D)} patient-segments.", "",
            "Visual stenosis grade x Medis contours present:", "",
            md(pd.crosstab(D["visual_grade"], D["contours"].map({True: "contours", False: "no contours"}), margins=True), index=True), ""]
    diseased = D["visual_grade"].isin(helpers.GRADES[1:])
    lists["visual_diseased_no_contours"] = [f"{r.id}\t{r.segment}\t{r.visual_grade}" for r in D[diseased & ~D["contours"]].itertuples()]
    lists["contours_visual_none"] = [f"{r.id}\t{r.segment}" for r in D[(D["visual_grade"] == "none") & D["contours"]].itertuples()]
    lists["contours_visual_missing_or_uneval"] = [f"{r.id}\t{r.segment}\t{r.visual_grade}" for r in D[D["visual_grade"].isin(["missing", "unevaluable", "unrecognised"]) & D["contours"]].itertuples()]
    rep += [f"- visually diseased (>= minimal) but no contours: {pct_hoe10y_qc(len(lists['visual_diseased_no_contours']), int(diseased.sum()))}",
            f"- contours but visual grade none: {len(lists['contours_visual_none'])}", ""]
    t = D[diseased].groupby("segment")["contours"].agg(["size", "sum"]).rename(columns={"size": "visually diseased", "sum": "with contours"})
    rep += ["Per segment:", "", md(t, index=True), ""]
    # contours only exist for main-vessel segments?
    nonseg = S.loc[~S["segment"].isin(SEGMENTS_HOE10Y_QC), "segment"].value_counts() if len(S) else pd.Series(dtype=int)
    if len(nonseg):
        rep += [f"Contour files whose segment name is not a spreadsheet segment (not matched above): {nonseg.to_dict()}", ""]
    for suf in ("medis_finished", "medis_egnet"):
        if D[suf].notna().any():
            rep += [f"`ct_cag_<seg>_{suf}` x contours present:", "",
                    md(pd.crosstab(D[suf].astype(str), D["contours"].map({True: "contours", False: "no contours"})), index=True), ""]
    if len(S) and "medis_diam_stenosis_pct" in S and "visual_grade" in S:
        d = S[S["visual_grade"].isin(helpers.GRADES)]
        g = d.groupby("visual_grade")[["medis_diam_stenosis_pct", "plaque_burden_max", "mla_mm2", "plaque_volume_mm3"]].median().round(1)
        g.insert(0, "n", d["visual_grade"].value_counts())
        rep += ["Medis quantification (derived from the contours) by visual grade, medians:", "",
                md(g.reindex([x for x in helpers.GRADES if x in g.index]), index=True), ""]
        code = d["visual_grade"].map({k: i for i, k in enumerate(helpers.GRADES)})
        for c in ("medis_diam_stenosis_pct", "plaque_burden_max"):
            rep.append(f"- Spearman(visual grade, {c}) = {code.corr(d[c], method='spearman'):.3f} (n={d[c].notna().sum()})")
        # visual 'mild' (grade 2, 25-49 %?) vs Medis: show how often Medis DS falls in each CAD-RADS band
        bands = pd.cut(d["medis_diam_stenosis_pct"], [-np.inf, 1, 25, 50, 70, 100, np.inf],
                       labels=["0", "1-24", "25-49", "50-69", "70-99", "100"], right=False)
        rep += ["", "Visual grade x Medis diameter stenosis band (%):", "", md(pd.crosstab(d["visual_grade"], bands), index=True), ""]
        if "wall_calc_frac_mean" in S:
            pt = label_text(S["visual_plaque_type"].astype(str)).map(lambda x: x if x in PLAQUE_CODES else ("missing" if x in ("nan", "none") else x))
            g = S.groupby(pt)["wall_calc_frac_mean"].describe()[["count", "25%", "50%", "75%"]].round(2)
            rep += [f"Visual plaque type vs fraction of wall samples > {CALC_HU} HU:", "", md(g, index=True), ""]
    return rep


# ====================================================================================================
# stats: was CGPS_data/cgps_stats.py
# ====================================================================================================

DOC_STATS = """Aggregate statistics on the CGPS baseline (BL) and follow-up (FU) tables, for choosing the
outcome(s) of the risk prediction model.

    python CGPS_data/thesis_final/data_chapter.py stats

Set BL_PATH, FU_PATH and OUT_DIR below first (or override them with --bl, --fu, --out).

Inputs may be .csv/.tsv/.txt, .xlsx/.xls, .parquet, .dta or .sas7bdat, one row per patient, with
the column names of header_BL.xlsx / header_FU.xlsx. Patients are paired on ``study_id``.

Privacy: the script only reads the two input files and only writes aggregate statistics to
``--out``: report.md, stats.json, columns_bl.csv and columns_fu.csv. Nothing else is written (no
cache, pickle or temp file) and the inputs are never modified or copied. It never writes study_id,
any row-level value, any text value (free text, initials, labels; only numeric codes are listed)
or exact dates (dates are reduced to years and intervals). Disclosure control:
- counts from 1 to MIN_CELL-1 are written as "<MIN_CELL", and summaries need MIN_CELL values;
- "k of n" is also hidden when n - k is from 1 to MIN_CELL-1 (it could be worked out), or when
  k = n in a group smaller than GROUP_MIN ("all of them" says something about each one);
- in value counts and cross-tables no row or column keeps a single hidden cell, so it cannot be
  recovered from the total (secondary suppression, shown as "hidden");
- median/quartiles need QUARTILE_MIN values and 5th/95th percentiles TAIL_MIN; never min/max.
Counts may still be combined across different tables, so have the output checked against your
data agreement before taking it out of the secure environment.

Coding assumptions, to check against the value counts in the report: yes/no fields are 1/0 (or
yes/no, ja/nej) and any value > 0 counts as yes. Segment stenosis and plaque type are text labels
decoded with STENOSIS_CODES / PLAQUE_CODES (section 5 counts any label that was not recognised);
plaque is present when stenosis is minimal or worse.
"""


MAX_LEVELS = 20


NO_PLAQUE = (0,)


# segment stenosis and plaque type are stored as text labels; "uneval_*" stenosis = not evaluable
STENOSIS_CODES = {"none": 0, "minimal": 1, "mild": 2, "moderate": 3, "severe": 4, "occlusion": 5}


TYPE_NOT_RECORDED = 9


VESSELS = ("lad", "cx", "rca")


CACS_VESSELS = ("lm", "lad", "cx", "rca")


CATEGORIES = ("none", "minimal", "mild", "moderate", "severe", "occlusion")


OBSTRUCTIVE = ("moderate", "severe", "occlusion")


DATE_COLS = ("scandate", "ae_date_discovered", "ae_date_onset", "recover_date")


FREE_TEXT = ("ae_description", "ae_outcome_description", "Image_Quality_reason_1", "Image_Quality_reason_2")


# history columns in both files: negative at BL and positive at FU = event between the scans
EVENT_COLS = ("demo_hist_myocardial_infarction", "demo_hist_coronary_revasc", "demo_hist_stroke_tia",
              "hist_angina", "hist_diabetes", "ct_cag_stent", "ct_cag_cabg")


HARD_EVENT_COLS = ("demo_hist_myocardial_infarction", "demo_hist_coronary_revasc", "ct_cag_stent", "ct_cag_cabg")


FU_ONLY_HISTORY = ("demo_hist_afib", "demo_hist_heart_failure", "demo_hist_icd_pm", "demo_hist_pad",
                   "demo_hist_dm", "demo_hist_cag", "demo_hist_rheumatoid_arthritis",
                   "demo_hist_systemic_lupus_erythematosus", "demo_hypertension_deriv",
                   "demo_hypercholesterolemia_deriv", "demo_smoker_status")


MEDS_BOTH = ("med_lipid_lowering_any", "med_antihypertensive_any", "med_diuretic", "med_asa",
             "med_insulin", "med_anticoagulant_any", "med_diabetes_other", "med_arthritis")


MEDS_FU_ONLY = ("med_statin", "med_statin_duration_above_2_years", "preparation_betablocker",
                "med_platelet_agg_inhibitors", "med_doac_noac", "med_warfarin", "med_metformin")


PREDICTORS = ("male", "scan_age", "clin_bmi", "clin_bp_sys_mean", "clin_bp_dia_mean", "hr_during_scan",
              "creatinine", "egfr", "hba1c", "tot_cholesterol", "hdl", "ldl", "triglyceride",
              "hist_smoking_current", "hist_smoking_former", "hist_smoking_years", "hist_diabetes",
              "demo_hist_family_cvd", "demo_hist_family_hypercholesterolemia", "med_lipid_lowering_any",
              "med_antihypertensive_any", "ct_cacs_sum", "ct_cag_sis", "ct_cag_sss", "ct_cag_plaque_type_score")


QUALITY_BL = ("bad_quality", "scan_qualitative_quality", "ct_cag_incomplete", "ct_cag_uneval",
              "PM", "Phd_Subjektiv_finished", "Readers_Plaque_analyses_finished")


QUALITY_FU = ("ct_cag_incomplete", "ct_cag_uneval", "ct_cag_uneval_motion", "ct_cag_uneval_noise",
              "ct_cag_uneval_scanfield", "ct_cag_uneval_contrastdefect", "ct_cag_uneval_pm",
              "ct_cag_uneval_other", "ct_cacs_eval_all", "ct_angio_heart_done", "ct_noncontrast_heart_done")


OBSTRUCTIVE_GRADE = 3


LEVELS = {  # anatomical units, from single segments up to the whole tree. IM (ramus) is in no vessel.
    "segment": {s: (s,) for s in helpers.SEGMENTS},
    "position": {"proximal (LM, pLAD, pCX, pRCA)": ("lm", "plad", "pcx", "prca"), "mid": ("mlad", "mcx", "mrca"),
                 "distal": ("dlad", "dcx", "drca"), "side branches": ("d1", "d2", "om1", "om2", "im", "pda", "pla")},
    "vessel": {"LM": ("lm",), "LAD": ("plad", "mlad", "dlad", "d1", "d2"), "CX": ("pcx", "mcx", "dcx", "om1", "om2"),
               "RCA": ("prca", "mrca", "drca", "pda", "pla")},
    "tree": {"whole tree": helpers.SEGMENTS},
}


TRUNKS_STATS = {"LAD": ("plad", "mlad", "dlad"), "CX": ("pcx", "mcx", "dcx"), "RCA": ("prca", "mrca", "drca")}


DESIGN_PREDICTORS = ("scan_age", "male", "hist_smoking_current", "clin_bp_sys_mean", "tot_cholesterol", "hdl",
                     "hist_diabetes", "med_lipid_lowering_any", "med_antihypertensive_any", "demo_hist_family_cvd")


CAC_COLS = {"LM": "ct_cacs_lm", "LAD": "ct_cacs_lad", "CX": "ct_cacs_cx", "RCA": "ct_cacs_rca", "whole tree": "ct_cacs_sum"}


AUC_PREDICTORS = ("scan_age", "male", "ldl", "hdl", "clin_bp_sys_mean", "hist_smoking_current", "hist_diabetes",
                  "med_lipid_lowering_any", "ct_cacs_sum")


TRAJECTORIES = ("no plaque -> no plaque", "no plaque -> plaque", "plaque -> same", "plaque -> more",
                "plaque -> less")


KEY_CONTINUOUS = ("delta_sss", "delta_sis", "delta_sss_per_year", "delta_sqrt_cac", "delta_cac_per_year",
                  "n_segments_new_plaque")


def frac(flag):
    """Events among non-missing values of a 0/1 series."""
    valid = flag.dropna()
    k, n = int(valid.sum()), len(valid)
    return {"n": helpers.count(n), "events": helpers.count_of(k, n), "pct": helpers.pct(k, n)}


def has_text(s):
    return bool((s.notna() & helpers.num(s).isna()).any())


def key(v):
    if pd.isna(v):
        return "missing"
    if isinstance(v, (float, np.floating)) and float(v).is_integer():
        return str(int(v))
    return str(v)


def order(k):
    """Sort labels numerically where possible, "missing" last."""
    m = re.match(r"[<>]?(-?\d+(?:\.\d+)?)", k)  # also orders ranges such as "11-100" and ">400"
    if m:
        return (0, float(m.group(1)), k)
    return (2 if k == "missing" else 1, 0.0, k)


def levels(s, allow_text=False):
    """Value counts. Not listed for text values (unless they are this script's own labels) or many
    distinct values, as the labels themselves could identify someone."""
    if not allow_text and has_text(s):
        return {"(text values, not listed)": helpers.count(s.notna().sum())}
    if s.nunique() > MAX_LEVELS:
        return {f"(more than {MAX_LEVELS} distinct values, not listed)": helpers.count(s.notna().sum())}
    vc = s.map(key).value_counts()
    labels = sorted(vc.index, key=order)
    return dict(zip(labels, helpers.suppress([[vc[k] for k in labels]])[0]))


def crosstab(a, b, allow_text=False):
    """BL value (rows) x FU value (columns)."""
    n = helpers.count((a.notna() & b.notna()).sum())
    if not allow_text and (has_text(a) or has_text(b)):
        return {"(text values, not tabulated)": {"n": n}}
    if a.nunique() > MAX_LEVELS or b.nunique() > MAX_LEVELS:
        return {f"(more than {MAX_LEVELS} distinct values, not tabulated)": {"n": n}}
    t = pd.crosstab(a.map(key), b.map(key))
    rows, cols = sorted(t.index, key=order), sorted(t.columns, key=order)
    shown = helpers.suppress(t.loc[rows, cols].to_numpy())
    return {r: dict(zip(cols, shown[i])) for i, r in enumerate(rows)}


def dates(s, dayfirst):
    if pd.api.types.is_datetime64_any_dtype(s):
        return s
    if pd.api.types.is_numeric_dtype(s):
        if s.median() > 1e7:  # yyyymmdd
            return pd.to_datetime(s.astype("Int64").astype(str), format="%Y%m%d", errors="coerce")
        return pd.to_datetime(s, unit="D", origin="1899-12-30", errors="coerce")  # Excel serial
    return pd.to_datetime(s, errors="coerce", dayfirst=dayfirst)


def flag(cond, valid):
    return cond.astype(float).where(valid)


def label(s):
    return s.astype(str).str.strip().str.lower().str.replace(r"[\s-]+", "_", regex=True)


def decode_segments(df):
    """Segment stenosis/plaque-type text labels -> numeric codes (numbers already present are kept).
    Plaque type becomes 0 (no plaque) where stenosis is none, and TYPE_NOT_RECORDED where there is
    plaque without a type. Returns the decoded table and counts per column (no labels)."""
    df = df.copy()
    counts = {}
    for s in helpers.SEGMENTS:
        sc, pc = f"ct_cag_{s}_stenosis", f"ct_cag_{s}_plaque_type"
        if sc in df:
            raw, text = df[sc], label(df[sc])
            codes = text.map(STENOSIS_CODES).fillna(helpers.num(raw))
            uneval = raw.notna() & text.str.startswith("uneval")
            counts[sc] = {"recognised": helpers.count(codes.notna().sum()), "unevaluable (uneval_*)": helpers.count(uneval.sum()),
                          "unrecognised label": helpers.count((raw.notna() & codes.isna() & ~uneval).sum()),
                          "empty": helpers.count(raw.isna().sum())}
            df[sc] = codes
        if pc in df:
            raw = df[pc]
            codes = label(raw).map(PLAQUE_CODES).fillna(helpers.num(raw))
            unrecognised = raw.notna() & codes.isna()
            if sc in df:
                codes = codes.mask(df[sc] == 0, 0).mask(codes.isna() & ~unrecognised & (df[sc] >= 1), TYPE_NOT_RECORDED)
            counts[pc] = {"recognised": helpers.count((raw.notna() & ~unrecognised).sum()),
                          "unrecognised label": helpers.count(unrecognised.sum()),
                          "set to no plaque (stenosis none)": helpers.count((raw.isna() & (codes == 0)).sum()),
                          "plaque, type not recorded": helpers.count((codes == TYPE_NOT_RECORDED).sum()),
                          "empty": helpers.count(codes.isna().sum())}
            df[pc] = codes
    return df, counts


def col(df, name):
    return df[name] if name in df.columns else None


# ---------------------------------------------------------------- sections

def column_summary(df, dayfirst):
    rows, value_counts = [], {}
    for c in df.columns:
        s = df[c]
        n_missing = int(s.isna().sum())
        row = {"column": c, "n_nonmissing": helpers.count_of(len(s) - n_missing, len(s)), "n_missing": helpers.count_of(n_missing, len(s)),
               "pct_missing": helpers.pct(n_missing, len(s))}
        if c == "study_id":
            row["kind"] = "identifier"
            row["n_distinct"] = s.nunique()
        elif c in DATE_COLS or pd.api.types.is_datetime64_any_dtype(s):
            d = dates(s, dayfirst)
            row["kind"] = "date"
            row["n_unparsed"] = helpers.count((s.notna() & d.isna()).sum())
            value_counts[c] = levels(d.dt.year)
        else:
            x = helpers.num(s)
            non_numeric = int((s.notna() & x.isna()).sum())
            if c in FREE_TEXT or (non_numeric and s.nunique() > MAX_LEVELS):
                row["kind"] = "free text (values not reported)"
            else:
                row["kind"] = "categorical" if non_numeric else "numeric"
                row["n_distinct"] = s.nunique()
                if s.nunique() <= MAX_LEVELS:
                    value_counts[c] = levels(s)
                if not non_numeric and s.nunique() > 2:
                    row.update({k: v for k, v in helpers.describe(x).items() if k != "n"})
        rows.append(row)
    return rows, value_counts


def cohort(bl, fu, B, F, years, dup_bl, dup_fu):
    ids_bl, ids_fu = set(bl.index), set(fu.index)
    return {
        "patients": {"BL rows": helpers.count(len(bl) + dup_bl), "FU rows": helpers.count(len(fu) + dup_fu),
                     "duplicate study_id in BL (dropped, first kept)": helpers.count(dup_bl),
                     "duplicate study_id in FU (dropped, first kept)": helpers.count(dup_fu),
                     "in both BL and FU (paired)": helpers.count(len(B)), "BL only": helpers.count(len(ids_bl - ids_fu)),
                     "FU only": helpers.count(len(ids_fu - ids_bl)),
                     "BL columns": bl.shape[1], "FU columns": fu.shape[1]},
        "follow-up interval (years, paired)": helpers.describe(years),
        "follow-up interval checks": {"paired with interval": helpers.count(years.notna().sum()),
                                      "interval missing/unparsed": helpers.count(years.isna().sum()),
                                      "interval <= 0": helpers.count((years <= 0).sum()),
                                      "interval < 1 year": helpers.count((years < 1).sum()),
                                      "interval >= 5 years": helpers.count((years >= 5).sum())},
    }


def cac(B, F, years, cont, binary):
    out = {}
    cb, cf = col(B, "ct_cacs_sum"), col(F, "ct_cacs_sum")
    if cb is None or cf is None:
        return {"note": "ct_cacs_sum missing in BL or FU"}
    cb, cf = helpers.num(cb), helpers.num(cf)
    pos_years = years.where(years > 0)
    out["total CAC"] = {"BL": helpers.describe(cb), "FU": helpers.describe(cf)}
    out["CAC = 0"] = {"BL": frac(flag(cb == 0, cb.notna())), "FU": frac(flag(cf == 0, cf.notna()))}
    out["CAC BL category -> FU category"] = crosstab(
        pd.cut(cb, [-0.1, 0, 10, 100, 400, np.inf], labels=["0", "1-10", "11-100", "101-400", ">400"]).astype(object),
        pd.cut(cf, [-0.1, 0, 10, 100, 400, np.inf], labels=["0", "1-10", "11-100", "101-400", ">400"]).astype(object), allow_text=True)
    if "ct_cacs_groups" in B and "ct_cacs_groups" in F:
        out["ct_cacs_groups BL -> FU"] = crosstab(B["ct_cacs_groups"], F["ct_cacs_groups"])

    cont["delta_cac"] = cf - cb
    cont["delta_cac_per_year"] = (cf - cb) / pos_years
    cont["delta_sqrt_cac"] = np.sqrt(cf.clip(lower=0)) - np.sqrt(cb.clip(lower=0))
    cont["delta_log1p_cac"] = np.log1p(cf.clip(lower=0)) - np.log1p(cb.clip(lower=0))
    both = cb.notna() & cf.notna()
    binary["incident_cac (BL=0 -> FU>0)"] = flag(cf > 0, both & (cb == 0))
    binary["cac_any_increase"] = flag(cf > cb, both)
    binary["cac_progression_hokanson (dsqrt >= 2.5)"] = flag(cont["delta_sqrt_cac"] >= 2.5, both)
    annual = (cf / cb) ** (1 / pos_years) - 1
    binary["cac_annual_change_ge_15pct (BL>0)"] = flag(annual >= 0.15, both & (cb > 0) & pos_years.notna())
    binary["cac_decrease (data check)"] = flag(cf < cb, both)

    out["change"] = {k: helpers.describe(cont[k]) for k in ("delta_cac", "delta_cac_per_year", "delta_sqrt_cac", "delta_log1p_cac")}
    out["change among BL CAC > 0"] = {k: helpers.describe(cont[k][cb > 0]) for k in ("delta_cac_per_year", "delta_sqrt_cac")}
    out["per vessel"] = {}
    for v in CACS_VESSELS:
        vb, vf = col(B, f"ct_cacs_{v}"), col(F, f"ct_cacs_{v}")
        if vb is None or vf is None:
            continue
        vb, vf = helpers.num(vb), helpers.num(vf)
        ok = vb.notna() & vf.notna()
        out["per vessel"][v] = {"BL > 0": frac(flag(vb > 0, vb.notna())), "FU > 0": frac(flag(vf > 0, vf.notna())),
                                "increase": frac(flag(vf > vb, ok)), "new (0 -> >0)": frac(flag(vf > 0, ok & (vb == 0)))}
    return out


def scores(B, F, years, cont, binary):
    out = {}
    names = [("sis", "ct_cag_sis"), ("sss", "ct_cag_sss"), ("plaque_type_score", "ct_cag_plaque_type_score")]
    names += [(f"{v}_{s}", f"ct_cag_{v}_{s}") for v in VESSELS for s in ("sis", "sss", "plaque_type_score")]
    for name, c in names:
        b, f = col(B, c), col(F, c)
        if b is None or f is None:
            continue
        b, f = helpers.num(b), helpers.num(f)
        d = f - b
        ok = d.notna()
        cont[f"delta_{name}"] = d
        out[name] = {"BL": helpers.describe(b), "FU": helpers.describe(f), "delta": helpers.describe(d),
                     "delta value counts": levels(d.round().clip(-5, 10)),
                     "increase (delta > 0)": frac(flag(d > 0, ok)), "delta >= 2": frac(flag(d >= 2, ok)),
                     "decrease (delta < 0)": frac(flag(d < 0, ok)),
                     "BL = 0": frac(flag(b == 0, b.notna())), "FU = 0": frac(flag(f == 0, f.notna()))}
    if "delta_sss" in cont:
        cont["delta_sss_per_year"] = cont["delta_sss"] / years.where(years > 0)
        out["sss"]["delta per year"] = helpers.describe(cont["delta_sss_per_year"])
        binary["sss_increase"] = flag(cont["delta_sss"] > 0, cont["delta_sss"].notna())
        binary["sss_increase_ge2"] = flag(cont["delta_sss"] >= 2, cont["delta_sss"].notna())
    if "delta_sis" in cont:
        binary["sis_increase"] = flag(cont["delta_sis"] > 0, cont["delta_sis"].notna())
    if "delta_plaque_type_score" in cont:
        d = cont["delta_plaque_type_score"]
        binary["plaque_type_score_change"] = flag(d != 0, d.notna())
    return out


def segments(B, F, cont, binary):
    out, pooled = {}, {"stenosis progression": [], "new plaque": [], "new spotty calcification": [],
                       "new napkin-ring": []}
    progressed, new_plaque, new_hrp = {}, {}, {}
    for s in helpers.SEGMENTS:
        seg = {}
        if f"ct_cag_{s}_eval" in B:
            seg["evaluable at BL"] = levels(B[f"ct_cag_{s}_eval"])
        sb, sf = col(B, f"ct_cag_{s}_stenosis"), col(F, f"ct_cag_{s}_stenosis")
        if sb is not None and sf is not None:
            sb, sf = helpers.num(sb), helpers.num(sf)
            ok = sb.notna() & sf.notna()
            progressed[s] = flag(sf > sb, ok)
            pooled["stenosis progression"].append(progressed[s])
            seg["stenosis BL -> FU"] = crosstab(sb, sf)
            seg["stenosis progression (>= 1 grade)"] = frac(progressed[s])
            seg["stenosis regression (data check)"] = frac(flag(sf < sb, ok))
        pb, pf = col(B, f"ct_cag_{s}_plaque_type"), col(F, f"ct_cag_{s}_plaque_type")
        if pb is not None and pf is not None:
            pb, pf = helpers.num(pb), helpers.num(pf)
            free = pb.isin(NO_PLAQUE)
            new_plaque[s] = flag(~pf.isin(NO_PLAQUE), free & pf.notna())
            pooled["new plaque"].append(new_plaque[s])
            seg["plaque type BL -> FU"] = crosstab(pb, pf)
            seg["new plaque (among plaque-free at BL)"] = frac(new_plaque[s])
        hrp = []
        for feat, label in (("spotcalc", "new spotty calcification"), ("napring", "new napkin-ring")):
            fb, ff = col(B, f"ct_cag_{s}_feat_{feat}"), col(F, f"ct_cag_{s}_feat_{feat}")
            if fb is None or ff is None:
                continue
            fb, ff = helpers.yes(fb), helpers.yes(ff)
            new = flag(ff == 1, (fb == 0) & ff.notna())
            hrp.append(new)
            pooled[label].append(new)
            seg[f"{feat} BL -> FU"] = crosstab(fb, ff)
            seg[label] = frac(new)
        if hrp:
            new_hrp[s] = pd.concat(hrp, axis=1).max(axis=1)
        for feat in ("lap", "posrem"):
            if f"ct_cag_{s}_feat_{feat}" in F:
                seg[f"{feat} at FU (FU only)"] = levels(F[f"ct_cag_{s}_feat_{feat}"])
        if f"ct_cag_{s}_medis_finished" in B:
            seg["Medis plaque analysis finished (BL)"] = levels(B[f"ct_cag_{s}_medis_finished"])
        out[s] = seg

    pooled_out = {}
    for label, flags in pooled.items():
        if flags:
            stacked = pd.concat(flags, ignore_index=True)
            pooled_out[label] = frac(stacked)
    patient = {}
    for name, d in (("any segment stenosis progression", progressed), ("any new plaque", new_plaque),
                    ("any new high-risk feature", new_hrp)):
        if d:
            binary[name] = pd.concat(d.values(), axis=1).max(axis=1)
            patient[name] = frac(binary[name])
    if new_plaque:
        cont["n_segments_new_plaque"] = pd.concat(new_plaque.values(), axis=1).sum(axis=1, min_count=1)
        patient["segments with new plaque per patient"] = levels(cont["n_segments_new_plaque"])
    sten_b = [helpers.num(B[f"ct_cag_{s}_stenosis"]) for s in helpers.SEGMENTS if f"ct_cag_{s}_stenosis" in B]
    sten_f = [helpers.num(F[f"ct_cag_{s}_stenosis"]) for s in helpers.SEGMENTS if f"ct_cag_{s}_stenosis" in F]
    if sten_b and sten_f:
        patient["max segment stenosis BL -> FU"] = crosstab(pd.concat(sten_b, axis=1).max(axis=1),
                                                            pd.concat(sten_f, axis=1).max(axis=1))
    return {"pooled over segments (segment-level model)": pooled_out, "patient level": patient, "per segment": out}


def trajectory(b, f, has_b=None, has_f=None):
    """Plaque amount at BL and FU -> one of TRAJECTORIES, "missing" if either is. Plaque is present
    when the amount is > 0, or when has_b / has_f (e.g. the extent, for a stenosis-sum amount) is."""
    hb = (b > 0) if has_b is None else (has_b > 0)
    hf = (f > 0) if has_f is None else (has_f > 0)
    ok = b.notna() & f.notna()
    labels = np.select([ok & ~hb & ~hf, ok & ~hb & hf, ok & hb & (f == b), ok & hb & (f > b), ok & hb & (f < b)],
                       TRAJECTORIES, default="missing")
    return pd.Series(labels, index=b.index)


def group_sizes(t):
    n = int((t != "missing").sum())
    out = {g: {"n": helpers.count_of((t == g).sum(), n), "pct": helpers.pct((t == g).sum(), n)} for g in TRAJECTORIES}
    out["missing"] = {"n": helpers.count((t == "missing").sum()), "pct": None}
    return out


def plaque_trajectories(B, F, binary):
    """Patients (and segments) as no plaque -> no plaque / -> plaque, or plaque -> same / more / less."""
    patient = {}
    for name, c in [("extent: SIS (number of segments with plaque)", "ct_cag_sis"),
                    ("burden: SSS (summed stenosis grades)", "ct_cag_sss")] + \
                   [(f"{v.upper()} extent: {v} SIS", f"ct_cag_{v}_sis") for v in VESSELS]:
        if c in B and c in F:
            patient[name] = trajectory(helpers.num(B[c]), helpers.num(F[c]))
    plaque_b = [helpers.num(B[f"ct_cag_{s}_plaque_type"]) for s in helpers.SEGMENTS if f"ct_cag_{s}_plaque_type" in B and f"ct_cag_{s}_plaque_type" in F]
    plaque_f = [helpers.num(F[f"ct_cag_{s}_plaque_type"]) for s in helpers.SEGMENTS if f"ct_cag_{s}_plaque_type" in B and f"ct_cag_{s}_plaque_type" in F]
    if plaque_b:
        def n_with_plaque(cols):
            d = pd.concat(cols, axis=1)
            return (d.notna() & ~d.isin(NO_PLAQUE)).sum(axis=1).where(d.notna().any(axis=1))
        patient["extent: segments with plaque, counted from segment plaque types"] = \
            trajectory(n_with_plaque(plaque_b), n_with_plaque(plaque_f))
    out = {"patient level": {name: group_sizes(t) for name, t in patient.items()}}

    main = next(iter(patient.values()), None)  # SIS if present
    if main is not None:
        known = main != "missing"
        for g in TRAJECTORIES[1:2] + TRAJECTORIES[3:]:
            base = ("no plaque" if g.startswith("no plaque") else "plaque") + " ->"
            binary[f"{g} (SIS, among '{base}')"] = flag(main == g, known & main.str.startswith(base))
        preds = {p: helpers.num(B[p]) for p in PREDICTORS if p in B}
        out["BL predictor mean by SIS trajectory group"] = {
            p: {g: helpers.describe(x[main == g]).get("mean") for g in TRAJECTORIES} for p, x in preds.items()}

    # segment level: plaque presence from plaque type, more/less from the stenosis grade
    seg, pooled = {}, []
    for s in helpers.SEGMENTS:
        cols = [f"ct_cag_{s}_plaque_type", f"ct_cag_{s}_stenosis"]
        if not all(c in B and c in F for c in cols):
            continue
        amount = []
        for df in (B, F):
            p, st = helpers.num(df[cols[0]]), helpers.num(df[cols[1]])
            amount.append(pd.Series(np.where(p.isin(NO_PLAQUE), 0, st + 1), index=df.index).where(p.notna()))
        t = trajectory(*amount)
        pooled.append(t)
        seg[s] = {g: v["n"] for g, v in group_sizes(t).items()}
    if pooled:
        out["segment level (more/less = stenosis grade change)"] = {
            "pooled over segments": group_sizes(pd.concat(pooled, ignore_index=True)), "per segment (n)": seg}
    return out


# ---------------------------------------------------------------- outcome definitions per anatomical level

def segment_long(B, F):
    """One row per patient and segment assessed (plaque type and stenosis known) at both visits."""
    rows = []
    for s in helpers.SEGMENTS:
        need = (f"ct_cag_{s}_plaque_type", f"ct_cag_{s}_stenosis")
        if not all(c in B and c in F for c in need):
            continue
        d = pd.DataFrame({"pid": B.index, "seg": s})
        for tag, df in (("b", B), ("f", F)):
            p = helpers.num(df[need[0]]).to_numpy()
            d[f"p{tag}"] = np.where(np.isnan(p), np.nan, (~np.isin(p, NO_PLAQUE)).astype(float))
            d[f"s{tag}"] = helpers.num(df[need[1]]).to_numpy()
            h = [helpers.yes(df[c]).to_numpy() for c in (f"ct_cag_{s}_feat_spotcalc", f"ct_cag_{s}_feat_napring") if c in df]
            d[f"h{tag}"] = np.fmax.reduce(np.vstack(h)) if h else np.nan
        rows.append(d)
    if not rows:
        return None
    long = pd.concat(rows, ignore_index=True)
    return long[long[["pb", "pf", "sb", "sf"]].notna().all(axis=1)]


def unit_outcomes(d, unit, B, F):
    """Candidate outcomes for one anatomical unit (a group of segments), one value per patient.
    Returns progression outcomes, their regression counterparts, continuous changes, BL state and
    trajectory groups."""
    d = d.assign(newp=flag(d.pf == 1, d.pb == 0), lostp=flag(d.pf == 0, d.pb == 1),
                 newh=flag(d.hf == 1, (d.hb == 0) & d.hf.notna()), losth=flag(d.hf == 0, (d.hb == 1) & d.hf.notna()))
    a = d.groupby("pid").agg(eb=("pb", "sum"), ef=("pf", "sum"), bb=("sb", "sum"), bf=("sf", "sum"),
                             mb=("sb", "max"), mf=("sf", "max"), newp=("newp", "max"), lostp=("lostp", "max"),
                             newh=("newh", "max"), losth=("losth", "max"))
    every = pd.Series(True, index=a.index)
    prog = {
        "new plaque in a plaque-free segment": a.newp,
        "plaque-free -> plaque": flag(a.ef > 0, a.eb == 0),
        "extent increase (+1 segment with plaque)": flag(a.ef > a.eb, every),
        "burden increase (sum of stenosis grades)": flag(a.bf > a.bb, every),
        "burden increase >= 2": flag(a.bf - a.bb >= 2, every),
        "max stenosis +1 grade": flag(a.mf > a.mb, every),
        "incident obstructive": flag(a.mf >= OBSTRUCTIVE_GRADE, a.mb < OBSTRUCTIVE_GRADE),
        "new high-risk feature": a.newh,
    }
    reg = {
        "new plaque in a plaque-free segment": a.lostp,
        "plaque-free -> plaque": flag(a.ef == 0, a.eb > 0),
        "extent increase (+1 segment with plaque)": flag(a.ef < a.eb, every),
        "burden increase (sum of stenosis grades)": flag(a.bf < a.bb, every),
        "burden increase >= 2": flag(a.bb - a.bf >= 2, every),
        "max stenosis +1 grade": flag(a.mf < a.mb, every),
        "incident obstructive": flag(a.mf < OBSTRUCTIVE_GRADE, a.mb >= OBSTRUCTIVE_GRADE),
        "new high-risk feature": a.losth,
    }
    plaque_keys = list(prog)[:6]
    prog["any plaque progression"] = pd.concat([prog[k].fillna(0) for k in plaque_keys], axis=1).max(axis=1)
    reg["any plaque progression"] = pd.concat([reg[k].fillna(0) for k in plaque_keys], axis=1).max(axis=1)
    cont = {"change in extent": a.ef - a.eb, "change in burden": a.bf - a.bb, "change in max stenosis": a.mf - a.mb}
    base = {"BL extent": a.eb, "BL burden": a.bb, "BL max stenosis": a.mb}
    traj = {"extent": trajectory(a.eb, a.ef), "burden (presence from extent)": trajectory(a.bb, a.bf, a.eb, a.ef)}
    c = CAC_COLS.get(unit)
    if c and c in B and c in F:
        cb, cf = helpers.num(B[c]).clip(lower=0), helpers.num(F[c]).clip(lower=0)
        ok = cb.notna() & cf.notna()
        dsqrt = np.sqrt(cf) - np.sqrt(cb)
        prog["CAC increase"], reg["CAC increase"] = flag(cf > cb, ok), flag(cf < cb, ok)
        prog["CAC progression (Hokanson)"], reg["CAC progression (Hokanson)"] = flag(dsqrt >= 2.5, ok), flag(dsqrt <= -2.5, ok)
        prog["incident CAC"], reg["incident CAC"] = flag(cf > 0, ok & (cb == 0)), flag(cf == 0, ok & (cb > 0))
        cont["change in sqrt CAC"] = dsqrt
    return prog, reg, cont, base, traj


def icc(y):
    """One-way ANOVA intra-class correlation of a 0/1 outcome within patients."""
    y = y.dropna()
    g = y.groupby(level=-1)
    n_i, p_i = g.size(), g.mean()
    k, n = len(n_i), len(y)
    if k < 2 or n - k < 1:
        return None
    p = y.mean()
    n0 = (n - (n_i ** 2).sum() / n) / (k - 1)
    msb = (n_i * (p_i - p) ** 2).sum() / (k - 1)
    msw = (n_i * p_i * (1 - p_i)).sum() / (n - k)
    den = msb + (n0 - 1) * msw
    return (msb - msw) / den if den > 0 else None


def auc(x, y):
    d = pd.concat([x, y], axis=1, keys=["x", "y"]).dropna()
    n1 = int((d.y == 1).sum())
    n0 = len(d) - n1
    if min(n1, n0) < helpers.MIN_CELL:
        return None
    r = d.x.rank()
    return (r[d.y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def kappa(a, b):
    d = pd.concat([a, b], axis=1, keys=["a", "b"]).dropna()
    if len(d) < helpers.MIN_CELL:
        return None
    po = (d.a == d.b).mean()
    pe = d.a.mean() * d.b.mean() + (1 - d.a.mean()) * (1 - d.b.mean())
    return (po - pe) / (1 - pe) if pe < 1 else None


def cell(y):
    v = y.dropna()
    k, n = int(v.sum()), len(v)
    p = helpers.pct(k, n)
    return f"{helpers.count_of(k, n)}/{helpers.count(n)}" + (f" ({p}%)" if isinstance(p, float) else "")


def by_patient(x, index):
    """A per-patient series spread onto a (unit, patient) index."""
    return pd.Series(x.reindex(index.get_level_values(-1)).to_numpy(), index=index)


def rate_by(outcomes, labels):
    """Event % of each outcome per label group (labels on the same index as the outcomes)."""
    groups = sorted(labels.dropna().unique(), key=lambda g: order(str(g)))
    out = {}
    for o, y in outcomes.items():
        d = pd.concat([y, labels.reindex(y.index)], axis=1, keys=["y", "g"]).dropna()
        out[o] = {str(g): cell(d.y[d.g == g]) for g in groups}
    return out


def level_stats(units, long, B, F, years, tree):
    res = {u: unit_outcomes(long[long.seg.isin(segs)], u, B, F) for u, segs in units.items()}
    outcomes = list(dict.fromkeys(k for r in res.values() for k in r[0]))

    def pool(part, k):
        parts = {u: r[part][k] for u, r in res.items() if k in r[part]}
        return pd.concat(parts, names=["unit", "pid"]) if parts else None

    P, R = {o: pool(0, o) for o in outcomes}, {o: pool(1, o) for o in outcomes}
    multi = len(units) > 1
    summary = {}
    for o in outcomes:
        v, r = P[o].dropna(), R[o].dropna()
        k, n, rk = int(v.sum()), len(v), int(r.sum())
        ic = icc(P[o]) if multi else None
        n_pat = v.index.get_level_values(-1).nunique()
        summary[o] = {"n units": helpers.count(n), "events": helpers.count_of(k, n), "pct": helpers.pct(k, n),
                      "regression events": helpers.count_of(rk, len(r)), "regression pct": helpers.pct(rk, len(r)),
                      "progression : regression": round(k / rk, 2) if min(k, rk) >= helpers.MIN_CELL else None,
                      "patients with event": helpers.count_of(v[v == 1].index.get_level_values(-1).nunique(), n_pat),
                      "ICC within patient": ic,
                      "design effect": 1 + (n / max(v.index.get_level_values(-1).nunique(), 1) - 1) * ic if ic is not None else None,
                      "max predictors at 10 EPV": min(k, n - k) // 10 if min(k, n - k) >= helpers.MIN_CELL else 0}
    out = {"units (segments in each)": {u: ", ".join(s) for u, s in units.items()},
           "outcome summary (all units pooled)": summary}
    if multi:
        out["events / n (%) per unit"] = {u: {o: cell(r[0][o]) if o in r[0] else "" for o in outcomes}
                                          for u, r in res.items()}
    out["agreement between outcomes (Cohen's kappa)"] = {o1: {o2: kappa(P[o1], P[o2]) for o2 in outcomes} for o1 in outcomes}
    max_b, ext_b = pool(3, "BL max stenosis"), pool(3, "BL extent")
    out["event % by BL max stenosis grade (ceiling/floor)"] = rate_by(P, max_b.map(key))
    out["event % by BL plaque"] = rate_by(P, pd.Series(np.where(ext_b > 0, "plaque at BL", "no plaque at BL"), index=ext_b.index))
    if years.notna().sum() >= 3 * helpers.MIN_CELL:
        tert = pd.qcut(years, 3, labels=["1 short", "2 middle", "3 long"]).astype(object)
        out["event % by follow-up interval tertile (should rise with time)"] = {
            o: rate_by({o: y}, by_patient(tert, y.index))[o] for o, y in P.items()}
    preds = {p: helpers.num(B[p]) for p in AUC_PREDICTORS if p in B}
    preds["follow-up years"] = years
    out["AUC of single BL predictors (0.5 = no signal)"] = {
        o: {**{b: auc(pool(3, b), y) for b in ("BL extent", "BL burden", "BL max stenosis")},
            **{p: auc(by_patient(x, y.index), y) for p, x in preds.items()}} for o, y in P.items()}
    changes = {}
    for c in dict.fromkeys(k for r in res.values() for k in r[2]):
        x = pool(2, c).dropna()
        changes[c] = {**helpers.describe(x), "pct zero": helpers.pct((x == 0).sum(), len(x)), "pct negative": helpers.pct((x < 0).sum(), len(x))}
    out["continuous change (zero-inflation, skew)"] = changes
    out["trajectory groups (pooled)"] = {t: group_sizes(pool(4, t)) for t in res[next(iter(res))][4]}
    if tree is not None:
        cond = {}
        for u, r in res.items():
            cond[u] = {}
            for o in outcomes:
                if o not in r[0] or o not in tree:
                    cond[u][o] = None
                    continue
                d = pd.concat([tree[o], r[0][o]], axis=1, keys=["t", "y"]).dropna()
                d = d[d.t == 1]
                cond[u][o] = helpers.pct(d.y.sum(), len(d))
        out["% of whole-tree events that occur in this unit"] = cond
    return out


def score_consistency(long, B, F):
    """Do extent/burden summed from the segments reproduce the recorded SIS/SSS? (checks the coding)"""
    out = {}
    pairs = [("tree", helpers.SEGMENTS, "")] + [(v, LEVELS["vessel"][v.upper()], f"{v}_") for v in VESSELS]
    lad = LEVELS["vessel"]["LAD"]  # which segments do the recorded LAD/CX scores include?
    pairs += [("lad+lm", ("lm",) + lad, "lad_"), ("lad+im", lad + ("im",), "lad_"), ("lad+lm+im", ("lm",) + lad + ("im",), "lad_"),
              ("cx+im", LEVELS["vessel"]["CX"] + ("im",), "cx_")]
    for label, segs, prefix in pairs:
        d = long[long.seg.isin(segs)].groupby("pid")
        for measure, col_b, col_f, rec in (("extent", "pb", "pf", "sis"), ("burden", "sb", "sf", "sss")):
            c = f"ct_cag_{prefix}{rec}"
            for tag, df, src in (("BL", B, col_b), ("FU", F, col_f)):
                if c not in df:
                    continue
                derived = d[src].sum()
                both = pd.concat([derived, helpers.num(df[c]).reindex(derived.index)], axis=1, keys=["d", "r"]).dropna()
                if len(both) < helpers.MIN_CELL:
                    continue
                out[f"{label} {measure} vs {c} ({tag})"] = {
                    "n": len(both), "Spearman rho": both.rank().corr().iloc[0, 1],
                    "pct exactly equal": helpers.pct((both.d == both.r).sum(), len(both))}
    return out


def outcome_levels(B, F, years):
    long = segment_long(B, F)
    if long is None or long.empty:
        return {"note": "segment plaque type / stenosis columns missing"}
    out = {"how to read": {
        "levels": "segment -> position (proximal/mid/distal/side branch) -> vessel -> whole tree; "
                  "each unit counts only segments assessed at both visits",
        "regression": "the opposite change (plaque or stenosis decreasing); mostly reader variability, "
                      "so a high progression:regression ratio means more signal than noise",
        "ICC / design effect": "how much events cluster within patients at sub-patient levels; "
                               "inflates the variance, so the effective sample is n units / design effect",
        "EPV": "max predictors at 10 events per variable, ignoring clustering",
        "OBSTRUCTIVE_GRADE": OBSTRUCTIVE_GRADE}}
    tree = level_stats(LEVELS["tree"], long, B, F, years, None)
    tree_prog = unit_outcomes(long, "whole tree", B, F)[0]
    for name in ("segment", "position", "vessel"):
        out[f"level: {name}"] = level_stats(LEVELS[name], long, B, F, years, tree_prog)
    out["level: whole tree"] = tree
    out["derived vs recorded scores (coding check)"] = score_consistency(long, B, F)
    return out


# ---------------------------------------------------------------- chosen design: plaque-free artery trunks

def artery_design(B, F, years):
    """The thesis design: LAD / CX / RCA trunks (no side branches) that are plaque-free at baseline,
    with the LM also plaque-free upstream of the LAD and CX; outcome = new plaque anywhere in the trunk."""
    if not all(f"ct_cag_{s}_stenosis" in B and f"ct_cag_{s}_stenosis" in F for t in TRUNKS_STATS.values() for s in t):
        return {"note": "trunk stenosis columns missing"}
    lm_free = helpers.num(B["ct_cag_lm_stenosis"]) == 0 if "ct_cag_lm_stenosis" in B else pd.Series(False, index=B.index)
    plaque_bl = pd.concat([helpers.num(B[c]) >= 1 for c in (f"ct_cag_{s}_stenosis" for s in helpers.SEGMENTS) if c in B], axis=1)
    preds = {p: helpers.num(B[p]) for p in DESIGN_PREDICTORS if p in B}
    if "tot_cholesterol" in B and "hdl" in B:
        preds["non-HDL cholesterol"] = helpers.num(B["tot_cholesterol"]) - helpers.num(B["hdl"])
    if "ct_cacs_sum" in B:
        preds["log(1 + total calcium)"] = np.log1p(helpers.num(B["ct_cacs_sum"]).clip(lower=0))
    preds["segments with plaque elsewhere"] = plaque_bl.sum(axis=1).where(plaque_bl.notna().any(axis=1))
    preds["follow-up years"] = years

    out = {"definition": {
        "units": "; ".join(f"{a}: {', '.join(s)}" for a, s in TRUNKS_STATS.items()),
        "eligible": "all trunk segments evaluable and 'none' at baseline; for LAD and CX also LM 'none'",
        "outcome": "any trunk segment minimal or worse at follow-up (unknown if no plaque seen and a segment is unevaluable)"}}
    flow, outcomes, where, calcium, auc_tab, tert_tab = {}, {}, {}, {}, {}, {}
    events = {}
    variants = list(TRUNKS_STATS) + ["RCA (also LM plaque-free)"]
    for name in variants:
        art = name.split(" ")[0]
        segs = TRUNKS_STATS[art]
        sb = pd.concat([helpers.num(B[f"ct_cag_{s}_stenosis"]) for s in segs], axis=1, keys=segs)
        sf = pd.concat([helpers.num(F[f"ct_cag_{s}_stenosis"]) for s in segs], axis=1, keys=segs)
        evaluable = sb.notna().all(axis=1)
        free = evaluable & (sb == 0).all(axis=1)
        needs_lm = art != "RCA" or "LM" in name
        eligible = free & lm_free if needs_lm else free
        complete_fu = sf.notna().all(axis=1)

        def outcome(threshold):
            hit = (sf >= threshold).any(axis=1)
            return flag(hit, eligible & (hit | complete_fu))

        ev = outcome(1)
        flow[name] = {"patients": helpers.count(len(B)), "trunk read at BL": helpers.count(sb.notna().any(axis=1).sum()),
                      "all trunk segments evaluable at BL": helpers.count(evaluable.sum()),
                      "trunk plaque-free at BL": helpers.count(free.sum()),
                      "and LM plaque-free": helpers.count(eligible.sum()) if needs_lm else "not required",
                      "eligible": helpers.count(eligible.sum()), "outcome known at FU": helpers.count(ev.notna().sum())}
        outcomes[name] = {"new plaque (>= minimal)": cell(ev), "new plaque >= mild": cell(outcome(2)),
                          "new obstructive (>= moderate)": cell(outcome(OBSTRUCTIVE_GRADE))}
        lost = flag((sf == 0).all(axis=1), evaluable & (sb >= 1).any(axis=1) & complete_fu & (lm_free if needs_lm else True))
        outcomes[name]["opposite: trunk plaque at BL -> none at FU (noise check)"] = cell(lost)
        hit_any = ev == 1
        where[name] = {s: cell(flag(sf[s] >= 1, hit_any & sf[s].notna())) for s in segs}
        where[name]["plaque in more than one trunk segment"] = cell(flag((sf >= 1).sum(axis=1) > 1, hit_any))
        c = CAC_COLS[art]
        if c in B and c in F:
            cb, cf = helpers.num(B[c]), helpers.num(F[c])
            calcium[name] = {"eligible with vessel calcium 0 at BL": helpers.count((eligible & (cb == 0)).sum()),
                             "eligible but vessel calcium > 0 at BL (plaque missed?)": helpers.count((eligible & (cb > 0)).sum()),
                             "new calcium (0 -> > 0) among eligible": cell(flag(cf > 0, eligible & (cb == 0) & cf.notna())),
                             "new plaque if also calcium 0 at BL (combined definition)": cell(ev.where(cb == 0))}
        auc_tab[name] = {p: auc(x, ev) for p, x in preds.items()}
        if years.notna().sum() >= 3 * helpers.MIN_CELL:
            tert = pd.qcut(years, 3, labels=["1 short", "2 middle", "3 long"]).astype(object)
            tert_tab[name] = {g: cell(ev[tert == g]) for g in ("1 short", "2 middle", "3 long")}
        if name in TRUNKS_STATS:
            events[name] = ev

    pooled = pd.concat(events, names=["artery", "pid"])
    v = pooled.dropna()
    ic = icc(pooled)
    n_pat = v.index.get_level_values(-1).nunique()
    out["eligibility flow per artery"] = flow
    out["outcomes per artery"] = outcomes
    out["pooled LAD + CX + RCA"] = {
        "eligible arteries with known outcome": helpers.count(len(v)), "new plaque": cell(v),
        "patients contributing": helpers.count(n_pat),
        "patients with an event": helpers.count_of(v[v == 1].index.get_level_values(-1).nunique(), n_pat),
        "ICC within patient": ic, "design effect": 1 + (len(v) / max(n_pat, 1) - 1) * ic if ic is not None else None,
        "max predictors at 10 events per predictor (ignoring clustering)": int(min(v.sum(), len(v) - v.sum()) // 10)}
    per_patient = v.groupby(level=-1).size()
    out["eligible arteries per patient"] = levels(per_patient.reindex(B.index, fill_value=0))
    out["where the new plaque appeared (among arteries with an event)"] = where
    out["calcium check per artery"] = calcium
    out["AUC of single BL predictors for new plaque (0.5 = no signal)"] = auc_tab
    if tert_tab:
        out["new plaque by follow-up tertile (should rise with time)"] = tert_tab
    if "rand_group" in F:
        groups = F["rand_group"].map(key)
        out["new plaque by randomisation group (pooled)"] = {
            g: cell(pooled[pooled.index.get_level_values(-1).isin(groups.index[groups == g])])
            for g in sorted(groups.unique(), key=order)}
    return out


def worst_category(df):
    flags = {c: helpers.yes(df[f"ct_cag_{c}"]) for c in CATEGORIES if f"ct_cag_{c}" in df}
    if not flags:
        return None
    worst = pd.Series(np.nan, index=df.index, dtype=object)
    for c in CATEGORIES:
        if c in flags:
            worst[flags[c] == 1] = c
    return worst


def categories(B, F, binary):
    wb, wf = worst_category(B), worst_category(F)
    if wb is None or wf is None:
        return {"note": "ct_cag_none ... ct_cag_occlusion missing"}
    ob = flag(wb.isin(OBSTRUCTIVE), wb.notna())
    of = flag(wf.isin(OBSTRUCTIVE), wf.notna())
    binary["incident_obstructive_cad"] = flag(of == 1, (ob == 0) & of.notna())
    order = [c for c in CATEGORIES] + ["missing"]
    rank = {c: i for i, c in enumerate(CATEGORIES)}
    binary["worst_category_worsened"] = flag(wf.map(rank) > wb.map(rank), wb.notna() & wf.notna())
    t = crosstab(wb, wf, allow_text=True)
    return {"worst stenosis category BL -> FU (highest flag set)": {
                r: {c: t[r].get(c, 0) for c in order} for r in order if r in t},
            "obstructive (moderate+) at BL": frac(ob), "obstructive at FU": frac(of),
            "incident obstructive CAD": frac(binary["incident_obstructive_cad"]),
            "worst category worsened": frac(binary["worst_category_worsened"])}


def events(B, F, binary):
    out, hard = {}, []
    for c in EVENT_COLS:
        if c not in B or c not in F:
            continue
        b, f = helpers.yes(B[c]), helpers.yes(F[c])
        new = flag(f == 1, (b == 0) & f.notna())
        binary[f"incident {c}"] = new
        if c in HARD_EVENT_COLS:
            hard.append(new)
        out[c] = {"BL -> FU": crosstab(b, f), "incident (no at BL, yes at FU)": frac(new),
                  "yes at BL, no at FU (data check)": helpers.count(((b == 1) & (f == 0)).sum())}
    if hard:
        binary["incident hard composite (MI/revasc/stent/CABG)"] = pd.concat(hard, axis=1).max(axis=1)
        out["incident hard composite (MI/revasc/stent/CABG)"] = frac(binary["incident hard composite (MI/revasc/stent/CABG)"])
    out["FU-only history (cannot separate new from pre-existing)"] = {
        c: levels(F[c]) for c in FU_ONLY_HISTORY if c in F}
    ae = {c: levels(F[c]) for c in ("ae_serious", "ae_grade", "ae_criteria", "ae_intervention_related",
                                    "ae_outcome_status") if c in F}
    if ae:
        out["adverse events (trial, FU)"] = ae
    return out


def medication(B, F):
    out = {c: crosstab(helpers.yes(B[c]), helpers.yes(F[c])) for c in MEDS_BOTH if c in B and c in F}
    out["FU only"] = {c: levels(F[c]) for c in MEDS_FU_ONLY if c in F}
    return out


def lipid_change(B, F):
    if "med_lipid_lowering_any" not in B or "med_lipid_lowering_any" not in F:
        return None
    b, f = helpers.yes(B["med_lipid_lowering_any"]), helpers.yes(F["med_lipid_lowering_any"])
    labels = np.select([(b == 0) & (f == 0), (b == 0) & (f == 1), (b == 1) & (f == 0), (b == 1) & (f == 1)],
                       ["never", "started", "stopped", "continued"], default="missing")
    return pd.Series(labels, index=B.index)


def stratified(strata, cont, binary, B, years):
    """Outcomes per group, plus what differs between the groups at BL (follow-up time, risk factors,
    which variables were collected) - a group difference in outcome may come from these."""
    missing_cols = [c for c in PREDICTORS + EVENT_COLS + tuple(f"ct_cag_{c}" for c in CATEGORIES) if c in B]
    out = {}
    for sname, groups in strata.items():
        if groups is None:
            continue
        groups = groups.map(key)
        gs = sorted(groups.unique(), key=order)
        out[sname] = {
            "group sizes": levels(groups, allow_text=True),
            "follow-up years": {g: helpers.describe(years[groups == g]) for g in gs},
            "BL predictor mean": {p: {g: helpers.describe(helpers.num(B[p])[groups == g]).get("mean") for g in gs}
                                  for p in PREDICTORS if p in B},
            "% missing at BL (were variables collected in every group?)": {
                c: {g: helpers.pct(B[c][groups == g].isna().sum(), (groups == g).sum()) for g in gs} for c in missing_cols},
            "binary outcomes (% events)": {o: {g: frac(y[groups == g])["pct"] for g in sorted(groups.unique())}
                                           for o, y in binary.items()},
            "continuous outcomes (median)": {o: {g: helpers.describe(cont[o][groups == g]).get("median", f"<{helpers.MIN_CELL}")
                                                 for g in sorted(groups.unique())}
                                             for o in KEY_CONTINUOUS if o in cont},
        }
    return out


def smd(a, b):
    a, b = a.dropna(), b.dropna()
    if len(a) < helpers.MIN_CELL or len(b) < helpers.MIN_CELL:
        return None
    sd = np.sqrt((a.var() + b.var()) / 2)
    return (a.mean() - b.mean()) / sd if sd > 0 else None


def associations(B, cont, binary):
    preds = {p: helpers.num(B[p]) for p in PREDICTORS if p in B}
    spearman, by_outcome = {}, {}
    for o in KEY_CONTINUOUS:
        if o not in cont:
            continue
        spearman[o] = {}
        for p, x in preds.items():
            d = pd.concat([x, cont[o]], axis=1).dropna()
            spearman[o][p] = d.rank().corr().iloc[0, 1] if len(d) >= helpers.MIN_CELL else None
    for o, y in binary.items():
        by_outcome[o] = {p: smd(x[y == 1], x[y == 0]) for p, x in preds.items()}
    return {"Spearman rho, BL predictor vs continuous outcome": spearman,
            "standardised mean difference of BL predictor, events vs non-events": by_outcome}


def feasibility(binary, cont, B):
    rows = {}
    for o, y in binary.items():
        valid = y.dropna()
        k, n = int(valid.sum()), len(valid)
        minority = min(k, n - k)
        rows[o] = {"n": helpers.count(n), "events": helpers.count_of(k, n), "pct": helpers.pct(k, n),
                   "max predictors at 10 EPV": minority // 10 if minority >= helpers.MIN_CELL else 0,
                   "max predictors at 20 EPV": minority // 20 if minority >= helpers.MIN_CELL else 0}
    present = [p for p in PREDICTORS if p in B]
    complete = B[present].notna().all(axis=1) if present else pd.Series(False, index=B.index)
    usable = [p for p in present if B[p].isna().mean() < 0.2]
    complete_usable = B[usable].notna().all(axis=1) if usable else pd.Series(False, index=B.index)
    return {"binary outcomes": rows,
            "continuous outcomes (n available)": {o: helpers.count(cont[o].notna().sum()) for o in cont},
            "BL predictors (paired patients)": {
                "predictors present": len(present), "predictors absent": ", ".join(p for p in PREDICTORS if p not in B) or "none",
                "complete cases on all present predictors": helpers.count(complete.sum()),
                "predictors with >= 20% missing": ", ".join(p for p in present if p not in usable) or "none",
                "complete cases on predictors with < 20% missing": helpers.count(complete_usable.sum()),
                "missing per predictor": {p: helpers.count_of(B[p].isna().sum(), len(B)) for p in present}}}


def attrition(bl, paired_ids):
    has_fu = pd.Series(bl.index.isin(paired_ids), index=bl.index)
    out = {}
    for p in PREDICTORS:
        if p not in bl:
            continue
        x = helpers.num(bl[p])
        out[p] = {"with FU: mean": helpers.describe(x[has_fu]).get("mean"), "without FU: mean": helpers.describe(x[~has_fu]).get("mean"),
                  "SMD": smd(x[has_fu], x[~has_fu])}
    return out


def quality(B, F):
    out = {"BL": {c: levels(B[c]) for c in QUALITY_BL if c in B},
           "FU": {c: levels(F[c]) for c in QUALITY_FU if c in F}}
    for v in VESSELS:
        for c in [f"ct_cag_{v}_uneval"] + [f"ct_cag_{v}_uneval_{r}" for r in ("contrast", "scanfield", "pm", "noise")]:
            if c in F:
                out["FU"][c] = levels(F[c])
            if c in B:
                out["BL"][c] = levels(B[c])
    if "ct_cag_eval_n" in B:
        out["BL"]["ct_cag_eval_n (evaluable segments)"] = helpers.describe(B["ct_cag_eval_n"])
    return out


# ---------------------------------------------------------------- output

def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (float, np.floating)):
        return None if not np.isfinite(o) else round(float(o), 4)
    return o


def scalar(v):
    return not isinstance(v, dict)


def fmt(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.3g}" if abs(v) < 1e4 else f"{v:.0f}"
    return str(v)


def render(obj, depth, lines):
    flat = {k: v for k, v in obj.items() if scalar(v)}
    if flat:
        lines += ["| | |", "|---|---|"] + [f"| {k} | {fmt(v)} |" for k, v in flat.items()] + [""]
    for k, v in obj.items():
        if scalar(v):
            continue
        lines.append(f"{'#' * min(depth, 6)} {k}\n")
        rows = list(v.values())
        if rows and all(isinstance(r, dict) and all(scalar(x) for x in r.values()) and r.keys() == rows[0].keys()
                        for r in rows):  # rows sharing the same columns -> one table
            cols = list(rows[0])
            lines += ["| | " + " | ".join(map(str, cols)) + " |", "|---" * (len(cols) + 1) + "|"]
            lines += [f"| {r} | " + " | ".join(fmt(v[r].get(c)) for c in cols) + " |" for r in v] + [""]
        else:
            render(v, depth + 1, lines)


def main_stats():
    ap = argparse.ArgumentParser(description=DOC_STATS.split("\n\n")[0])
    ap.add_argument("--bl", default=helpers.BL_PATH, help="baseline data file (default BL_PATH)")
    ap.add_argument("--fu", default=helpers.FU_PATH, help="follow-up data file (default FU_PATH)")
    ap.add_argument("--out", default=helpers.OUT_DIR, help="folder for the aggregate results (default OUT_DIR)")
    ap.add_argument("--monthfirst", action="store_true", help="text dates are mm/dd (default dd/mm)")
    args = ap.parse_args()
    for name, path in (("BL_PATH", args.bl), ("FU_PATH", args.fu)):
        if not Path(path).is_file():
            raise SystemExit(f"{name} not found: {path} (set it at the top of {Path(__file__).name})")
    dayfirst = not args.monthfirst

    (bl_raw, decoded_bl), (fu_raw, decoded_fu) = decode_segments(helpers.load(args.bl)), decode_segments(helpers.load(args.fu))
    for name, df in (("BL", bl_raw), ("FU", fu_raw)):
        if "study_id" not in df:
            raise SystemExit(f"{name} file has no study_id column")
    columns_bl, values_bl = column_summary(bl_raw, dayfirst)
    columns_fu, values_fu = column_summary(fu_raw, dayfirst)

    dup_bl, dup_fu = int(bl_raw["study_id"].duplicated().sum()), int(fu_raw["study_id"].duplicated().sum())
    bl = bl_raw.drop_duplicates("study_id").set_index("study_id")
    fu = fu_raw.drop_duplicates("study_id").set_index("study_id")
    ids = bl.index.intersection(fu.index)
    B, F = bl.loc[ids], fu.loc[ids]
    if "scandate" in B and "scandate" in F:
        years = (dates(F["scandate"], dayfirst) - dates(B["scandate"], dayfirst)).dt.days / 365.25
    else:
        years = pd.Series(np.nan, index=ids)

    cont, binary = {}, {}
    sections = {
        "1. Cohort and follow-up": cohort(bl, fu, B, F, years, dup_bl, dup_fu),
        "3. Coronary calcium (CAC) progression": cac(B, F, years, cont, binary),
        "4. Segment involvement / stenosis / plaque-type scores": scores(B, F, years, cont, binary),
        "5. Segment-level stenosis, plaque and high-risk features": {
            "text labels decoded (BL)": decoded_bl, "text labels decoded (FU)": decoded_fu,
            **segments(B, F, cont, binary)},
        "6. Plaque trajectory groups (none->none, none->plaque, plaque->same/more/less)": plaque_trajectories(B, F, binary),
        "0. Chosen design: plaque-free LAD / CX / RCA trunks, new plaque anywhere in the trunk": artery_design(B, F, years),
        "7. Outcome definitions by anatomical level (segment, position, vessel, whole tree)": outcome_levels(B, F, years),
        "8. Patient-level stenosis category": categories(B, F, binary),
        "9. Clinical events between the scans": events(B, F, binary),
        "10. Medication BL -> FU": medication(B, F),
    }
    sten_bl = [c for c in (f"ct_cag_{s}_stenosis" for s in helpers.SEGMENTS) if c in B]
    read_bl = pd.Series(np.where(B[sten_bl].notna().any(axis=1), "read", "not read"), index=B.index) if sten_bl else None
    scan_year = dates(B["scandate"], dayfirst).dt.year if "scandate" in B else None
    strata = {"rand_group (FU)": col(F, "rand_group"), "lipid-lowering BL -> FU": lipid_change(B, F),
              "male (BL)": col(B, "male"), "BL segment reads present": read_bl, "BL scan year": scan_year}
    sections["2. Outcome feasibility (events and events-per-variable)"] = feasibility(binary, cont, B)
    sections["11. Outcomes by randomisation group, lipid-lowering change and sex"] = stratified(strata, cont, binary, B, years)
    sections["12. Baseline predictor vs outcome associations"] = associations(B, cont, binary)
    sections["13. Loss to follow-up: BL characteristics with vs without FU"] = attrition(bl, ids)
    sections["14. Image quality and evaluability (paired patients)"] = quality(B, F)
    sections = dict(sorted(sections.items(), key=lambda kv: int(kv[0].split(".")[0])))
    stats = clean({"settings": {"MIN_CELL": helpers.MIN_CELL, "MAX_LEVELS": MAX_LEVELS, "NO_PLAQUE": list(NO_PLAQUE),
                                "dayfirst": dayfirst},
                   **sections,
                   "15. Value counts per column": {"BL": values_bl, "FU": values_fu}})

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    lines = ["# CGPS outcome statistics\n",
             f"Aggregates only. Counts 1-{helpers.MIN_CELL - 1} are shown as <{helpers.MIN_CELL}. "
             "Per-column summaries are in columns_bl.csv / columns_fu.csv, value counts in stats.json.\n"]
    render({k: v for k, v in stats.items() if not k.startswith("15.")}, 2, lines)
    written = [out / "report.md", out / "stats.json", out / "columns_bl.csv", out / "columns_fu.csv"]
    written[0].write_text("\n".join(lines))
    written[1].write_text(json.dumps(stats, indent=1, ensure_ascii=False))
    pd.DataFrame(clean(columns_bl)).to_csv(written[2], index=False)
    pd.DataFrame(clean(columns_fu)).to_csv(written[3], index=False)
    print("wrote (aggregates only):")
    for p in written:
        print(f"  {p}")


# ====================================================================================================
# clean_count: was CGPS_data/clean_baseline_count.py
# ====================================================================================================

DOC_CLEAN_COUNT = """How many scans are left in the clean-baseline cohort (BL ct_cag_sis == 0 and ct_cag_sss == 0).

    python CGPS_data/thesis_final/data_chapter.py clean_count [--bl BL_FILE] [--fu FU_FILE] [--out FILE]

Uses BL_PATH / FU_PATH of helpers.py (Kit's corrected files of 2026-12-07) unless
overridden. Aggregate counts only (small counts suppressed as in data_chapter.py (stats)), printed and written
as a markdown table to OUT_FILE (copy it to CGPS_data/clean_baseline.md, like report.md and
plaque_location.md).

SSS is the current ct_cag_sss of the new spreadsheets (not ct_cag_sss_old); the old one is only
compared. In the new BL file unread segments are filled with "none" (ct_cag_na_to_none_n), so a
scan counts as read from ct_cag_visual_read; read_at_bl() falls back to "any segment stenosis
recorded" for the old tables without that column. The cohort is split by it.
"""


OUT_FILE = str(Path(OUT_DIR) / "clean_baseline.md")


def read_at_bl(bl):
    """True where a reader visually read the BL scan."""
    if "ct_cag_visual_read" in bl:
        return yes(bl["ct_cag_visual_read"]) == 1
    seg_cols = [f"ct_cag_{s}_stenosis" for s in SEGMENTS if f"ct_cag_{s}_stenosis" in bl]
    return bl[seg_cols].notna().any(axis=1)


def main_clean_count():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bl", default=BL_PATH)
    ap.add_argument("--fu", default=FU_PATH)
    ap.add_argument("--out", default=OUT_FILE, help="markdown file for the counts")
    args = ap.parse_args()

    bl = load(args.bl)
    sis, sss = num(bl["ct_cag_sis"]), num(bl["ct_cag_sss"])
    read = read_at_bl(bl)

    clean = (sis == 0) & (sss == 0)
    rows = [
        ("BL patients", len(bl)),
        ("BL scan visually read" + ("" if "ct_cag_visual_read" in bl else " (any segment read)"), read.sum()),
        ("SIS and SSS both recorded", (sis.notna() & sss.notna()).sum()),
        ("clean baseline (SIS == 0 and SSS == 0)", clean.sum()),
        ("  read at BL", (clean & read).sum()),
        ("  not read at BL (0 may mean 'not read')", (clean & ~read).sum()),
        ("SIS == 0 but SSS != 0 (inconsistent)", ((sis == 0) & sss.notna() & (sss != 0)).sum()),
        ("SSS == 0 but SIS != 0 (inconsistent)", ((sss == 0) & sis.notna() & (sis != 0)).sum()),
    ]
    if "ct_cag_na_to_none_n" in bl:
        filled = num(bl["ct_cag_na_to_none_n"]) > 0
        rows += [("clean, read, with segments filled NA -> none", (clean & read & filled).sum())]
    if "ct_cag_sss_old" in bl:
        sss_old = num(bl["ct_cag_sss_old"])
        clean_old = (sis == 0) & (sss_old == 0)
        rows += [
            ("clean with ct_cag_sss_old instead", clean_old.sum()),
            ("  clean with new SSS only", (clean & ~clean_old).sum()),
            ("  clean with old SSS only", (clean_old & ~clean).sum()),
        ]

    if args.fu:
        fu_ids = set(load(args.fu)["study_id"].dropna())
        in_fu = bl["study_id"].isin(fu_ids)
        rows += [
            ("clean baseline with a FU scan", (clean & in_fu).sum()),
            ("  read at BL and a FU scan", (clean & read & in_fu).sum()),
        ]

    lines = ["# Clean-baseline cohort (BL ct_cag_sis == 0 and ct_cag_sss == 0)", "",
             "Aggregates only; small counts suppressed as in cgps_stats.py. SSS is the new ct_cag_sss; "
             "read at BL = ct_cag_visual_read.", "", "|  | patients |", "|---|---|"]
    lines += [f"| {name.strip() if not name.startswith('  ') else '&nbsp;&nbsp;' + name.strip()} | {count(n)} |"
              for name, n in rows]
    text = "\n".join(lines) + "\n"
    print(text)
    out = Path(args.out).expanduser()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text)
    print(f"wrote {out}")


# ====================================================================================================
# clean_location: was CGPS_data/clean_baseline_plaque_location.py
# ====================================================================================================

DOC_CLEAN_LOCATION = """Where does plaque appear at FU in patients with a clean baseline (BL ct_cag_sis == 0 and ct_cag_sss == 0)?

    python CGPS_data/thesis_final/data_chapter.py clean_location [--bl BL_FILE] [--fu FU_FILE]

Uses BL_PATH / FU_PATH from data_chapter.py (stats) unless overridden. Prints aggregate tables only (small
counts suppressed as in data_chapter.py (stats)); nothing is written to disk.

Developed plaque: FU ct_cag_sis > 0. A segment has plaque at FU when its decoded stenosis is minimal
or worse. Segments are grouped into LM, the three trunks (TRUNKS) and the side
branches. Tables:
1. cohort: clean baseline, paired with FU, developed plaque;
2. share of all FU plaque segments (and of the summed stenosis grades) in each unit;
3. share of the patients who developed plaque that have plaque in each unit (adds up to > 100 %),
   and how many have plaque only outside the three trunks;
4. worst FU stenosis grade per trunk (max over its proximal, mid and distal segment) among all
   clean-baseline patients. One table only, with severe and occlusion merged: separate tables per
   grouping would let a suppressed cell be worked out by subtraction. The groupings considered for
   the ordinal outcome (none / minimal / mild / >= moderate, none / minimal / >= mild) are sums of
   its columns. Each plaque grade also gets its % of the trunks with plaque;
5. FU grade of the new plaque in the three trunks only (LM and side branches left out): per patient
   with plaque in at least one trunk (worst grade over the trunk segments) and per trunk plaque
   segment, as n and %.
Everything is shown for the whole clean cohort and for the part read at BL (ct_cag_visual_read; unread
BL segments are filled with "none", see data_chapter.py (clean_count)). SSS is the new ct_cag_sss.
"""


SIDE_BRANCHES = ("d1", "d2", "im", "om1", "om2", "pda", "pla")


UNITS = {"LM": ("lm",), **{f"{v} trunk": segs for v, segs in TRUNKS_STATS.items()},
         **{s.upper(): (s,) for s in SIDE_BRANCHES}}


GROUPS = {"three trunks (LAD + CX + RCA)": sum(TRUNKS_STATS.values(), ()), "LM": ("lm",), "side branches": SIDE_BRANCHES,
          "LM + side branches": ("lm",) + SIDE_BRANCHES}


# worst-grade columns: label -> STENOSIS_CODES grades it covers
WORST_GRADES = {"none": (0,), "minimal": (1,), "mild": (2,), "moderate": (3,), ">= severe": (4, 5)}


NOT_GRADED = "not graded"


def table_clean_location(rows, header):
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))
    for r in rows:
        print("| " + " | ".join(str(x) for x in r) + " |")
    print()


def with_pct(t, denoms, cols):
    """Suppressed counts table -> "n (%)" cells; % only in cols and only where the count is shown."""
    out = suppress(t)
    for i, d in enumerate(denoms):
        for j in cols:
            if not isinstance(out[i][j], str) and d:
                out[i][j] = f"{out[i][j]} ({100 * out[i][j] / d:.1f})"
    return out


def report(title, F):
    """F: decoded FU rows of the clean-baseline patients that developed plaque."""
    seg_cols = {s: f"ct_cag_{s}_stenosis" for s in SEGMENTS if f"ct_cag_{s}_stenosis" in F}
    grade = pd.DataFrame({s: num(F[c]) for s, c in seg_cols.items()})
    plaque = (grade >= 1).astype(int)
    n_pat = len(F)
    total_seg, total_grade = int(plaque.to_numpy().sum()), int(grade.where(grade >= 1, 0).to_numpy().sum())

    print(f"## {title}\n")
    print(f"patients who developed plaque: {count(n_pat)}; FU plaque segments: {count(total_seg)}; "
          f"summed FU stenosis grades: {count(total_grade)}\n")

    def unit_rows(units):
        rows = []
        for name, segs in units.items():
            segs = [s for s in segs if s in plaque]
            k_seg = int(plaque[segs].to_numpy().sum())
            k_grade = int(grade[segs].where(grade[segs] >= 1, 0).to_numpy().sum())
            k_pat = int(plaque[segs].any(axis=1).sum())
            rows.append((name, count(k_seg), pct(k_seg, total_seg), pct(k_grade, total_grade),
                         count(k_pat), pct(k_pat, n_pat)))
        return rows

    header = ["unit", "plaque segments", "% of plaque segments", "% of stenosis grades",
              "patients with plaque here", "% of patients"]
    print("### per unit\n")
    table_clean_location(unit_rows(UNITS), header)
    print("### grouped\n")
    table_clean_location(unit_rows(GROUPS), header)

    trunk_segs = [s for s in GROUPS["three trunks (LAD + CX + RCA)"] if s in plaque]
    in_trunk = plaque[trunk_segs].any(axis=1)
    outside_only = int((~in_trunk).sum())
    print("### patients by where their plaque is\n")
    table_clean_location([("plaque in at least one trunk", count(int(in_trunk.sum())), pct(int(in_trunk.sum()), n_pat)),
           ("plaque only in LM and/or side branches", count(outside_only), pct(outside_only, n_pat))],
          ["", "n", "% of patients who developed plaque"])

    plaque_grades = {k: v for k, v in WORST_GRADES.items() if k != "none"}
    plaque_cols = range(len(plaque_grades))
    # only the LAD, CX and RCA trunks: patients with plaque in at least one of them, their trunk segments
    trunk_grade = grade.loc[in_trunk, trunk_segs]
    worst = trunk_grade.max(axis=1)
    t = [[int(worst.isin(c).sum()) for c in plaque_grades.values()]]
    print("### FU grade of the new plaque in the three trunks, per patient (worst grade over the trunk segments)\n")
    print("n (% of patients with plaque in at least one trunk)\n")
    table_clean_location([("patients", *with_pct(t, [int(in_trunk.sum())], plaque_cols)[0])], ["", *plaque_grades])

    flat = pd.Series(trunk_grade.to_numpy().ravel())
    t = [[int(flat.isin(c).sum()) for c in plaque_grades.values()]]
    print("### FU grade of the new plaque in the three trunks, per plaque segment\n")
    print("n (% of FU plaque segments in the three trunks)\n")
    table_clean_location([("plaque segments", *with_pct(t, [int((flat >= 1).sum())], plaque_cols)[0])], ["", *plaque_grades])


def worst_grades(title, F):
    """F: decoded FU rows of clean-baseline patients (with and without plaque). The worst grade of a
    trunk is the max over its graded segments. When none of its segments is graded, it is none if FU
    ct_cag_sis == 0 (no plaque anywhere), otherwise not graded."""
    sis = num(F["ct_cag_sis"])
    worst, partly = {}, {}
    for v, segs in TRUNKS_STATS.items():
        g = pd.DataFrame({s: num(F[f"ct_cag_{s}_stenosis"]) for s in segs if f"ct_cag_{s}_stenosis" in F})
        w = g.max(axis=1).mask(g.isna().all(axis=1) & (sis == 0), 0)
        worst[v] = w
        partly[v] = int((g.isna().any(axis=1) & g.notna().any(axis=1)).sum())

    print(f"## worst FU stenosis grade per trunk: {title}\n")
    print(f"patients: {count(len(F))}; rows are trunks, a patient counts once per trunk; "
          "plaque grades as n (% of the trunks with plaque, minimal or worse)\n")
    # suppressed in two blocks, each with a shown row total: the plaque grades (total: trunks with
    # plaque) and none + not graded (total: patients - trunks with plaque)
    plaque_grades = {k: v for k, v in WORST_GRADES.items() if k != "none"}
    with_plaque = [int((w >= 1).sum()) for w in worst.values()]
    t = [[int(w.isin(codes).sum()) for codes in plaque_grades.values()] for w in worst.values()]
    rest = suppress([[int((w == 0).sum()), int(w.isna().sum())] for w in worst.values()])
    shown = with_pct(t, with_plaque, range(len(plaque_grades)))
    table_clean_location([(v, count(k), r[0], *row, r[1]) for v, k, r, row in zip(worst, with_plaque, rest, shown)],
          ["trunk", "trunks with plaque", "none", *plaque_grades, NOT_GRADED])
    print("trunks with some but not all segments graded (worst grade taken over the graded ones): "
          + ", ".join(f"{v} {count(k)}" for v, k in partly.items()) + "\n")


def main_clean_location():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bl", default=BL_PATH)
    ap.add_argument("--fu", default=FU_PATH)
    args = ap.parse_args()

    bl = load(args.bl).drop_duplicates("study_id").set_index("study_id")
    fu = load(args.fu).drop_duplicates("study_id").set_index("study_id")
    fu, _ = decode_segments(fu)

    clean = (num(bl["ct_cag_sis"]) == 0) & (num(bl["ct_cag_sss"]) == 0)
    read = read_at_bl(bl)
    ids = clean[clean].index.intersection(fu.index)
    fu_sis = num(fu.loc[ids, "ct_cag_sis"])
    developed = fu_sis[fu_sis > 0].index

    print("## cohort\n")
    n_clean, n_dev = len(ids), len(developed)
    n_clean_read, n_dev_read = int(read.loc[ids].sum()), int(read.loc[developed].sum())
    table_clean_location([("clean baseline with a FU scan", count(n_clean), count(n_clean_read)),
           ("FU ct_cag_sis recorded", count(fu_sis.notna().sum()), count(fu_sis.notna()[read.loc[ids]].sum())),
           ("developed plaque (FU ct_cag_sis > 0)", count(n_dev), count(n_dev_read)),
           ("% developed plaque", pct(n_dev, n_clean), pct(n_dev_read, n_clean_read))],
          ["", "all clean", "read at BL"])

    report("all clean-baseline patients who developed plaque", fu.loc[developed])
    report("only those read at BL", fu.loc[developed[read.loc[developed].to_numpy()]])
    worst_grades("all clean-baseline patients", fu.loc[ids])
    worst_grades("only those read at BL", fu.loc[ids[read.loc[ids].to_numpy()]])


# ====================================================================================================
# medis_match: was CGPS_data/medis_match.py
# ====================================================================================================

DOC_MEDIS_MATCH = """Match the Medis centerline trees to the visual reads and count the outcome groups.

    python CGPS_data/thesis_final/data_chapter.py medis_match [--src TREE_FOLDER] [--out MD]

The number in a tree's file name is the study_id. Matched patients are split by baseline status:
- plaque-free at BL (ct_cag_sis == 0 and ct_cag_sss == 0): new plaque at FU (any grade, SIS or SSS > 0)
  or never plaque;
- plaque at BL: progressed (any segment a higher grade at FU than at BL) or stayed / regressed, and
  for the progressed patients each trunk segment's share of all worsened segments.
Patients without FU values are counted separately. Aggregates only (counts 1-4 shown as <5).
"""


RANK = {g: i for i, g in enumerate(helpers.GRADES)}


TRUNKS_MEDIS_MATCH = ("plad", "mlad", "dlad", "pcx", "mcx", "dcx", "prca", "mrca", "drca")


def worse_segments(b, f):
    """Segments read at both visits with a higher grade at FU."""
    out = set()
    for s in SEGMENTS:
        c = f"ct_cag_{s}_stenosis"
        if c in b and c in f:
            gb, gf = helpers.grade_of(b[c]), helpers.grade_of(f[c])
            if gb in RANK and gf in RANK and RANK[gf] > RANK[gb]:
                out.add(s)
    return out


def main_medis_match():
    ap = argparse.ArgumentParser(description=DOC_MEDIS_MATCH, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=str(Path(helpers.ROOT) / "Medis" / "Analysis_Processed" / "centerline_tree"))
    ap.add_argument("--out", default=str(Path(OUT_DIR) / "medis_match.md"))
    args = ap.parse_args()

    files = sorted(Path(args.src).rglob("*.vtk"))
    per_id = Counter(helpers.id_from_name(f.name) for f in files)
    no_id = per_id.pop(None, 0)

    sheets = helpers.load_sheets(helpers.ROOT)
    bl, fu = (sheets[v].assign(id=sheets[v][ID_COL].map(helpers.norm_id)).drop_duplicates("id").set_index("id")
              for v in ("BL", "FU"))
    matched = [i for i in per_id if i in bl.index]

    groups, where = Counter(), []
    for i in matched:
        b = bl.loc[i]
        read = "read" if yes(pd.Series([b.get("ct_cag_visual_read")])).iloc[0] == 1 else "not read"
        sis_b, sss_b = num(pd.Series([b["ct_cag_sis"], b["ct_cag_sss"]]))
        f = fu.loc[i] if i in fu.index else None
        sis_f, sss_f = num(pd.Series([f["ct_cag_sis"], f["ct_cag_sss"]])) if f is not None else (None, None)
        if pd.isna(sis_b) or pd.isna(sss_b):
            g = ("BL status unknown", "")
        elif sis_b == 0 and sss_b == 0:
            if f is None or pd.isna(sis_f) or pd.isna(sss_f):
                g = ("plaque-free at BL", "no FU values")
            else:
                g = ("plaque-free at BL", "new plaque at FU" if sis_f > 0 or sss_f > 0 else "never plaque")
        else:
            if f is None:
                g = ("plaque at BL", "no FU values")
            else:
                worse = worse_segments(b, f)
                g = ("plaque at BL", "progressed" if worse else "stayed / regressed")
                if worse:
                    where.append(worse)
        groups[(*g, read)] += 1

    rep = ["# Medis centerline trees matched to the visual reads", "",
           "Aggregates only; counts 1-4 shown as <5. Match: number in the tree file name = study_id.", "",
           "| | n |", "|---|---|",
           f"| tree files | {count(len(files))} |",
           f"| files without a number in the name | {count(no_id)} |",
           f"| distinct IDs | {count(len(per_id))} |",
           f"| IDs with more than one tree | {count(sum(n > 1 for n in per_id.values()))} |",
           f"| **IDs matched to the BL sheet** | **{count(len(matched))}** |",
           f"| IDs not in the BL sheet | {count(len(per_id) - len(matched))} |",
           f"| matched IDs also in the FU sheet | {count(sum(i in fu.index for i in matched))} |", "",
           "Outcome groups of the matched patients, split by `ct_cag_visual_read` (unread BL segments are "
           "filled with 'none', so unread scans look plaque-free).", "",
           "| BL status | outcome | read | not read | total |", "|---|---|---|---|---|"]
    for bs, oc in sorted({k[:2] for k in groups}):
        r, nr = groups[(bs, oc, "read")], groups[(bs, oc, "not read")]
        rep.append(f"| {bs} | {oc} | {count(r)} | {count(nr)} | {count(r + nr)} |")
    for bs in sorted({k[0] for k in groups}):
        rep.append(f"| **{bs}** | all | | | **{count(sum(n for k, n in groups.items() if k[0] == bs))}** |")

    n, total = len(where), sum(len(w) for w in where)
    rep += ["", f"## Where the {count(n)} progressed patients progressed", "",
            f"All {count(total)} segments (of the 17) with a higher grade at FU than at BL in these patients, "
            "split by segment: the 9 trunk segments one by one, the LM and side branches together.", "",
            "| segment | worsened segments | % of all worsened segments |", "|---|---|---|"]
    for name, k in [(s, sum(s in w for w in where)) for s in TRUNKS_MEDIS_MATCH] + [
            ("LM and side branches", sum(len(w - set(TRUNKS_MEDIS_MATCH)) for w in where)), ("total", total)]:
        rep.append(f"| {name} | {count(k)} | {100 * k / total:.1f} |" if total else f"| {name} | 0 | |")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text("\n".join(rep) + "\n", encoding="utf-8")
    print("\n".join(rep))


# ====================================================================================================
# medis_missing: was CGPS_data/medis_missing_plaque.py
# ====================================================================================================

DOC_MEDIS_MISSING = """Which patients with plaque at BL (visual read) have no Medis centerline tree, and where is their plaque?

    python CGPS_data/thesis_final/data_chapter.py medis_missing [--src TREE_FOLDER] [--out MD]

The Medis trees should cover every patient who is not plaque-free at BL. This script counts the BL
patients with plaque (ct_cag_sis > 0 or ct_cag_sss > 0) without a tree, split by ct_cag_visual_read,
and for them reports the number of plaque segments, the worst grade, the segments with plaque
(grade minimal or worse) and the Medis plaque-analysis status columns, next to the same numbers for
the patients with a tree. The no-tree patients whose Medis analysis is marked finished get their own
column, with the plaque type of their plaque segments. Aggregates only (counts 1-4 shown as <5).
"""


TYPES = tuple(PLAQUE_CODES)


TYPE_OF_CODE = {str(v): k for k, v in PLAQUE_CODES.items()}


def pc(k, n):
    return f"{100 * k / n:.1f}" if n else ""


def plaque_type(raw):
    """Visual plaque-type cell -> one of TYPES, or 'not recorded'."""
    t = label_text(pd.Series([raw])).iloc[0]
    t = TYPE_OF_CODE.get(t.removesuffix(".0"), t)
    return t if t in TYPES else "not recorded"


def main_medis_missing():
    ap = argparse.ArgumentParser(description=DOC_MEDIS_MISSING, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=str(Path(helpers.ROOT) / "Medis" / "Analysis_Processed" / "centerline_tree"))
    ap.add_argument("--out", default=str(Path(OUT_DIR) / "medis_missing_plaque.md"))
    args = ap.parse_args()

    tree_ids = {helpers.id_from_name(f.name) for f in Path(args.src).rglob("*.vtk")} - {None}
    bl = helpers.load_sheets(helpers.ROOT)["BL"]
    bl = bl.assign(id=bl[ID_COL].map(helpers.norm_id)).drop_duplicates("id").set_index("id")

    read = yes(bl["ct_cag_visual_read"]) == 1
    sis, sss = num(bl["ct_cag_sis"]), num(bl["ct_cag_sss"])
    plaque = (sis > 0) | (sss > 0)
    tree = bl.index.isin(tree_ids)
    # per-segment grade rank; unevaluable / missing -> NaN
    grade = pd.DataFrame({s: bl[f"ct_cag_{s}_stenosis"].map(helpers.grade_of).map(RANK) for s in SEGMENTS
                          if f"ct_cag_{s}_stenosis" in bl})
    seg_plaque = grade >= RANK["minimal"]

    rep = ["# BL patients with plaque but no Medis centerline tree", "",
           "Aggregates only; counts 1-4 shown as <5. Plaque at BL: `ct_cag_sis > 0` or `ct_cag_sss > 0`. "
           "Tree match: number in the tree file name = study_id.", "",
           "| BL status | read | tree | no tree | total |", "|---|---|---|---|---|"]
    for name, m in [("plaque at BL", plaque), ("plaque-free at BL", ~plaque & sis.notna() & sss.notna()),
                    ("SIS/SSS missing", sis.isna() | sss.isna())]:
        for r, rm in [("read", read), ("not read", ~read)]:
            k = m & rm
            rep.append(f"| {name} | {r} | {count((k & tree).sum())} | {count((k & ~tree).sum())} | {count(k.sum())} |")
    rep.append(f"| **all** | | **{count(tree.sum())}** | **{count((~tree).sum())}** | **{count(len(bl))}** |")
    rep.append(f"\nTree IDs not in the BL sheet: {count(len(tree_ids - set(bl.index)))}.")

    finished = pd.concat([num(bl[c]) == 1 for c in bl if c.endswith("_medis_finished")], axis=1).any(axis=1)
    groups = {"plaque, no tree": plaque & ~tree, "no tree, Medis finished": plaque & ~tree & finished,
              "plaque, tree": plaque & tree}
    n = {g: int(m.sum()) for g, m in groups.items()}
    hdr = "| | " + " | ".join(f"{g} n | %" for g in groups) + " |"
    sep = "|---|" + "---|---|" * len(groups)

    def row(label, ks):
        return f"| {label} | " + " | ".join(f"{count(k)} | {pc(k, n[g])}" for g, k in zip(groups, ks)) + " |"

    # agreement of SIS/SSS with the segment grades
    rep += ["", "## Do the segment grades agree with SIS/SSS?", "", hdr, sep,
            row("no segment graded minimal or worse", [int((~seg_plaque[m].any(axis=1)).sum()) for m in groups.values()]),
            row("some segment unevaluable / missing", [int(grade[m].isna().any(axis=1).sum()) for m in groups.values()])]

    nseg = {g: seg_plaque[m].sum(axis=1) for g, m in groups.items()}
    rep += ["", "## Number of segments with plaque per patient", "", hdr, sep]
    for label, lo, hi in [("0", 0, 0), ("1", 1, 1), ("2", 2, 2), ("3-4", 3, 4), ("5+", 5, 99)]:
        rep.append(row(label, [int(nseg[g].between(lo, hi).sum()) for g in groups]))
    rep.append("| median (IQR) | " + " | ".join(
        f"{nseg[g].median():.0f} ({nseg[g].quantile(.25):.0f}-{nseg[g].quantile(.75):.0f}) | " if n[g] >= 10 else " | "
        for g in groups) + " |")

    worst = {g: grade[m].max(axis=1) for g, m in groups.items()}
    rep += ["", "## Worst segment grade", "", hdr, sep]
    for gname in helpers.GRADES:
        rep.append(row(gname, [int((worst[g] == RANK[gname]).sum()) for g in groups]))

    rep += ["", "## Segments with plaque (grade minimal or worse)", "",
            "Patients with plaque in each segment; % of the patients in the group. A patient counts once "
            "per segment.", "", hdr, sep]
    for s in grade.columns:
        rep.append(row(s, [int(seg_plaque.loc[m, s].sum()) for m in groups.values()]))
    rep.append(row("any of the 9 trunk segments", [int(seg_plaque.loc[m, list(TRUNKS_MEDIS_MATCH)].any(axis=1).sum())
                                                   for m in groups.values()]))
    rep.append(row("only LM / side branches", [int((seg_plaque.loc[m].any(axis=1)
                                                    & ~seg_plaque.loc[m, list(TRUNKS_MEDIS_MATCH)].any(axis=1)).sum())
                                               for m in groups.values()]))
    for v, segs in [("LAD (incl. D1, D2)", ("plad", "mlad", "dlad", "d1", "d2")),
                    ("CX (incl. OM1, OM2)", ("pcx", "mcx", "dcx", "om1", "om2")),
                    ("RCA (incl. PDA, PLA)", ("prca", "mrca", "drca", "pda", "pla"))]:
        rep.append(row(f"any {v}", [int(seg_plaque.loc[m, list(segs)].any(axis=1).sum()) for m in groups.values()]))

    # plaque type of the plaque segments (BL _plaque_type exists only for segments with plaque)
    ptype = pd.DataFrame({s: bl[f"ct_cag_{s}_plaque_type"].map(plaque_type) for s in grade.columns
                          if f"ct_cag_{s}_plaque_type" in bl}).where(seg_plaque)
    tot = {g: int(ptype[m].notna().sum().sum()) for g, m in groups.items()}
    rep += ["", "## Plaque type of the plaque segments", "",
            "Per plaque segment; % of the plaque segments in the group (" + ", ".join(
                f"{g}: {count(tot[g])}" for g in groups) + ").", "",
            "| | " + " | ".join(f"{g} segments | %" for g in groups) + " |", sep]
    for t in TYPES + ("not recorded",):
        ks = [int((ptype[m] == t).sum().sum()) for m in groups.values()]
        rep.append(f"| {t} | " + " | ".join(f"{count(k)} | {pc(k, tot[g])}" for g, k in zip(groups, ks)) + " |")
    nonc = ptype.isin(("mostly_noncalcified", "noncalcified"))
    rep += ["", "Per patient; % of the patients in the group.", "", hdr, sep,
            row("all plaque segments (mostly) calcified", [int((ptype[m].isin(("calcified", "mostly_calcified"))
                                                                 | ptype[m].isna()).all(axis=1).sum()
                                                                - (ptype[m].isna().all(axis=1)).sum())
                                                            for m in groups.values()]),
            row("any (mostly) noncalcified segment", [int(nonc[m].any(axis=1).sum()) for m in groups.values()]),
            row("any segment with no type recorded", [int((ptype[m] == "not recorded").any(axis=1).sum())
                                                      for m in groups.values()])]

    # Medis plaque-analysis status (BL only, filled only for segments with plaque)
    rep += ["", "## Medis plaque-analysis status columns", "",
            "Patients with at least one segment where the column is 1 / is filled at all.", "", hdr, sep]
    for suf in ("medis_egnet", "medis_finished"):
        cols = [f"ct_cag_{s}_{suf}" for s in SEGMENTS if f"ct_cag_{s}_{suf}" in bl]
        vals = bl[cols].apply(num)
        rep.append(row(f"`_{suf}` = 1 in any segment", [int((vals[m] == 1).any(axis=1).sum()) for m in groups.values()]))
        rep.append(row(f"`_{suf}` filled in any segment", [int(vals[m].notna().any(axis=1).sum()) for m in groups.values()]))

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text("\n".join(rep) + "\n", encoding="utf-8")
    print("\n".join(rep))


# ====================================================================================================
# contour_coverage: was CGPS_data/medis_contour_coverage.py
# ====================================================================================================

DOC_CONTOUR_COVERAGE = """How much of the visual-analysis plaque has a Medis contour?

    python CGPS_data/thesis_final/data_chapter.py contour_coverage [--medis MEDIS_FOLDER] [--out MD]

Medis drew contours on segments with and without visual plaque, but mostly on plaque. This counts
the other direction: of the BL segments the visual analysis grades minimal or worse, the share that
has a Medis contour,
- by name: a BL contour named after the segment (a Medis LCx contour counts for mcx and dcx, a
  whole-LAD / whole-RCA contour for its three trunk segments). All 17 segments, in (a) the 600
  patients with a Medis tree and (b) all patients with at least one BL contour.
- by location: a contour that s01_extraction.py (split_check) puts mostly in the split trunk segment (9 trunk
  segments of the trees that split).
Each split by segment and by visual grade. Aggregates only (counts 1-4 hidden); writes
medis_contour_coverage.md.
"""


PLAQUE = ("minimal", "mild", "moderate", "severe", "occlusion")


GRADE_GROUPS = {"minimal": ("minimal",), "mild": ("mild",), "moderate or worse": ("moderate", "severe", "occlusion")}


def plaque_segments(bl, ids, names_of):
    """One row per patient and BL segment with visual plaque, flagged by a contour of that name."""
    rows = []
    for pid in ids:
        if pid not in bl.index:
            continue
        covered = {s for n in names_of.get(pid, ()) for s in COVERS.get(n, (n,))}
        for seg in SEGMENTS_HOE10Y_QC:
            col = f"ct_cag_{seg}_stenosis"
            g = helpers.grade_of(bl.at[pid, col]) if col in bl else "missing"
            if g in PLAQUE:
                rows.append({"id": pid, "segment": seg, "grade": g, "contour": seg in covered})
    return pd.DataFrame(rows, columns=["id", "segment", "grade", "contour"])


def coverage(df, col="contour"):
    k, n = int(df[col].sum()), len(df)
    return count(n), count_of(k, n) if n else "", "" if pct(k, n) is None else pct(k, n)


def summary(df, col, segments):
    head = ["", "visual plaque segments", "with a contour", "%"]
    rows = [("all", *coverage(df, col))]
    rows += [(g, *coverage(df[df["grade"].isin(gs)], col)) for g, gs in GRADE_GROUPS.items()]
    rows += [(s, *coverage(df[df["segment"] == s], col)) for s in segments if (df["segment"] == s).any()]
    return table(head, rows)


def main_contour_coverage():
    ap = argparse.ArgumentParser(description=DOC_CONTOUR_COVERAGE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--medis", default=str(Path(helpers.ROOT) / helpers.MEDIS_DIR))
    ap.add_argument("--out", default=str(Path(OUT_DIR) / "medis_contour_coverage.md"))
    args = ap.parse_args()
    trees = sorted((Path(args.medis) / "Analysis_Processed" / "centerline_tree").rglob("*.vtk"))
    helpers.read_label_codes((f, f) for f in trees)
    contours = contour_files(args.medis)
    bl = helpers.load_sheets(helpers.ROOT)["BL"]
    bl = bl.assign(id=bl["study_id"].map(helpers.norm_id)).drop_duplicates("id").set_index("id")

    names_of = defaultdict(set)
    for pid, name in contours:
        names_of[pid].add(name)
    unmapped = sorted({n for ns in names_of.values() for n in ns if n not in COVERS and n not in SEGMENTS_HOE10Y_QC})
    tree_ids = sorted({helpers.id_from_name(f.name) for f in trees})
    contour_ids = sorted(names_of)

    L = ["# Visual-analysis plaque with a Medis contour (medis_contour_coverage.py)\n",
         "Aggregates only; counts 1-4 shown as <5, percentages hidden where they would reveal them. "
         "Visual plaque = BL stenosis grade minimal or worse.\n",
         f"Trees: {count(len(tree_ids))}; patients with a BL contour: {count(len(contour_ids))}; "
         f"tree patients with a BL contour: {count(len(set(tree_ids) & set(contour_ids)))}.\n"]
    if unmapped:
        L.append(f"Contour names not matched to a segment (not counted): {', '.join(unmapped)}.\n")
    for ids, title in ((tree_ids, "patients with a Medis tree"), (contour_ids, "patients with any BL contour")):
        df = plaque_segments(bl, ids, names_of)
        L += [f"## By name, {title}\n", summary(df, "contour", SEGMENTS_HOE10Y_QC)]

    _, seg = build(trees, contours, bl)
    if len(seg):
        seg = seg[seg["visual"] == "plaque"].copy()
        seg["grade"] = [helpers.grade_of(bl.at[p, f"ct_cag_{s}_stenosis"]) for p, s in zip(seg["id"], seg["segment"])]
        seg["either"] = seg["by_location"] | seg["by_name"]
        L += ["## By location, split trunk segments of the trees\n",
              "Contour by location = a Medis contour whose largest overlap is this split segment.\n",
              summary(seg, "by_location", ORDER),
              "By location or by name:\n", summary(seg, "either", ORDER)]
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text("\n".join(L), encoding="utf-8")
    print(f"{len(tree_ids)} trees, {len(contour_ids)} patients with contours -> {args.out}")


# ====================================================================================================
# sheets_probe: what is in each spreadsheet of Visual_Analysis_and_Patient_Characteristics (2026-12-07)
# ====================================================================================================

DOC_SHEETS_PROBE = """What is in each of Kit's corrected spreadsheets of 2026-12-07 (*corrected*.xlsx) in the visual-analysis
folder; the old BL_anonymised.xlsx and FU_anonymised.xlsx are left out. Aggregates only: rows, unique study_id, columns, the year range
of each scandate column, the stenosis columns and the distinct values they hold, and whether ct_cag_sis and
ct_cag_sss exist. Counts 1-4 are shown as <5. Reads no outcome: no grade is linked to anything.

    python CGPS_data/thesis_final/data_chapter.py sheets_probe
    python CGPS_data/thesis_final/data_chapter.py sheets_probe --dir /path/to/folder --out ~/sheets_probe.md
    python CGPS_data/thesis_final/data_chapter.py sheets_probe --check   # a synthetic sheet, no data
"""


def probe_sheet(name, d):
    sten = [c for c in d.columns if str(c).endswith("_stenosis")]
    dates = [c for c in d.columns if "scandate" in str(c).lower()]
    ids = d["study_id"].nunique() if "study_id" in d else "no study_id"
    L = [f"## {name}\n", f"{count(len(d))} rows, {ids if isinstance(ids, str) else count(ids)} unique study_id, "
         f"{d.shape[1]} columns.\n"]
    for c in dates:
        s = pd.to_datetime(d[c], errors="coerce")
        span = f"{s.min():%Y} to {s.max():%Y}" if s.notna().any() else "no dates"
        L.append(f"- `{c}`: {span}, {count(s.isna().sum())} missing")
    L.append(f"- stenosis columns: {len(sten)}" + (f" (first: {', '.join(f'`{c}`' for c in sten[:4])})" if sten else ""))
    if sten:
        vals = pd.Series(d[sten].values.ravel())
        L.append(f"- stenosis values: {', '.join(sorted(vals.dropna().astype(str).unique()))}; "
                 f"empty cells: {count(vals.isna().sum())}")
        allnan = d[sten].isna().all(axis=1).sum()
        L.append(f"- rows with every stenosis empty: {count(allnan)}")
    L.append(f"- ct_cag_sis / ct_cag_sss: {', '.join(c for c in ('ct_cag_sis', 'ct_cag_sss') if c in d) or 'neither'}")
    prefixed = sorted({str(c).split('_')[0] for c in d.columns if str(c).lower().split('_')[0] in ('bl', 'fu')})
    if prefixed:
        L.append(f"- column prefixes naming a visit: {', '.join(prefixed)}")
    return L + [""]


def main_sheets_probe():
    ap = argparse.ArgumentParser(description=DOC_SHEETS_PROBE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=str(Path(helpers.ROOT) / "Visual_Analysis_and_Patient_Characteristics"))
    ap.add_argument("--out", default=str(Path(OUT_DIR) / "sheets_probe.md"))
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.check:
        rng = np.random.default_rng(0)
        d = pd.DataFrame({"study_id": np.arange(40), "scandate": pd.Timestamp("2012-01-01"),
                          "ct_cag_plad_stenosis": rng.choice(["none", "mild", None], 40),
                          "ct_cag_mlad_stenosis": None, "ct_cag_sis": 0})
        L = probe_sheet("synthetic", d)
        assert "40 rows, 40 unique study_id" in L[1] and any("every stenosis empty" in l for l in L), L
        print("\n".join(L))
        return None
    L = ["# Spreadsheets of Visual_Analysis_and_Patient_Characteristics (data_chapter.py sheets_probe)\n",
         "Aggregates only; counts 1-4 shown as <5.\n"]
    for f in sorted(Path(args.dir).glob("*corrected*.xlsx")):  # Kit's files of 2026-12-07 only
        try:
            x = pd.ExcelFile(f)
        except PermissionError:
            L += [f"## {f.name}\n", "No read permission (skipped).\n"]
            continue
        for sh in x.sheet_names:
            L += probe_sheet(f"{f.name} [{sh}]", x.parse(sh))
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text("\n".join(L), encoding="utf-8")
    print("\n".join(L))
    print(f"-> {args.out}")


# ====================================================================================================
# outcome_counts: the counts of Results 01 (Study Cohort) on Kit's corrected sheets (2026-12-07)
# ====================================================================================================

DOC_OUTCOME_COUNTS = """The counts of Results 01 (Study Cohort) on Kit's corrected sheets of 2026-12-07: how many participants
have the delivered CoronaryExplorer centerlines and lumen surface, and of those plaque-free at baseline how many have a
gradable follow-up scan and, of those, how many developed plaque (a segment minimal or worse, the outcome of the main
analysis, as helpers.cohort) and where (one of the nine segments only, several of them, or only outside them). Each
count is given for the whole group and for the participants with centerlines and lumen. Aggregates only; counts 1-4
shown as <5. No feature is computed.

Plaque-free at baseline = BL ct_cag_sis == 0 and ct_cag_sss == 0 (as helpers.cohort). Gradable follow-up = a FU row,
no FU_QUALITY flag and at least one graded segment. No plaque at follow-up = every graded FU segment 'none'.

    python CGPS_data/thesis_final/data_chapter.py outcome_counts
    python CGPS_data/thesis_final/data_chapter.py outcome_counts --bl <BL sheet> --fu <FU sheet>
    python CGPS_data/thesis_final/data_chapter.py outcome_counts --check   # synthetic sheets, no data

Participant Sankey (2026-12-07, user; outcome any plaque since 2026-12-10, user: "update the code to work for the
present question of plaque development"): outcome_sankey_plaque_free (.pdf, .png) in --figures, matplotlib only. The
group, then the gradable follow-up scans, then those with centerlines and lumen, then developed plaque (dark purple)
or no plaque (grey); the participants who leave go to light grey nodes. Band widths and labels are the exact counts,
also 1-4, and no percentages (2026-12-09, user): the figure is then not covered by MIN_CELL, so check the data rules
before it leaves the server.

Segment Sankey (2026-12-09, user; any plaque since 2026-12-10; Results sec:results-location, replaces
tab:results-location): segment_sankey_plaque_free (.pdf, .png): every segment graded minimal or worse at follow-up, all
17, of the participants of the participant Sankey's outcome column (gradable follow-up scan, centerlines and lumen),
into the nine LAD, LCx and RCA segments (all nine) and "Other segments" (LM and side branches together; one by one in
outcome_counts.md). With the s04 rows (--ct-rows) only the analysed cohort of Results (also every risk factor and the
follow-up time, the 966 of the flowchart), as the text beside the figure. Exact counts. A participant counts once per segment with plaque. The segment flow of the
curvature model (analysed participants x nine segments, graded at follow-up, with curvature, model rows, follow-up
grade) is a section of outcome_counts.md when the s04 rows exist (--ct-rows, default cohort_tables).
The minimal/mild baseline group (its Sankeys, flow and location tables) was removed on 2026-12-10: that cohort left
the analysis, and plaque at its follow-up is not plaque development.

Where the plaque is (2026-12-07, user): plaque_location.md beside --out, per segment of the 17 the follow-up grade of
the analysed participants (gradable follow-up scan, centerlines and lumen) as none, minimal, mild, moderate or worse,
unevaluable, missing, n (%). One row per participant with the BL and FU grade class of every segment goes to
--rows/plaque_by_segment.csv for checking on the server; it holds individual data and must not leave it.
"""


def outcome_masks(bl, fu, linked):
    """Boolean Series over the BL ids: plaque-free at baseline, linked (centerlines and lumen), gradable FU scan
    and the FU outcome (plaque: a segment minimal or worse; still_clean: every graded segment none). bl, fu indexed by id (helpers.by_id)."""
    m = {"clean": (num(bl["ct_cag_sis"]) == 0) & (num(bl["ct_cag_sss"]) == 0),
         "has": pd.Series(bl.index.isin(list(linked)), index=bl.index)}
    fu_c = fu.reindex(bl.index)
    bad = ~pd.Series(bl.index.isin(fu.index), index=bl.index)
    for c in helpers.FU_QUALITY:
        if c in fu_c:
            bad |= yes(fu_c[c]).fillna(0) > 0
    R = helpers.ranks(fu_c, SEGMENTS)
    m["gradable"] = ~bad & R.notna().any(axis=1)
    m["plaque"] = m["gradable"] & (R >= 1).any(axis=1)  # a segment minimal or worse, as helpers.cohort
    m["still_clean"] = m["gradable"] & (R.fillna(0) == 0).all(axis=1)
    pl9 = R[list(helpers.SEGS)] >= 1  # where the plaque is: one of the nine, several, none
    n9 = pl9.sum(axis=1)
    for sg in helpers.SEGS:
        m[f"pl_{sg}"] = m["plaque"] & (n9 == 1) & pl9[sg]
    m["pl_several"] = m["plaque"] & (n9 >= 2)
    m["pl_outside"] = m["plaque"] & (n9 == 0)
    return m


PL_WHERE = [(f"pl_{sg}", f"plaque: {helpers.SEG_LABEL[sg]} only") for sg in helpers.SEGS] \
    + [("pl_several", "plaque: several of the nine segments"),
       ("pl_outside", "plaque: only outside the nine segments (LM or side branches)")]


GROUPS = {"plaque-free at baseline": "clean"}


def outcome_flow(bl, fu, linked):
    """{group: [(row label, all, with centerlines and lumen)]}. bl, fu indexed by id (helpers.by_id)."""
    m = outcome_masks(bl, fu, linked)

    def rows(g):
        out = [("in the group", g), ("gradable follow-up scan", g & m["gradable"]),
               ("developed plaque", g & m["plaque"]),
               *[(lab, g & m[key]) for key, lab in PL_WHERE],
               ("no plaque at follow-up (every segment none)", g & m["still_clean"])]
        return [(lab, int(x.sum()), int((x & m["has"]).sum())) for lab, x in out]

    return {"all BL participants": [("in the BL sheet", len(bl), int(m["has"].sum()))],
            **{group: rows(m[key]) for group, key in GROUPS.items()}}


SEG_NAMES = {"lm": "LM", "plad": "proximal LAD", "mlad": "mid LAD", "dlad": "distal LAD", "d1": "D1", "d2": "D2",
             "im": "IM", "pcx": "proximal LCx", "om1": "OM1", "mcx": "mid LCx", "om2": "OM2", "dcx": "distal LCx",
             "prca": "proximal RCA", "mrca": "mid RCA", "drca": "distal RCA", "pda": "PDA", "pla": "PLA"}


LOCATION_COLS = ("none", "minimal", "mild", "moderate or worse", "unevaluable", "missing")


def segment_grades(df, ids):
    """Per segment the grade class of each id: none, minimal, mild, moderate or worse, unevaluable, missing."""
    def cls(raw):
        g = helpers.grade_of(raw)
        return "moderate or worse" if g in ("moderate", "severe", "occlusion") else \
            g if g in ("none", "minimal", "mild", "unevaluable") else "missing"
    return pd.DataFrame({s: df.reindex(ids)[f"ct_cag_{s}_stenosis"].map(cls) if f"ct_cag_{s}_stenosis" in df
                         else "missing" for s in SEGMENTS}, index=ids)


def location_report(bl, fu, linked):
    """Where the plaque is: per baseline group and segment, the FU grade of the analysed participants (gradable
    follow-up scan, centerlines and lumen), n (% of the participants). Aggregates only."""
    m = outcome_masks(bl, fu, linked)
    L = ["# Where the plaque is, per segment (data_chapter.py outcome_counts)\n",
         "Analysed participants: gradable follow-up scan and centerlines and lumen. Each cell: n (% of the "
         "participants in the table); counts 1-4 shown as <5. The nine segments of the models are the proximal, "
         "mid and distal LAD, LCx and RCA.\n"]
    for group, key in GROUPS.items():
        ids = m[key][m[key] & m["gradable"] & m["has"]].index
        for visit, df in [("follow-up", fu)]:
            G = segment_grades(df, ids)
            L += [f"## {group}: {visit} grade (n = {count(len(ids))})\n",
                  "| segment | " + " | ".join(LOCATION_COLS) + " |", "|---|" + "---|" * len(LOCATION_COLS)]
            for s in SEGMENTS:
                L.append(f"| {SEG_NAMES[s]} | " + " | ".join(helpers.n_pct((G[s] == c).sum(), len(ids))
                                                            for c in LOCATION_COLS) + " |")
            L.append("")
    return "\n".join(L)


def outcome_report(flow, bl_path, fu_path):
    L = ["# Results 01 counts on the corrected sheets (data_chapter.py outcome_counts)\n",
         f"BL: `{Path(bl_path).name}`; FU: `{Path(fu_path).name}`. Aggregates only; counts 1-4 shown as <5. "
         "Percentages of the gradable follow-up scans.\n"]
    for group, rows in flow.items():
        L += [f"## {group}\n", "| | all | with centerlines and lumen |", "|---|---|---|"]
        base = dict((lab, (a, b)) for lab, a, b in rows).get("gradable follow-up scan")
        for lab, a, b in rows:
            if base and lab not in ("in the group", "gradable follow-up scan"):
                a, b = helpers.n_pct(a, base[0]), helpers.n_pct(b, base[1])
            else:
                a, b = count(a), count(b)
            L.append(f"| {lab} | {a} | {b} |")
        L.append("")
    return "\n".join(L)


SANKEY_FILES = {"plaque-free at baseline": ("outcome_sankey_plaque_free", "Plaque-free at baseline")}


def sankey_nodes(rows, title):
    """Columns of (label, n, kind) and flows (from, to, n) of one baseline group: the group, then the gradable
    follow-up scans, then those with centerlines and lumen, then their outcome. kind: main, out (leaves), plaque or
    none."""
    a = {lab: (x, y) for lab, x, y in rows}
    n, g, l = a["in the group"][0], a["gradable follow-up scan"][0], a["gradable follow-up scan"][1]
    pl, cl = a["developed plaque"][1], a["no plaque at follow-up (every segment none)"][1]
    cols = [[(title, n, "main")],
            [("Gradable follow-up scan", g, "main"), ("No gradable follow-up scan", n - g, "out")],
            [("Centerlines and lumen", l, "main"), ("No centerlines or lumen", g - l, "out")],
            [("Developed plaque", pl, "plaque"), ("No plaque", cl, "none")]]
    flows = [((0, 0), (1, 0), g), ((0, 0), (1, 1), n - g), ((1, 0), (2, 0), l), ((1, 0), (2, 1), g - l),
             ((2, 0), (3, 0), pl), ((2, 0), (3, 1), cl)]
    return cols, flows


SEGMENT_SANKEY_FILES = {"clean": "segment_sankey_plaque_free"}


def segment_counts(bl, fu, have, F, which):
    """The segment rows of the curvature model's cohort (helpers.cohort, which = plaque_free or plaque): the
    analysed participants x the nine segments, then graded at follow-up, with curvature, with the risk factors and a
    follow-up > 0 (the model rows, as s06.analysis_rows), their follow-up grade, and per segment the model rows
    with plaque (minimal or worse, the outcome of s06). Returns a dict of counts."""
    _, P, S = helpers.cohort(bl, fu, have, F, which)
    graded = S["y"].notna()
    curv = graded & S["T"].notna()
    rows, _ = helpers.models(P, S)
    model = pd.Series(False, index=S.index)
    model[rows.index[rows["id"].map(P["years"]) > 0]] = True
    R = helpers.ranks(fu.reindex(S["id"].unique()), helpers.SEGS)
    grade = pd.Series([R.at[i, sg] for i, sg in zip(S["id"], S["seg"])], index=S.index)[model]
    pl = grade >= 1
    return {"participants": int(S["id"].nunique()), "rows": len(S), "graded": int(graded.sum()),
            "curvature": int(curv.sum()), "model": int(model.sum()), "plaque": int(pl.sum()),
            "minimal": int((grade == 1).sum()), "mild": int((grade == 2).sum()),
            "moderate or worse": int((grade >= helpers.MODERATE).sum()), "none": int((grade == 0).sum()),
            "by segment": {sg: int((pl & (S.loc[model, "seg"] == sg)).sum()) for sg in helpers.SEGS}}


OTHER_SEGS = tuple(sg for sg in SEGMENTS if sg not in helpers.SEGS)  # LM and the side branches


def plaque_segments(bl, fu, linked, analysed=None):
    """{group key: counts} of the segments graded minimal or worse at follow-up, all 17, of the participants of the
    participant Sankey's outcome column (the group, a gradable follow-up scan, centerlines and lumen), or of the
    analysed ids when given (the analysed cohort of Results, as the flowchart): per segment of the nine, the other
    segments together and one by one, and the participants with plaque; and the same per follow-up grade (minimal,
    mild, moderate or worse; SANKEY_GRADES) for the third column of the segment Sankey (2026-12-10, user)."""
    m = outcome_masks(bl, fu, linked)
    out = {}
    for key in GROUPS.values():
        ids = m[key].index[m[key] & m["gradable"] & m["has"]]
        if analysed is not None:
            ids = ids.intersection(analysed)
        R = helpers.ranks(fu.reindex(ids), SEGMENTS)
        pl = R >= 1
        grade = {g: (R >= lo) & (R <= hi) for g, lo, hi in SANKEY_GRADES}
        out[key] = {"participants": int(pl.any(axis=1).sum()), "plaque": int(pl.to_numpy().sum()),
                    "by segment": {sg: int(pl[sg].sum()) for sg in helpers.SEGS},
                    "other": int(pl[list(OTHER_SEGS)].to_numpy().sum()),
                    "other by segment": {sg: int(pl[sg].sum()) for sg in OTHER_SEGS},
                    "by segment grade": {sg: {g: int(G[sg].sum()) for g, G in grade.items()} for sg in helpers.SEGS},
                    "other grade": {g: int(G[list(OTHER_SEGS)].to_numpy().sum()) for g, G in grade.items()},
                    "other by segment grade": {sg: {g: int(G[sg].sum()) for g, G in grade.items()} for sg in OTHER_SEGS}}
    return out


def analysed_ids(bl, fu, folder):
    """The ids of the analysed cohort of Results (helpers.cohort status analysed, every risk factor and the
    follow-up time: the 966 of the flowchart), from the s04 rows in folder, or None without them."""
    if not (Path(folder) / "cohort_features.csv").exists():
        return None
    have, F = helpers.load_rows(folder)
    _, P, _ = helpers.cohort(bl, fu, have, F, "plaque_free")
    return P.index[(P["status"] == "analysed") & P["risk_ok"]]


def plaque_report(counts):
    """outcome_counts.md section: the segments with plaque of the segment Sankey, all 17."""
    L = ["## Segments with plaque at follow-up, all 17 (the segment Sankey)\n",
         "The analysed cohort (gradable follow-up scan, centerlines and lumen, every risk factor and the follow-up "
         "time; without the s04 rows only the first two); every segment graded minimal or worse counts once, so a "
         "participant can count in several segments.\n"]
    for group, key in GROUPS.items():
        n = counts[key]
        L += [f"### {group}: {n['plaque']} segments with plaque in {n['participants']} participants\n"]
        L += helpers.md_table(["segment", "with plaque"],
                              [(helpers.SEG_LABEL[sg], k) for sg, k in n["by segment"].items()]
                              + [(SEG_NAMES[sg], k) for sg, k in n["other by segment"].items()])
        grades = [g for g, _, _ in SANKEY_GRADES]  # the third column of the Sankey (2026-12-10, user)
        L += ["\nBy follow-up grade (the third column of the segment Sankey):\n"]
        L += helpers.md_table(["segment", *grades],
                              [(helpers.SEG_LABEL[sg], *(d[g] for g in grades)) for sg, d in n["by segment grade"].items()]
                              + [("Other segments", *(n["other grade"][g] for g in grades))]
                              + [(SEG_NAMES[sg], *(d[g] for g in grades)) for sg, d in n["other by segment grade"].items()])
    return "\n".join(L)


# Follow-up grades of the third Sankey column: (label, lowest rank, highest rank) of helpers.ranks
SANKEY_GRADES = (("Minimal", 1, 1), ("Mild", 2, 2), ("Moderate or worse", helpers.MODERATE, np.inf))


def segment_nodes(n):
    """Columns and flows of the segment Sankey from plaque_segments counts n: every segment with plaque into the
    nine segments, all nine, and the other segments together (2026-12-09, user: "should just be from n obstructive
    segments it goes into these 9", then "make also one going to other segments, and include all segments that are
    obstructive in the count"; any plaque since 2026-12-10). With "by segment grade" in n, a third column splits each
    segment into its follow-up grade, minimal, mild or moderate or worse (2026-12-10, user: "for each segment go into
    severity grade"), in purple shades light to dark (helpers.group_colours)."""
    ends = [(helpers.SEG_LABEL[sg], k) for sg, k in n["by segment"].items()] + [("Other segments", n["other"])]
    cols = [[("Segments with plaque", n["plaque"], "plaque")],
            [(lab, k, "plaque") for lab, k in ends]]
    flows = [((0, 0), (1, r), k) for r, (_, k) in enumerate(ends)]
    if "by segment grade" in n:
        per = [n["by segment grade"][sg] for sg in n["by segment"]] + [n["other grade"]]
        grades = [g for g, _, _ in SANKEY_GRADES]
        cols.append([(g, sum(d[g] for d in per), f"grade{i}") for i, g in enumerate(grades)])
        flows += [((1, r), (2, i), d[g]) for r, d in enumerate(per) for i, g in enumerate(grades)]
    return cols, flows


GRADE_BARS_FILES = {"clean": "segment_grades_plaque_free"}
GRADE_BARS_ALL_FILES = {"clean": "segment_grades_all_plaque_free"}


def draw_grade_bars(n, stem):
    """Stacked horizontal bars of the segments with plaque (plaque_segments counts n): one bar per segment of the nine
    and one for the other segments, split into the follow-up grades of SANKEY_GRADES in purple shades light to dark,
    with each part's count inside it when it fits (2026-12-10, user: "have the stacked chart [as] also so I can
    compare" with the segment Sankey). Exact counts: check the data rules before it leaves the server."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    grades = [g for g, _, _ in SANKEY_GRADES]
    labels = [helpers.SEG_LABEL[sg] for sg in n["by segment grade"]] + ["Other segments"]
    counts = np.array([[d[g] for g in grades] for d in n["by segment grade"].values()] + [[n["other grade"][g] for g in grades]])
    colours = helpers.group_colours(3)
    fig, ax = plt.subplots(figsize=(helpers.FIG_W, 0.22 * len(labels) + 0.8), constrained_layout=True)
    y = np.arange(len(labels))
    left = np.zeros(len(labels))
    for j, g in enumerate(grades):
        ax.barh(y, counts[:, j], left=left, height=0.65, color=colours[j], label=g, lw=0)
        for yy, x0, k in zip(y, left, counts[:, j]):
            if k >= 0.04 * counts.sum(axis=1).max():
                ax.text(x0 + k / 2, yy, str(k), ha="center", va="center", fontsize=7,
                        color="white" if j else helpers.INK)
        left += counts[:, j]
    for yy, tot in zip(y, left):
        ax.text(tot + 0.01 * left.max(), yy, str(int(tot)), ha="left", va="center", fontsize=7.5, color=helpers.INK2)
    ax.set_yticks(y, labels, fontsize=8)
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Segments with plaque at follow-up", fontsize=8.5, color=helpers.INK2)
    ax.set_xlim(0, left.max() * 1.08)
    helpers.style(ax)
    ax.spines["left"].set_visible(False)
    from matplotlib.ticker import MaxNLocator
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    fig.legend(*ax.get_legend_handles_labels(), loc="outside upper center", ncol=3, frameon=False, fontsize=7.5)
    return helpers.save(fig, stem)


def draw_grade_bars_all(n, stem):
    """As draw_grade_bars with one bar for each of the 17 segments: the nine segments of the LAD, the LCx and the RCA
    in the purple grade shades, then the LM and the side branches one by one in grey shades light to dark (2026-12-19,
    user: "for all 18 segments [...] the other not included [...] shades of grey and leave only the lad, lcx and rca
    in colour"; the sheets hold 17). Exact counts: check the data rules before it leaves the server."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator
    grades = [g for g, _, _ in SANKEY_GRADES]
    per = {**{helpers.SEG_LABEL[sg]: d for sg, d in n["by segment grade"].items()},
           **{SEG_NAMES[sg]: d for sg, d in n["other by segment grade"].items()}}
    labels = list(per)
    counts = np.array([[d[g] for g in grades] for d in per.values()])
    nine = len(n["by segment grade"])
    purple = helpers.group_colours(3)
    grey = [helpers.tint(helpers.MUTED, 0.6), helpers.MUTED, helpers.darken(helpers.MUTED, 0.45)]
    gap = 0.3  # space between the nine segments and the others
    y = np.arange(len(labels)) + np.where(np.arange(len(labels)) >= nine, gap, 0)
    fig, ax = plt.subplots(figsize=(helpers.FIG_W, 0.2 * len(labels) + 0.8), constrained_layout=True)
    fig.get_layout_engine().set(h_pad=0.01, hspace=0)  # legend close to the bars (2026-12-19, user: less air)
    left = np.zeros(len(labels))
    big = counts.sum(axis=1).max()
    for j in range(len(grades)):
        colours = [purple[j] if r < nine else grey[j] for r in range(len(labels))]
        ax.barh(y, counts[:, j], left=left, height=0.65, color=colours, lw=0)
        for yy, x0, k in zip(y, left, counts[:, j]):
            if k >= 0.04 * big:
                ax.text(x0 + k / 2, yy, str(k), ha="center", va="center", fontsize=7,
                        color="white" if j else helpers.INK)
        left += counts[:, j]
    for yy, tot in zip(y, left):
        ax.text(tot + 0.01 * left.max(), yy, str(int(tot)), ha="left", va="center", fontsize=7.5, color=helpers.INK2)
    ax.set_yticks(y, labels, fontsize=8)
    for t in ax.get_yticklabels()[nine:]:
        t.set_color(helpers.INK2)
    ax.set_ylim(y[-1] + 0.45, y[0] - 0.45)  # no margin above the first bar or below the last
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Segments with plaque at follow-up", fontsize=8.5, color=helpers.INK2)
    ax.set_xlim(0, max(left.max(), 1) * 1.08)
    helpers.style(ax)
    ax.spines["left"].set_visible(False)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    # legend: each grade as its purple and its grey patch side by side
    handles = [(Patch(color=purple[j]), Patch(color=grey[j])) for j in range(len(grades))]
    from matplotlib.legend_handler import HandlerTuple
    fig.legend(handles, grades, loc="outside upper center", ncol=3, frameon=False, fontsize=7.5,
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0)}, handlelength=2.4)
    return helpers.save(fig, stem)


def draw_sankey(rows, title, path):
    """One Sankey diagram of a baseline group (outcome_flow rows) -> path.pdf and path.png, matplotlib only
    (2026-12-07, user: the plotly version gave only HTML on the server, kaleido found no Chrome; this keeps its
    look: thin nodes, curved translucent bands, outcome labels beside their nodes). Labels show the counts with
    1-4 as <5 until 2026-12-09; since then (user: "just write how many there are no below 5 and no percentages,
    write all 9 segments") the exact counts and no percentages, and all nine segments, also those with none. The
    figure then holds counts of 1-4: check the data rules (MIN_CELL) before it leaves the server."""
    draw_flow(*sankey_nodes(rows, title), path)


def draw_flow(cols, flows, path):
    """Draw columns of (label, n, kind) nodes joined by flows (from, to, n) -> path.pdf and .png. The columns of
    kind main and out come first (leaving nodes above the main path); the first column without a main node is the
    outcome, placed beside the main node it comes from; any later column (one node per segment) is spread over the
    whole height. Every node of the last column is drawn, also with n = 0."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from helpers import darken, tint
    from figure_colours import INK, INK2, MUTED, SERIES
    fill = {"main": tint(MUTED, 0.55), "out": tint(MUTED, 0.85), "plaque": darken(SERIES[2], 0.15),
            "none": tint(MUTED, 0.3), **{f"grade{i}": c for i, c in enumerate(helpers.group_colours(3))}}
    total = cols[0][0][1]
    if total == 0:
        return
    nc = len(cols)
    oc = max(1, next(c for c, col in enumerate(cols) if all(kind != "main" for _, _, kind in col)))  # outcome column
    xs = (*np.linspace(0, 0.62, oc + 1), 0.86) if nc > oc + 1 else tuple(np.linspace(0, 1.0, nc))  # x of the columns
    w, gap, min_sep = 0.012, 0.06, (0.085 if nc > oc + 1 else 0.14)  # node width; y units
    scale = 1 / max(total * (1 + 2 * gap), *(sum(k for _, k, _ in col) + (len(col) - 1) * gap * total
                                             for col in cols))  # node height per unit; the tallest column fits
    node = {}  # (col, row) -> [top, height]; y runs downwards from 0
    for c, col in enumerate(cols):
        top = node[(oc - 1, 0)][0] if c == oc else 0.0  # the outcomes beside the node they come from
        prev = None
        spread = c >= oc  # labelled columns: labels at least min_sep apart (small nodes are thin)
        sep = min(min_sep, 0.97 / max(len(col) - 1, 1))
        for r in sorted(range(len(col)), key=lambda r: col[r][2] != "out"):  # leaving nodes above the main path
            k = col[r][1]
            if k == 0 and c < nc - 1:  # the last column is drawn whole, also n = 0
                continue
            h = k * scale
            if spread and prev is not None:
                top = max(top, prev + sep - h / 2)
            node[(c, r)] = [top, h]
            prev = top + h / 2
            top += h + gap * total * scale
    for cc in range(oc, nc):  # keep the outcomes inside the plot
        last = max((v[0] + v[1] for (c, _), v in node.items() if c == cc), default=0)
        for key in [k for k in node if k[0] == cc and last > 1.0]:
            node[key][0] -= last - 1.0

    # 2026-12-10 (user: results figures restyled): the segment Sankey drawn at the width it is included at
    #   (0.75 of the text width), so its fonts match the other figures
    fig, ax = plt.subplots(figsize=(0.75 * helpers.FIG_W, 3.0) if nc == 2 else (helpers.FIG_W, 3.6 if nc > oc + 1 else 2.75))
    fig.subplots_adjust(left=0.01, right=0.80, top=0.97, bottom=0.03)
    ax.set_axis_off()
    ax.set_xlim(-0.005, 1.0 + w + 0.005)
    y_lo = min(0.0, min(t for t, _ in node.values()))  # the nodes set the height (label spacing can push them out)
    y_hi = max(1.0, max(t + h for t, h in node.values()))
    ax.set_ylim(y_hi + 0.03, y_lo - 0.03)
    out_used, in_used = {}, {}
    t = np.linspace(0, 1, 80)
    ease = t * t * (3 - 2 * t)  # smoothstep: flat at both nodes
    flows = sorted((f for f in flows if f[2] and f[0] in node and f[1] in node), key=lambda f: node[f[1]][0])
    for src, dst, k in flows:  # bands leave a node in the order of their targets, top to bottom
        h = k * scale
        y0 = node[src][0] + out_used.get(src, 0)
        y1 = node[dst][0] + in_used.get(dst, 0)
        out_used[src] = out_used.get(src, 0) + h
        in_used[dst] = in_used.get(dst, 0) + h
        x = xs[src[0]] + w + (xs[dst[0]] - xs[src[0]] - w) * t
        yt = y0 + (y1 - y0) * ease
        ax.fill_between(x, yt, yt + h, color=fill[cols[dst[0]][dst[1]][2]], alpha=0.4, lw=0)
    for (c, r), (top, h) in node.items():
        lab, k, kind = cols[c][r]
        ax.add_patch(Rectangle((xs[c], top), w, max(h, 0.002), fc=fill[kind], ec=darken(fill[kind], 0.2), lw=0.4))
        n_txt = f"$n$ = {k}"  # exact counts, no percentages (2026-12-09, user)
        last = c > oc and c == nc - 1
        middle = c == oc and nc > oc + 1  # the segment column of the segment Sankey with its grade column
        # 2026-12-10 (user: segments into severity grade): the middle labels sit left of their nodes on one line, so
        #   the bands into the grades stay visible
        ax.text(xs[c] - 0.006 if middle else xs[c] + w + 0.008, top + h / 2,
                f"{lab}, {n_txt}" if last or middle else f"{lab}\n{n_txt}",
                ha="right" if middle else "left", va="center", fontsize=7.5 if last or middle or nc > 5 else 8,
                color=INK if kind == "plaque" or kind.startswith("grade") else INK2, linespacing=1.3, clip_on=False,
                zorder=3, bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.85) if middle else None)
    fig.savefig(f"{path}.pdf")
    fig.savefig(f"{path}.png", dpi=200)
    plt.close(fig)


def check_outcome_counts():
    ids = [str(i) for i in range(1, 61)]
    bl = pd.DataFrame({"ct_cag_sis": [0] * 40 + [1] * 20, "ct_cag_sss": [0] * 40 + [1] * 20}, index=ids)
    bl["ct_cag_plad_stenosis"] = ["none"] * 40 + ["mild"] * 15 + ["moderate"] * 5
    fu = pd.DataFrame({"ct_cag_uneval": 0, "ct_cag_plad_stenosis": "none"}, index=ids)
    fu.loc[ids[:10], "ct_cag_plad_stenosis"] = "severe"   # 10 plaque-free develop plaque (severe)
    fu.loc[ids[10:15], "ct_cag_plad_stenosis"] = "mild"   # 5 plaque-free develop plaque (mild)
    fu.loc[ids[30:33], "ct_cag_plad_stenosis"] = "minimal"  # 3 develop minimal plaque (no centerlines)
    fu.loc[ids[15:20], "ct_cag_uneval"] = 1               # 5 plaque-free not gradable
    fu.loc[ids[40:47], "ct_cag_plad_stenosis"] = "moderate"  # minimal/mild group: not counted any more
    fu["ct_cag_lm_stenosis"] = "none"
    fu.loc[ids[33], "ct_cag_lm_stenosis"] = "minimal"     # 1 develops plaque only in the LM (no centerlines)
    linked = set(ids[:30] + ids[40:52])
    flow = outcome_flow(bl, fu, linked)
    assert list(flow) == ["all BL participants", "plaque-free at baseline"], list(flow)
    got = {lab: (a, b) for lab, a, b in flow["plaque-free at baseline"]}
    assert got["in the group"] == (40, 30) and got["gradable follow-up scan"] == (35, 25), got
    assert got["developed plaque"] == (19, 15) and got["no plaque at follow-up (every segment none)"] == (16, 10), got
    assert got["plaque: Proximal LAD only"] == (18, 15), got
    assert got["plaque: only outside the nine segments (LM or side branches)"] == (1, 0), got
    assert sum(got[lab][0] for _, lab in PL_WHERE) == got["developed plaque"][0], got
    pl = plaque_segments(bl, fu, linked)["clean"]
    assert pl["by segment"]["plad"] == 15 and pl["plaque"] == 15 and pl["other"] == 0, pl
    assert pl["by segment grade"]["plad"] == {"Minimal": 0, "Mild": 5, "Moderate or worse": 10}, pl
    cols, flows = segment_nodes(pl)
    assert [k for _, k, _ in cols[2]] == [0, 5, 10] and sum(k for a, _, k in flows if a[0] == 1) == pl["plaque"], cols
    pl = plaque_segments(bl, fu, linked, pd.Index(ids[:5]))["clean"]  # the analysed cohort only
    assert pl["plaque"] == 5 and pl["participants"] == 5, pl
    cols, flows = sankey_nodes(flow["plaque-free at baseline"], "Plaque-free at baseline")
    assert [k for _, k, _ in cols[3]] == [15, 10], cols
    print(outcome_report(flow, "BL.xlsx", "FU.xlsx"))
    where = location_report(bl, fu, linked)
    assert "| proximal LAD | 15 (60.0) | 0 (0.0) | 5 (20.0) | 10 (40.0)" not in where  # shares of n analysed
    assert "| proximal LAD | 10 (40.0) | 0 (0.0) | 5 (20.0) | 10 (40.0) | 0 (0.0) | 0 (0.0) |" in where, where
    print(where)
    return flow


def segment_report(counts):
    """outcome_counts.md section: the segment flow of each cohort (exact counts, as the segment Sankey)."""
    L = ["## Segment rows of the curvature model\n"]
    for which, n in counts.items():
        L += [f"### {helpers.COHORTS[which]} ({n['participants']} analysed participants)\n"]
        L += helpers.md_table(["step", "segment rows"],
                              [("analysed participants x nine segments", n["rows"]), ("graded at follow-up", n["graded"]),
                               ("with curvature", n["curvature"]), ("curvature model rows", n["model"]),
                               ("plaque (minimal or worse)", n["plaque"]), ("minimal", n["minimal"]),
                               ("mild", n["mild"]), ("moderate or worse", n["moderate or worse"]),
                               ("no plaque", n["none"])]
                              + [(f"plaque: {helpers.SEG_LABEL[sg]}", k) for sg, k in n["by segment"].items()])
    return "\n".join(L)


def check_segment_counts(figures=None):
    """The segment flow on helpers.synthetic: the model rows are those of s06.analysis_rows."""
    import s06_association_prediction as s06
    bl, fu, have, F = helpers.synthetic()
    n = segment_counts(bl, fu, have, F, "plaque_free")
    _, P, S = helpers.cohort(bl, fu, have, F, "plaque_free")
    C, _, _ = s06.analysis_rows(P, S)
    assert n["model"] == len(C) and n["plaque"] == int(C["y"].sum()), (n, len(C), C["y"].sum())
    assert n["rows"] >= n["graded"] >= n["curvature"] >= n["model"]
    assert n["model"] == n["plaque"] + n["none"]
    assert n["plaque"] == n["minimal"] + n["mild"] + n["moderate or worse"]
    assert sum(n["by segment"].values()) == n["plaque"] and len(n["by segment"]) == 9
    print(segment_report({"plaque_free": n}))


def main_outcome_counts():
    ap = argparse.ArgumentParser(description=DOC_OUTCOME_COUNTS, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bl", default=BL_PATH)
    ap.add_argument("--fu", default=FU_PATH, help="FU sheet (default FU_PATH, the DL_inc_meta file)")
    ap.add_argument("--out", default=str(Path(OUT_DIR) / "outcome_counts.md"))
    ap.add_argument("--figures", default=str(Path(OUT_DIR) / "figures"),
                    help="folder for the two Sankey diagrams (outcome_sankey_plaque_free, segment_sankey_plaque_free)")
    ap.add_argument("--rows", default=str(Path(OUT_DIR) / "outcome_counts_rows"),
                    help="folder for plaque_by_segment.csv (one row per participant; stays on the server)")
    ap.add_argument("--ct-rows", default=str(Path(OUT_DIR) / "cohort_tables"),
                    help="folder of the s04 cohort rows (cohort --rows), for the segment flow of the curvature model")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.check:
        check_segment_counts(args.figures if "--figures" in sys.argv else None)
        flow = check_outcome_counts()
        if "--figures" in sys.argv:
            Path(args.figures).mkdir(parents=True, exist_ok=True)
            for group, (name, title) in SANKEY_FILES.items():
                draw_sankey(flow[group], title, Path(args.figures) / name)
            n = {"plaque": 120, "by segment": dict(zip(helpers.SEGS, (30, 25, 8, 9, 6, 2, 14, 12, 4))), "other": 10}
            n["by segment grade"] = {sg: {"Minimal": k - k // 2 - k // 5, "Mild": k // 2, "Moderate or worse": k // 5}
                                     for sg, k in n["by segment"].items()}
            n["other grade"] = {"Minimal": 6, "Mild": 3, "Moderate or worse": 1}
            n["other by segment grade"] = {sg: {"Minimal": k, "Mild": k // 2, "Moderate or worse": k // 4}
                                           for sg, k in zip(OTHER_SEGS, (2, 5, 3, 1, 4, 2, 0, 1))}
            draw_flow(*segment_nodes(n), Path(args.figures) / SEGMENT_SANKEY_FILES["clean"])  # made-up counts
            draw_grade_bars(n, Path(args.figures) / GRADE_BARS_FILES["clean"])
            draw_grade_bars_all(n, Path(args.figures) / GRADE_BARS_ALL_FILES["clean"])
        return None
    bl, fu = helpers.by_id(load(args.bl)), helpers.by_id(load(args.fu))
    missing = [c for c in ("ct_cag_sis", "ct_cag_sss") if c not in bl] + \
              [s for s in SEGMENTS if f"ct_cag_{s}_stenosis" not in fu]
    if missing:
        sys.exit(f"columns missing (BL sis/sss, FU ct_cag_<seg>_stenosis): {missing}; run sheets_probe")
    linked = {i for i in helpers.tracer_ids() if helpers.tracer_lumen(i).exists()}
    flow = outcome_flow(bl, fu, linked)
    text = outcome_report(flow, args.bl, args.fu)
    where = location_report(bl, fu, linked)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).with_name("plaque_location.md").write_text(where, encoding="utf-8")
    m = outcome_masks(bl, fu, linked)
    ids = bl.index[m["clean"] & m["gradable"] & m["has"]]
    per = pd.concat([segment_grades(bl, ids).add_prefix("BL_"), segment_grades(fu, ids).add_prefix("FU_")], axis=1)
    Path(args.rows).mkdir(parents=True, exist_ok=True)
    per.rename_axis("study_id").to_csv(Path(args.rows) / "plaque_by_segment.csv")
    Path(args.figures).mkdir(parents=True, exist_ok=True)
    for group, (name, title) in SANKEY_FILES.items():
        draw_sankey(flow[group], title, Path(args.figures) / name)
    analysed = analysed_ids(bl, fu, args.ct_rows)
    if analysed is None:
        print(f"no {Path(args.ct_rows) / 'cohort_features.csv'}: the segment Sankey counts every participant with a "
              "gradable follow-up scan and centerlines and lumen, not only the analysed cohort of Results")
    pl = plaque_segments(bl, fu, linked, analysed)
    for key, name in SEGMENT_SANKEY_FILES.items():
        if pl[key]["plaque"]:
            draw_flow(*segment_nodes(pl[key]), Path(args.figures) / name)
            draw_grade_bars(pl[key], Path(args.figures) / GRADE_BARS_FILES[key])
            draw_grade_bars_all(pl[key], Path(args.figures) / GRADE_BARS_ALL_FILES[key])
    text += "\n" + plaque_report(pl)
    seg = {}  # the segment flow of the curvature model needs the rows of s04
    for which, folder in (("plaque_free", args.ct_rows),):
        if not (Path(folder) / "cohort_features.csv").exists():
            print(f"no {Path(folder) / 'cohort_features.csv'}: run s04_statistical_model.py cohort --cohort {which} "
                  f"--rows {folder} first; its segment flow in outcome_counts.md skipped")
            continue
        have, F = helpers.load_rows(folder)
        seg[which] = n = segment_counts(bl, fu, have, F, which)
    if seg:
        text += "\n" + segment_report(seg)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    print(where)
    print(f"-> {args.out}, {Path(args.out).with_name('plaque_location.md')}; "
          f"per participant (server only) {Path(args.rows) / 'plaque_by_segment.csv'}")


# ====================================================================================================
# command line
# ====================================================================================================

DOC_SHEET_COVERAGE = """How many participants with CoronaryExplorer centerlines (helpers.tracer_ids, BL) are in the visual-analysis
sheets (helpers.BL_PATH, FU_PATH), and how many sheet participants have no centerlines.

    python CGPS_data/thesis_final/data_chapter.py sheet_coverage [--out MD]
    python CGPS_data/thesis_final/data_chapter.py sheet_coverage --check   # made-up ids, needs no data

2026-12-10 (user): Kit excluded participants with unstable angina, a myocardial infarction, a PCI or self-reported
chest pain at baseline, and about a dozen for technical reasons (poor image quality, scan series never transferred),
probably when the sheets were made. Centerlines without a row in the sheets would show this. Counts only (1-4 as <5),
no ids; it says how many, not why. Writes results/sheet_coverage.md.
"""


def coverage_rows(tracer, bl, fu):
    """(label, count) rows of sheet_coverage from the sets of ids with centerlines and in the BL and FU sheets."""
    rows = [("BL centerlines (CoronaryExplorer)", len(tracer)), ("BL sheet", len(bl)), ("FU sheet", len(fu)),
            ("centerlines and in the BL sheet", len(tracer & bl)),
            ("centerlines, not in the BL sheet", len(tracer - bl)),
            ("centerlines, in neither sheet", len(tracer - bl - fu)),
            ("BL sheet, no centerlines", len(bl - tracer))]
    return [(lab, count(k)) for lab, k in rows]


def main_sheet_coverage():
    ap = argparse.ArgumentParser(description=DOC_SHEET_COVERAGE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="made-up ids, needs no data")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "sheet_coverage.md"))
    args = ap.parse_args()
    if args.check:
        rows = dict(coverage_rows({"1", "2", "3", "4", "5", "6", "7"}, {"1", "2", "8"}, {"1", "9"}))
        assert rows["centerlines and in the BL sheet"] == count(2) and rows["BL sheet, no centerlines"] == count(1)
        assert rows["centerlines, not in the BL sheet"] == 5 and rows["centerlines, in neither sheet"] == 5, rows
        print("sheet_coverage: all checks passed")
        return None
    bl, fu = helpers.cohort_sheets()
    tracer = {str(i) for i in helpers.tracer_ids()}
    rows = coverage_rows(tracer, {str(i) for i in bl.index}, {str(i) for i in fu.index})
    if not rows[3][1] or rows[3][1] == helpers.SMALL:  # almost no overlap: the id formats differ, not the participants
        print("WARNING: almost no centerline id is in the BL sheet; compare the id formats before reading the counts")
    text = "\n".join(["# Centerlines and the visual-analysis sheets\n", f"Sheets: {BL_PATH}, {FU_PATH}\n"]
                     + helpers.md_table(["", "participants"], rows))
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    return None


DOC_DATA_COUNTS = """The counts the Data chapter still lacks: CCTA volumes per visit (tab:data-overview, sec:data-cohort) and
the Medis trees and contour segments (sec:data-medis), with how many of each belong to the BL visual-analysis sheet.

    python CGPS_data/thesis_final/data_chapter.py data_counts [--root DIR] [--out MD]
    python CGPS_data/thesis_final/data_chapter.py data_counts --check   # made-up files, needs no data

2026-12-16 (user: "make code that can give the missing numbers"). Lists the files under --root (discover, as
hoe10y_qc; no volume is read). Volumes are counted per file and per participant; a participant with two volumes of
one visit counts once among the participants. Contour segments are the (visit, participant, segment) groups of
discover, lumen and outer wall together. Counts only (1-4 as <5), no ids. Writes results/data_counts.md.
Also (2026-12-16, user) the baseline-quality flags of the BL sheet (QUALITY_FLAGS; not read by any other script): per
flag the participants with it and how many of them have a BL volume, to see whether they are the sheet participants
without a volume (Data sec:data-cohort).
"""

QUALITY_FLAGS = ("quality_baseline_no_cta", "quality_baseline_cacs_only", "quality_baseline_cta_poor",
                 "quality_baseline_visual_analysis_valid")


def flag_rows(sheet, vol_ids):
    """(label, count) rows: per baseline-quality flag of the BL sheet, the participants with it and with a BL volume."""
    rows = []
    for c in QUALITY_FLAGS:
        if c not in sheet:
            rows.append((f"{c}: not in the sheet", 0))
            continue
        on = {str(i) for i in sheet.index[sheet[c].astype(str).str.strip().str.lower().isin(("true", "1", "1.0"))]}
        rows += [(f"{c}: participants", len(on)), (f"{c}: participants with a BL volume", len(on & vol_ids))]
    return [(lab, count(k)) for lab, k in rows]


def data_count_rows(niftis, trees, contours, bl):
    """(label, count) rows of data_counts from the discover() lists and the set of ids in the BL sheet."""
    rows = []
    for v in ("BL", "FU", "?"):
        ids = {x["id"] for x in niftis if x["visit"] == v and x["id"] is not None}
        rows += [(f"{v} volumes (files)", sum(x["visit"] == v for x in niftis)),
                 (f"{v} volumes: participants", len(ids)), (f"{v} volumes: participants in the BL sheet", len(ids & bl))]
    both = ({x["id"] for x in niftis if x["visit"] == "BL"} & {x["id"] for x in niftis if x["visit"] == "FU"}) - {None}
    rows += [("BL and FU volumes: participants", len(both)), ("BL and FU volumes: participants in the BL sheet", len(both & bl)),
             ("volumes without an id in the name", sum(x["id"] is None for x in niftis))]
    tree_ids = {t["id"] for t in trees if t["id"] is not None}
    seg = [k for k in contours if k[0] == "BL"]
    seg_ids = {pid for _, pid, _ in seg}
    rows += [("Medis trees (files)", len(trees)), ("Medis trees: participants", len(tree_ids)),
             ("Medis trees: participants in the BL sheet", len(tree_ids & bl)),
             ("Medis contour segments (BL)", len(seg)), ("Medis contour segments: participants", len(seg_ids)),
             ("Medis contour segments: participants with a tree", len(seg_ids & tree_ids)),
             ("Medis contour segments (not BL)", len(contours) - len(seg))]
    return [(lab, count(k)) for lab, k in rows]


def main_data_counts():
    ap = argparse.ArgumentParser(description=DOC_DATA_COUNTS, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="made-up files, needs no data")
    ap.add_argument("--root", default=helpers.ROOT)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "data_counts.md"))
    args = ap.parse_args()
    if args.check:
        nif = ([{"visit": "BL", "id": str(i)} for i in range(1, 9)] + [{"visit": "BL", "id": "1"}]
               + [{"visit": "FU", "id": str(i)} for i in range(1, 7)] + [{"visit": "?", "id": None}])
        trees = [{"id": str(i)} for i in range(1, 8)]
        contours = {("BL", str(i), s): {} for i in range(1, 7) for s in ("plad", "mlad")} | {("FU", "1", "plad"): {}}
        rows = dict(data_count_rows(nif, trees, contours, {str(i) for i in range(1, 8)}))
        assert rows["BL volumes (files)"] == 9 and rows["BL volumes: participants"] == 8, rows
        assert rows["BL volumes: participants in the BL sheet"] == 7 and rows["FU volumes: participants"] == 6, rows
        assert rows["BL and FU volumes: participants"] == 6 and rows["volumes without an id in the name"] == count(1)
        assert rows["Medis contour segments (BL)"] == 12 and rows["Medis contour segments: participants"] == 6, rows
        assert rows["Medis contour segments (not BL)"] == count(1), rows
        sheet = pd.DataFrame({"quality_baseline_no_cta": [True] * 6 + [False] * 2,
                              "quality_baseline_cacs_only": ["False"] * 8}, index=[str(i) for i in range(1, 9)])
        flags = dict(flag_rows(sheet, {str(i) for i in range(4, 12)}))
        assert flags["quality_baseline_no_cta: participants"] == 6, flags
        assert flags["quality_baseline_no_cta: participants with a BL volume"] == count(3), flags
        assert flags["quality_baseline_cacs_only: participants"] == 0, flags
        assert "quality_baseline_cta_poor: not in the sheet" in flags, flags
        print("data_counts: all checks passed")
        return None
    found = discover(args.root)
    bl, _ = helpers.cohort_sheets()
    rows = data_count_rows(found["niftis"], found["trees"], found["contours"], {str(i) for i in bl.index})
    rows += flag_rows(bl, {x["id"] for x in found["niftis"] if x["visit"] == "BL" and x["id"] is not None})
    text = "\n".join(["# Data chapter counts\n", f"Root: {args.root}. BL sheet: {BL_PATH}\n"]
                     + helpers.md_table(["", "n"], rows))
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    return None


COMMANDS = {
    "data_counts": main_data_counts,
    "centerline_qc": main_centerline_qc,
    "hoe10y_qc": main_hoe10y_qc,
    "stats": main_stats,
    "clean_count": main_clean_count,
    "clean_location": main_clean_location,
    "medis_match": main_medis_match,
    "medis_missing": main_medis_missing,
    "contour_coverage": main_contour_coverage,
    "sheets_probe": main_sheets_probe,
    "outcome_counts": main_outcome_counts,
    "sheet_coverage": main_sheet_coverage,
}
CHECKS = ("sheets_probe", "outcome_counts", "sheet_coverage", "data_counts")  # the commands with a --check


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
