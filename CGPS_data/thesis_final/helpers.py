"""Shared functions of the CGPS_data scripts: everything that more than one section script (s01-s07,
data_chapter.py) or a thesis figure script uses. Each block was part of the module named in its banner
until 2026-12-06; that module's full description is DOC_<COMMAND> of the script that now runs it.

Blocks:
  cgps_stats                 disclosure rules (count, count_of, pct, suppress, describe), paths, sheet reading (load, num, yes)
  hoe10y_qc                  HØ_10Y files: ids, visits, grades, the sheets, Medis rings and trees, label codes
  centerline_qc              centerline file parsers (legacy VTK, VTP, JSON, XML), label normalisation, nearest point
  tracer_io                  the CoronaryExplorer reader: tracer ids, files, ostia, lumen surface, tree
  split_trunks               division of the LAD, LCx and RCA into proximal, mid and distal segments (graph, split)
  curvature_feature          curvature: Menger curvature profile and segment means (sec:method-curvature)
  bifurcation_angle          LM bifurcation angle (sec:method-angle)
  daughter_ratio             LAD/LCx asymmetry from the lumen surface (sec:method-ratio)
  split_check                Medis contours and visual reads per segment, for the split check and the contour coverage
  cohort_tables              feature rows per participant, the cohort and outcome, feature-row loading, report tables
  dominance_check            dominance group of a participant
  association_models         logistic GLM fit, likelihood ratio test, odds ratio with 95% CI
  curvature_covariates       FPCA of curves on a grid, means with CI, the figure style
  fpca_options               curvature profiles on a common grid per segment and artery
  profile_extremes_3d        segment grids of the curvature profiles
  baseline_plaque_geometry   plaque groups at baseline, risk-factor matrix, FPCA, score test, p-value formats
"""


from __future__ import annotations

import argparse
import fnmatch
import hashlib
import io
import json
import os
import random
import re
import sys
import tempfile
import traceback
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import check_grad, minimize
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.special import expit, logsumexp
from scipy.stats import chi2, t as tdist

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))  # figure_colours
from figure_colours import GRID, INK, INK2, SERIES, MUTED, PALETTE  # noqa: E402  (the thesis colour scheme)


# ====================================================================================================
# cgps_stats (was CGPS_data/cgps_stats.py)
# ====================================================================================================
# disclosure rules (count, count_of, pct, suppress, describe), paths, sheet reading (load, num, yes)
# Full description: DOC_STATS in data_chapter.py.


# ---- edit these three paths before running ----
# Kit's corrected files of 2026-12-07 (2,103 participants; the DL file is the follow-up visit, scans 2023-2026).
# They replace BL_anonymised.xlsx and FU_anonymised.xlsx (1,801 participants, mislabelled follow-up outcome).
BL_PATH = "/data/kimbr/HØ_10Y/Visual_Analysis_and_Patient_Characteristics/BL_inc_meta_corrected_anonymised_07_12_2026.xlsx"


FU_PATH = "/data/kimbr/HØ_10Y/Visual_Analysis_and_Patient_Characteristics/DL_inc_meta_corrected_anonymised_07_12_2026.xlsx"


OUT_DIR = "/home/s254124/thesis/data_exploration/results"


MIN_CELL = 5


QUARTILE_MIN = 10


TAIL_MIN = 20


GROUP_MIN = 20


SEGMENTS = ("lm", "plad", "mlad", "dlad", "d1", "d2", "im", "pcx", "om1", "mcx", "om2", "dcx",
            "prca", "mrca", "drca", "pda", "pla")


# ---------------------------------------------------------------- disclosure-safe primitives

SMALL = f"<{MIN_CELL}"


HIDDEN = "hidden"


def small(k):
    return 0 < k < MIN_CELL


def count(n):
    n = int(n)
    return SMALL if small(n) else n


def disclosive(k, n):
    """k out of n reveals too much: the rest (n - k) is small, or all of a small group."""
    return small(n - k) or (k == n and 0 < n < GROUP_MIN)


def count_of(k, n):
    k, n = int(k), int(n)
    return SMALL if small(k) else HIDDEN if disclosive(k, n) else k


def pct(k, n):
    k, n = int(k), int(n)
    if n == 0:
        return None
    return SMALL if small(k) else HIDDEN if disclosive(k, n) else round(100 * k / n, 1)


def suppress(t):
    """Counts table -> displayed values. Small cells become SMALL; then, while any row or column
    has exactly one hidden cell (recoverable from its total), its smallest other non-zero cell
    is hidden too."""
    t = np.asarray(t, dtype=int)
    primary = (t > 0) & (t < MIN_CELL)
    hide = primary.copy()
    lines = [np.s_[i, :] for i in range(t.shape[0])] + [np.s_[:, j] for j in range(t.shape[1])]
    changed = True
    while changed:
        changed = False
        for line in lines:
            h, v = hide[line], t[line]
            others = np.where(~h & (v > 0))[0]
            if h.sum() == 1 and len(others):
                h[others[np.argmin(v[others])]] = True  # h is a view into hide
                changed = True
    out = t.astype(object)
    out[primary] = SMALL
    out[hide & ~primary] = HIDDEN
    return out


def describe(x):
    """Mean/SD from MIN_CELL values, quartiles from QUARTILE_MIN, 5th/95th percentiles from TAIL_MIN
    (in small groups these lie close to single patients' values). Never min/max."""
    x = num(x).dropna()
    n = len(x)
    if n < MIN_CELL:
        return {"n": count(n)}
    q = x.quantile([0.05, 0.25, 0.5, 0.75, 0.95])
    quart, tail = n >= QUARTILE_MIN, n >= TAIL_MIN
    return {"n": n, "mean": x.mean(), "sd": x.std(), "p5": q[0.05] if tail else None,
            "p25": q[0.25] if quart else None, "median": q[0.5] if quart else None,
            "p75": q[0.75] if quart else None, "p95": q[0.95] if tail else None}


# ---------------------------------------------------------------- parsing

def num(s):
    if not pd.api.types.is_numeric_dtype(s):
        s = s.astype(str).str.strip().str.replace(",", ".", regex=False)
    return pd.to_numeric(s, errors="coerce")


def yes(s):
    if pd.api.types.is_numeric_dtype(s):
        return s.where(s.isna(), (s > 0).astype(float)).astype(float)
    words = {"1": 1.0, "yes": 1.0, "ja": 1.0, "true": 1.0, "y": 1.0,
             "0": 0.0, "no": 0.0, "nej": 0.0, "false": 0.0, "n": 0.0}
    t = s.astype(str).str.strip().str.lower()
    out = t.map(words)
    numeric = num(s)
    return out.fillna(numeric.where(numeric.isna(), (numeric > 0).astype(float)))


def load(path):
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in (".csv", ".tsv", ".txt"):
        df = pd.read_csv(path, sep=None, engine="python")
    elif suffix in (".xlsx", ".xls"):
        df = pd.read_excel(path)
    elif suffix == ".parquet":
        df = pd.read_parquet(path)
    elif suffix == ".dta":
        df = pd.read_stata(path)
    elif suffix == ".sas7bdat":
        df = pd.read_sas(path)
    else:
        raise SystemExit(f"unsupported file type: {path}")
    df.columns = [str(c).strip() for c in df.columns]
    return df.replace(r"^\s*$", np.nan, regex=True)


# ====================================================================================================
# hoe10y_qc (was CGPS_data/hoe10y_qc.py)
# ====================================================================================================
# HØ_10Y files: ids, visits, grades, the sheets, Medis rings and trees, label codes
# Full description: DOC_HOE10Y_QC in data_chapter.py.


# ---- edit these before running (or override with --root / --out) ----
ROOT = "/data/kimbr/HØ_10Y"


# ---- file naming (check against inventory.md) ----
SHEETS = {"BL": "Visual_Analysis_and_Patient_Characteristics/BL_inc_meta_corrected_anonymised_07_12_2026.xlsx",
          "FU": "Visual_Analysis_and_Patient_Characteristics/DL_inc_meta_corrected_anonymised_07_12_2026.xlsx"}


NIFTI_DIR = "NIFTI"


MEDIS_DIR = "Medis"


# per-segment contour files, e.g. Medis/Analysis_Processed/contours/BL_996_pLAD_lumen.vtk
CONTOUR_RE = re.compile(r"^(?P<visit>BL|FU)_(?P<id>\d+)_(?P<seg>.+)_(?P<kind>centerline|lumen|outer)\.vtk$", re.I)


VISIT_TOKENS = {"bl": "BL", "baseline": "BL", "fu": "FU", "followup": "FU", "10y": "FU"}


STENOSIS_CODES = {"none": 0, "minimal": 1, "mild": 2, "moderate": 3, "severe": 4, "occlusion": 5}


GRADES = ("none", "minimal", "mild", "moderate", "severe", "occlusion")


# ============================================================ small helpers
def norm_id(v):
    """study_id / file-name ID -> canonical string (leading zeros and '.0' dropped)."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    if isinstance(v, (int, np.integer)) or (isinstance(v, float) and v.is_integer()):
        return str(int(v))
    m = re.search(r"\d+", str(v))
    return str(int(m.group())) if m else None


def id_from_name(name):
    stem = re.sub(r"(\.[A-Za-z0-9]+)+$", "", Path(name).name)
    stem = re.sub(r"(?i)(^|[_\-\s])(bl|fu|baseline|followup)(?=$|[_\-\s])", "_", stem)
    return norm_id(stem)


def visit_from_path(rel):
    for tok in re.split(r"[/_\-.\s]+", str(rel).lower()):
        if tok in VISIT_TOKENS:
            return VISIT_TOKENS[tok]
    return "?"


def seg_key(tok):
    """Segment name from a file name or tree label -> spreadsheet segment key (plad, mcx, ...)."""
    if tok is None:
        return None
    name = ALIASES.get(norm_key(tok))
    if name is None and str(tok)[:1] not in "?#":
        name = normalise_label(tok)
    return (name or str(tok)).lower()


def grade_of(raw):
    """Visual stenosis cell -> 'none'..'occlusion', 'unevaluable', 'missing' or 'unrecognised'."""
    if raw is None or (isinstance(raw, float) and np.isnan(raw)):
        return "missing"
    t = re.sub(r"[\s-]+", "_", str(raw).strip().lower())
    if t.startswith("uneval"):
        return "unevaluable"
    if t in STENOSIS_CODES:
        return t
    try:
        return GRADES[int(float(t))]
    except (ValueError, IndexError):
        return "unrecognised"


# ============================================================ spreadsheets
def load_sheets(root):
    out = {}
    for v, rel in SHEETS.items():
        p = Path(root) / rel
        if p.exists():
            df = pd.read_excel(p)
            df.columns = [str(c).strip() for c in df.columns]
            out[v] = df.replace(r"^\s*$", np.nan, regex=True).copy()
    return out


def ring_geom(r):
    c = r.mean(0)
    _, S, Vt = np.linalg.svd(r - c, full_matrices=False)
    uv = (r - c) @ Vt[:2].T
    x, y = uv[:, 0], uv[:, 1]
    area = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
    step = np.linalg.norm(np.diff(r, axis=0), axis=1)
    return {"c": c, "normal": Vt[2], "basis": Vt, "uv": uv, "area": area,
            "planarity": S[2] / S[0] if S[0] > 0 else np.nan,
            "open_gap": np.linalg.norm(r[0] - r[-1]) / max(np.median(step) if len(step) else 1, 1e-6)}


def read_rings(path, cl=None):
    """Contour file -> list of rings (n,3), and how they were found."""
    v = read_vtk_legacy(Path(path).read_bytes())
    pts = v["points"]
    cells = [c for t in ("POLYGONS", "LINES") for c in v["cells"].get(t, []) if len(c) >= 3]
    if len(cells) > 1:
        return [pts[np.asarray(c)] for c in cells], "cells"
    for name, a in v["point_data"].items():  # an integer per-point ring index
        a = np.asarray(a)
        if a.ndim == 1 and len(a) == len(pts) and np.all(np.mod(a, 1) == 0) and 2 < len(np.unique(a)) < len(a) / 4:
            return [pts[a == k] for k in np.unique(a)], f"array {name}"
    if cl is not None and len(cl) > 1:  # group points by their nearest segment-centerline point
        _, j = nearest(pts, cl)
        j = np.ravel(j)
        rings = []
        for k in np.unique(j):
            r = pts[j == k]
            if len(r) >= 6:  # order around the centroid
                g = ring_geom(r)
                r = r[np.argsort(np.arctan2(g["uv"][:, 1], g["uv"][:, 0]))]
                rings.append(r)
        return rings, "nearest centerline"
    return [pts], "single"


def tree_points(path):
    polys, _ = parse_member(path.name, path.read_bytes())
    return [(p.pts, [seg_key(normalise_label(l)) if normalise_label(l) else None for l in p.labels])
            for p in polys if len(p.pts) >= 2]


# ============================================================ tree topology (main process)
def read_label_codes(items):
    """Parse each (key, path) tree once and pool the label-code names over all files, so a code a file
    uses without naming it (e.g. a bare 8) gets the name other files give it (dLAD). Call before
    tree_points, or unnamed codes stay '#n'."""
    raw, code_use, parsed, errors = Counter(), defaultdict(lambda: {"names": Counter(), "files": 0, "unnamed": 0, "points": 0}), {}, {}
    for key, path in items:
        try:
            polys, meta = parse_member(path.name, path.read_bytes())
            count_codes(polys, meta, code_use)
            raw.update(str(l) for p in polys for l in p.labels)
            parsed[key] = polys
        except Exception as ex:  # noqa: BLE001
            errors[key] = f"{type(ex).__name__}: {ex}"[:300]
    decide_numbering(raw)
    for c, u in code_use.items():
        if u["names"]:
            _code_names[c] = u["names"].most_common(1)[0][0]
    _code_names.update(CODE_NAMES)
    return parsed, errors, raw


# ====================================================================================================
# centerline_qc (was CGPS_data/centerline_qc.py)
# ====================================================================================================
# centerline file parsers (legacy VTK, VTP, JSON, XML), label normalisation, nearest point
# Full description: DOC_CENTERLINE_QC in data_chapter.py.


LABEL_NUMBERING = "auto"


CODE_NAMES = {}


LABEL_HINTS = ("label", "segment", "seg", "class", "name", "vessel", "artery", "branch", "type",
               "tag", "id")


RADIUS_HINTS = ("radius", "maximuminscribed", "diameter")


GENERIC_KEYS = {"points", "point", "centerline", "centerlines", "centreline", "coordinates",
                "coords", "data", "path", "paths", "vertices", "nodes", "positions", "xyz",
                "branches", "segments", "lines", "items", "values", "polyline", "polylines"}


SCCT = {1: "pRCA", 2: "mRCA", 3: "dRCA", 4: "PDA", 5: "LM", 6: "pLAD", 7: "mLAD", 8: "dLAD",
        9: "D1", 10: "D2", 11: "pCX", 12: "OM1", 13: "mCX", 14: "OM2", 15: "PDA", 16: "PLA",
        17: "IM", 18: "PLA"}


ALIASES = {
    "lm": "LM", "lmca": "LM", "leftmain": "LM", "lmain": "LM", "mainstem": "LM", "lms": "LM",
    "plad": "pLAD", "ladp": "pLAD", "proximallad": "pLAD", "ladproximal": "pLAD", "lad1": "pLAD",
    "mlad": "mLAD", "ladm": "mLAD", "midlad": "mLAD", "ladmid": "mLAD", "lad2": "mLAD",
    "dlad": "dLAD", "ladd": "dLAD", "distallad": "dLAD", "laddistal": "dLAD", "lad3": "dLAD",
    "lad": "LAD", "leftanteriordescending": "LAD",
    "d1": "D1", "diag1": "D1", "diagonal1": "D1", "firstdiagonal": "D1",
    "d2": "D2", "diag2": "D2", "diagonal2": "D2", "seconddiagonal": "D2",
    "d3": "D3", "diag3": "D3", "diagonal3": "D3",
    "im": "IM", "ri": "IM", "ramus": "IM", "ramusintermedius": "IM", "intermediate": "IM",
    "pcx": "pCX", "plcx": "pCX", "pcfx": "pCX", "cxp": "pCX", "lcxp": "pCX", "proximalcx": "pCX",
    "proximallcx": "pCX", "lcx1": "pCX", "cx1": "pCX",
    "mcx": "mCX", "mlcx": "mCX", "cxm": "mCX", "lcxm": "mCX", "midcx": "mCX", "midlcx": "mCX",
    "lcx2": "mCX", "cx2": "mCX",
    "dcx": "dCX", "dlcx": "dCX", "cxd": "dCX", "lcxd": "dCX", "distalcx": "dCX",
    "distallcx": "dCX", "lcx3": "dCX", "cx3": "dCX",
    "cx": "CX", "lcx": "CX", "circumflex": "CX", "leftcircumflex": "CX",
    "om1": "OM1", "om2": "OM2", "om3": "OM3", "om": "OM1",
    "prca": "pRCA", "rcap": "pRCA", "proximalrca": "pRCA", "rca1": "pRCA",
    "mrca": "mRCA", "rcam": "mRCA", "midrca": "mRCA", "rca2": "mRCA",
    "drca": "dRCA", "rcad": "dRCA", "distalrca": "dRCA", "rca3": "dRCA",
    "rca": "RCA", "rightcoronary": "RCA", "rightcoronaryartery": "RCA",
    "pda": "PDA", "rpda": "PDA", "lpda": "PDA", "posteriordescending": "PDA",
    "pla": "PLA", "plb": "PLA", "rplb": "PLA", "lplb": "PLA", "pl": "PLA", "rpl": "PLA",
    "lpl": "PLA", "posterolateral": "PLA",
}


UNLABELLED = {"", "none", "nan", "null", "unknown", "unlabeled", "unlabelled", "other", "0", "-1",
              "background", "undefined", "na", "n/a"}


def ext(name):
    n = name.lower()
    for e in (".nii.gz", ".vtk.gz", ".json.gz", ".csv.gz"):
        if n.endswith(e):
            return e
    return Path(n).suffix


# ============================================================ parsing into polylines
class Poly:
    def __init__(self, pts, labels=None, radius=None, source="", explicit=True):
        self.pts = np.asarray(pts, float).reshape(-1, 3)
        n = len(self.pts)
        self.labels = list(labels) if labels is not None else [None] * n
        self.radius = None if radius is None else np.asarray(radius, float).reshape(-1)
        self.source = source
        self.explicit = explicit


NOT_LABELS = ("centerlineid", "groupid", "tractid", "blanking", "cellid", "pointid", "frenet",
              "abscissa", "curvature", "torsion", "normal", "tangent")


def label_like(name):
    n = name.lower()
    if any(x in n.replace("_", "") for x in NOT_LABELS):
        return False
    return any(h in n for h in LABEL_HINTS) and not any(h in n for h in RADIUS_HINTS)


def pick_label_array(arrays):
    """Choose the array that most looks like a segment label. arrays: {name: values}."""
    best, best_score = None, -1
    for name, v in arrays.items():
        if not label_like(name):
            continue
        v = np.asarray(v)
        if v.ndim > 1 and v.shape[1] != 1:
            continue
        n_unique = len(set(map(str, v.ravel()[:100000])))
        if n_unique > 64:
            continue
        n = name.lower()
        score = 3 if any(h in n for h in ("label", "segment", "class", "name", "vessel")) else 1
        if score > best_score:
            best, best_score = name, score
    return best


def pick_radius_array(arrays):
    for name, v in arrays.items():
        if any(h in name.lower() for h in RADIUS_HINTS) and np.asarray(v).ndim == 1:
            return name
    return None


def lookup_from_field(fd):
    """{code: "code:name"} from a string array like ["1:pRCA", "5:LM", ...] (Kit's segment_names)."""
    for v in fd.values():
        v = np.asarray(v, object).ravel()
        pairs = [re.match(r"^\s*(-?\d+)\s*:\s*(.+?)\s*$", str(x)) for x in v]
        if len(v) and all(pairs):
            return {int(m.group(1)): f"{m.group(1)}:{m.group(2)}" for m in pairs}
    return None


def coded_array(arrays, lookup):
    """A 1-component integer array whose values are (mostly) codes in the lookup."""
    for name, v in arrays.items():
        v = np.asarray(v)
        if v.dtype == object or v.ndim != 1 or not len(v) or not np.all(np.mod(v, 1) == 0):
            continue
        if np.isin(np.unique(v).astype(int), list(lookup)).mean() >= 0.8:
            return name
    return None


def polys_from_mesh(points, lines, point_arrays, cell_arrays, source, lookup=None):
    """Polylines from a VTK-style mesh: points (n,3), lines = list of index lists. lookup maps
    integer label codes to "code:name" strings."""
    lab_p = lab_c = None
    if lookup:
        lab_p = coded_array(point_arrays, lookup)
        lab_c = coded_array(cell_arrays, lookup) if lab_p is None else None
    if lab_p is None and lab_c is None:
        lab_p = pick_label_array(point_arrays)
        lab_c = pick_label_array(cell_arrays) if lab_p is None else None
    rad = pick_radius_array(point_arrays)
    if not lines:  # points only: treat as one ordered polyline
        lines = [list(range(len(points)))]
    out = []
    for ci, idx in enumerate(lines):
        if len(idx) < 2:
            continue
        idx = np.asarray(idx, int)
        if lab_p is not None:
            labels = [_scalar(point_arrays[lab_p][i]) for i in idx]
        elif lab_c is not None and ci < len(cell_arrays[lab_c]):
            labels = [_scalar(cell_arrays[lab_c][ci])] * len(idx)
        else:
            labels = None
        if lookup and labels is not None:
            labels = [lookup.get(int(l), l) if isinstance(l, (int, float, np.number)) and l == l else l
                      for l in labels]
        r = np.asarray(point_arrays[rad])[idx] if rad else None
        out.append(Poly(np.asarray(points)[idx], labels, r, source))
    meta = {"point_arrays": list(point_arrays), "cell_arrays": list(cell_arrays),
            "label_array": lab_p or lab_c, "label_lookup": bool(lookup), "n_lines": len(lines)}
    return out, meta


def _scalar(v):
    v = np.asarray(v).ravel()
    return v[0].item() if v.size and hasattr(v[0], "item") else (v[0] if v.size else None)


def parse_vtk_lib(data, e):
    try:
        import vtk
        from vtk.util.numpy_support import vtk_to_numpy
    except ImportError:
        return None
    import tempfile
    with tempfile.NamedTemporaryFile(suffix=e) as f:
        f.write(data)
        f.flush()
        r = vtk.vtkXMLPolyDataReader() if e == ".vtp" else vtk.vtkPolyDataReader()
        r.SetFileName(f.name)
        r.ReadAllScalarsOn() if hasattr(r, "ReadAllScalarsOn") else None
        r.ReadAllFieldsOn() if hasattr(r, "ReadAllFieldsOn") else None
        r.Update()
        pd_ = r.GetOutput()
    if pd_ is None or pd_.GetNumberOfPoints() == 0:
        return [], {"error": "vtk read no points"}
    pts = vtk_to_numpy(pd_.GetPoints().GetData())
    lines, ids = [], vtk.vtkIdList()
    ca = pd_.GetLines()
    ca.InitTraversal()
    while ca.GetNextCell(ids):
        lines.append([ids.GetId(i) for i in range(ids.GetNumberOfIds())])

    def arrays(attr):
        out = {}
        for i in range(attr.GetNumberOfArrays()):
            a = attr.GetAbstractArray(i)
            if a is None:
                continue
            if isinstance(a, vtk.vtkStringArray):
                out[a.GetName() or f"array{i}"] = np.array([a.GetValue(j) for j in range(a.GetNumberOfValues())], object)
            else:
                out[a.GetName() or f"array{i}"] = vtk_to_numpy(a)
        return out

    return polys_from_mesh(pts, lines, arrays(pd_.GetPointData()), arrays(pd_.GetCellData()), e)


VTK_DTYPES = {"unsigned_char": "u1", "char": "i1", "unsigned_short": "u2", "short": "i2",
              "unsigned_int": "u4", "int": "i4", "unsigned_long": "u8", "long": "i8", "float": "f4",
              "double": "f8", "vtktypeint64": "i8", "vtktypeuint64": "u8", "vtkidtype": "i8",
              "vtktypeint32": "i4", "vtktypeuint32": "u4"}


class _VtkCursor:
    """Walks through a legacy .vtk file (bytes): keyword lines, then ASCII or big-endian binary data."""

    def __init__(self, data):
        self.d, self.pos = data, 0

    def raw_line(self):
        j = self.d.find(b"\n", self.pos)
        j = len(self.d) if j < 0 else j
        s = self.d[self.pos:j].decode("latin-1").strip()
        self.pos = j + 1
        return s

    def line(self):
        """Next non-empty line, or None at the end of the file."""
        while self.pos < len(self.d):
            s = self.raw_line()
            if s:
                return s
        return None

    def peek(self):
        pos = self.pos
        s = self.line()
        self.pos = pos
        return s

    def skip_metadata(self):  # a METADATA block ends at the first empty line
        while self.pos < len(self.d) and self.raw_line():
            pass

    def values(self, n, dtype, binary):
        dtype = dtype.lower()
        if dtype == "string":
            if not binary:
                return np.array([self.line() for _ in range(n)], object)
            out = []
            for _ in range(n):  # top 2 bits of the first byte: 3 -> 1-byte, 2 -> 2, 1 -> 4, 0 -> 8-byte length
                kind = self.d[self.pos] >> 6
                size = {3: 1, 2: 2, 1: 4, 0: 8}[kind]
                length = int.from_bytes(self.d[self.pos:self.pos + size], "big") & ((1 << (8 * size - 2)) - 1)
                self.pos += size
                out.append(self.d[self.pos:self.pos + length].decode("utf-8", errors="replace"))
                self.pos += length
            return np.array(out, object)
        code = VTK_DTYPES.get(dtype)
        if code is None:
            raise ValueError(f"unknown VTK data type {dtype}")
        if binary:
            dt = np.dtype(">" + code)
            a = np.frombuffer(self.d, dt, n, self.pos).astype(dt.newbyteorder("="))
            self.pos += n * dt.itemsize
            return a
        out = []
        while len(out) < n:
            s = self.line()
            if s is None:
                raise ValueError("VTK file ended inside a data block")
            out += s.split()
        a = np.array(out[:n], float)
        return a if code[0] == "f" else a.astype(np.int64)


def read_vtk_legacy(data, arrays=False):
    """Legacy .vtk POLYDATA, ASCII or BINARY, old (4.x) or new (5.1, OFFSETS/CONNECTIVITY) layout.
    Returns {points, cells: {LINES/POLYGONS/...: [index lists]}, point_data, cell_data, field_data,
    header, keywords}. arrays=True: a cell type whose cells all have the same length k is returned as one
    (n, k) int array instead of n lists (a triangle mesh without building a list per triangle)."""
    r = _VtkCursor(data)
    head = [r.raw_line() for _ in range(3)]  # version, title (may be empty), ASCII/BINARY
    if not head[0].lower().startswith("# vtk"):
        raise ValueError(f"not a legacy VTK file (first line {head[0][:40]!r})")
    binary = head[2].upper().startswith("BINARY")
    points, blocks, pa, ca, fd = None, defaultdict(list), {}, {}, {}  # blocks: cell blocks per type, in file order
    target, n_mode, keywords = fd, 0, Counter()
    while (s := r.line()) is not None:
        w = s.split()
        t = w[0].upper()
        keywords[t] += 1
        if t == "DATASET":
            if w[1].upper() != "POLYDATA":
                raise ValueError(f"DATASET {w[1]} (expected POLYDATA)")
        elif t == "POINTS":
            n = int(w[1])
            points = r.values(3 * n, w[2], binary).reshape(n, 3).astype(float)
        elif t in ("LINES", "VERTICES", "POLYGONS", "TRIANGLE_STRIPS"):
            n, size = int(w[1]), int(w[2])
            if (r.peek() or "").upper().startswith("OFFSETS"):  # VTK 5.1 layout
                offs = r.values(n, r.line().split()[1], binary).astype(int)
                conn = r.values(size, r.line().split()[1], binary).astype(int)
                lengths = np.diff(offs)
                if arrays and len(lengths) and (lengths == lengths[0]).all():
                    cells = conn[offs[0]:offs[-1]].reshape(len(lengths), lengths[0])
                else:
                    cells = [list(conn[o0:o1]) for o0, o1 in zip(offs[:-1], offs[1:])]
            else:
                flat = r.values(size, "int", binary).astype(int)
                k = flat[0] if len(flat) else 0
                if arrays and n and len(flat) == n * (k + 1) and (flat.reshape(n, k + 1)[:, 0] == k).all():
                    cells = flat.reshape(n, k + 1)[:, 1:]
                else:
                    cells, j = [], 0
                    while j < len(flat):
                        cells.append(list(flat[j + 1:j + 1 + flat[j]]))
                        j += flat[j] + 1
            blocks[t].append(cells)
        elif t in ("POINT_DATA", "CELL_DATA"):
            target, n_mode = (pa if t == "POINT_DATA" else ca), int(w[1])
        elif t == "SCALARS":
            ncomp = int(w[3]) if len(w) > 3 else 1
            if (r.peek() or "").upper().startswith("LOOKUP_TABLE"):
                r.line()
            target[w[1]] = r.values(n_mode * ncomp, w[2], binary).reshape(n_mode, ncomp).squeeze(1) \
                if ncomp == 1 else r.values(n_mode * ncomp, w[2], binary).reshape(n_mode, ncomp)
        elif t in ("VECTORS", "NORMALS"):
            target[w[1]] = r.values(3 * n_mode, w[2], binary).reshape(n_mode, 3)
        elif t == "TENSORS":
            target[w[1]] = r.values(9 * n_mode, w[2], binary).reshape(n_mode, 9)
        elif t == "TEXTURE_COORDINATES":
            target[w[1]] = r.values(int(w[2]) * n_mode, w[3], binary).reshape(n_mode, -1)
        elif t == "COLOR_SCALARS":
            r.values(int(w[2]) * n_mode, "unsigned_char" if binary else "float", binary)
        elif t == "LOOKUP_TABLE":
            r.values(4 * int(w[2]), "unsigned_char" if binary else "float", binary)
        elif t == "FIELD":
            for _ in range(int(w[2])):
                s = r.line()
                while s.upper().startswith("METADATA"):
                    r.skip_metadata()
                    s = r.line()
                name, ncomp, ntup, dt = s.split()[:4]
                arr = r.values(int(ncomp) * int(ntup), dt, binary)
                target[name] = arr.reshape(int(ntup), int(ncomp)) if int(ncomp) > 1 else arr
        elif t == "METADATA":
            r.skip_metadata()
        else:
            raise ValueError(f"unexpected line in VTK file: {s[:60]!r}")
    if points is None:
        raise ValueError("no POINTS in VTK file")
    cells = {}
    for t, bs in blocks.items():
        if all(isinstance(b, np.ndarray) for b in bs) and len({b.shape[1] for b in bs}) == 1:
            cells[t] = np.concatenate(bs)
        else:  # lists, or array blocks of different lengths: index lists as without arrays
            cells[t] = [c if isinstance(c, list) else list(c) for b in bs for c in b]
    return {"points": points, "cells": cells, "point_data": pa, "cell_data": ca,
            "field_data": fd, "header": head, "keywords": dict(keywords)}


def parse_vtk_legacy(data):
    v = read_vtk_legacy(data)
    fd, head, keywords = v["field_data"], v["header"], v["keywords"]
    polys, meta = polys_from_mesh(v["points"], v["cells"].get("LINES", []), v["point_data"],
                                  v["cell_data"], ".vtk", lookup_from_field(fd))
    meta["field_data"] = {k: (list(v)[:30] if np.asarray(v).dtype == object else list(np.shape(v)))
                          for k, v in fd.items()}
    meta.update({"vtk_header": head, "vtk_keywords": dict(keywords)})
    return polys, meta


def parse_vtp_ascii(text):
    root = ET.fromstring(text)
    piece = root.find(".//Piece")
    if piece is None:
        raise ValueError("no Piece in VTP")

    def arr(el):
        if el.get("format", "ascii") != "ascii":
            raise ValueError("binary/appended VTP - install vtk (pip install vtk)")
        vals = (el.text or "").split()
        try:
            a = np.array(vals, float)
        except ValueError:
            a = np.array(vals, object)
        nc = int(el.get("NumberOfComponents", 1))
        return a.reshape(-1, nc) if nc > 1 else a

    pts = arr(piece.find("Points/DataArray")).reshape(-1, 3)
    lines = []
    le = piece.find("Lines")
    if le is not None:
        d = {a.get("Name"): arr(a) for a in le.findall("DataArray")}
        conn, offs = d["connectivity"].astype(int), d["offsets"].astype(int)
        start = 0
        for o in offs:
            lines.append(list(conn[start:o]))
            start = o
    pa = {a.get("Name"): arr(a) for a in piece.findall("PointData/DataArray")}
    ca = {a.get("Name"): arr(a) for a in piece.findall("CellData/DataArray")}
    return polys_from_mesh(pts, lines, pa, ca, ".vtp")


def _is_xyz_list(v):
    return (isinstance(v, list) and len(v) >= 2 and all(
        (isinstance(p, (list, tuple)) and 3 <= len(p) <= 4 and all(isinstance(c, (int, float)) for c in p))
        or (isinstance(p, dict) and all(k in {kk.lower() for kk in p} for k in "xyz"))
        for p in v[:50]))


def _label_of(d):
    if not isinstance(d, dict):
        return None
    for k, v in d.items():
        if label_like(k) and isinstance(v, (str, int)) and not isinstance(v, bool):
            return v
    return None


def parse_json(obj, source):
    out, keys_seen = [], Counter()

    def walk(o, key_path, inherited):
        if isinstance(o, dict):
            keys_seen.update(o.keys())
            lab = _label_of(o)
            lab = inherited if lab is None else lab
            for k, v in o.items():
                walk(v, key_path + [str(k)], lab)
        elif isinstance(o, list):
            if _is_xyz_list(o):
                named = [k for k in reversed(key_path) if k.lower() not in GENERIC_KEYS and not k.isdigit()]
                label = inherited if inherited is not None else (named[0] if named else None)
                pts, labels, rad = [], [], []
                for p in o:
                    if isinstance(p, dict):
                        low = {kk.lower(): vv for kk, vv in p.items()}
                        pts.append([low["x"], low["y"], low["z"]])
                        pl = _label_of(p)
                        labels.append(label if pl is None else pl)
                        r = next((vv for kk, vv in low.items() if any(h in kk for h in RADIUS_HINTS) or kk == "r"), None)
                        rad.append(np.nan if r is None else r)
                    else:
                        pts.append(p[:3])
                        labels.append(label)
                        rad.append(p[3] if len(p) == 4 else np.nan)
                rad = np.array(rad, float)
                out.append(Poly(pts, labels, None if np.isnan(rad).all() else rad, source))
            else:
                for j, v in enumerate(o):
                    walk(v, key_path + [str(j)], inherited)

    walk(obj, [], None)
    return out, {"json_keys": [k for k, _ in keys_seen.most_common(30)], "n_lines": len(out)}


def split_rows(df, source):
    """Polylines from a table with x/y/z columns (+ optional label / branch-id columns)."""
    cols = {c: str(c).strip().lower() for c in df.columns}

    def find(axis):
        pats = [rf"^{axis}$", rf"^{axis}[_\s(\[]", rf"^(pos|point|coord|p|world|centerline)[_\s]?{axis}$",
                rf"[_\s]{axis}$", rf"^{axis}\d*$"]
        for pat in pats:
            for c, low in cols.items():
                if re.search(pat, low):
                    return c
        return None

    xyz = [find(a) for a in "xyz"]
    if None in xyz or len(set(xyz)) < 3:
        num = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
        if len(num) < 3:
            raise ValueError(f"no x/y/z columns in {list(df.columns)[:12]}")
        xyz = num[:3]
    rest = {c: df[c].to_numpy() for c in df.columns if c not in xyz}
    lab = pick_label_array({c: v for c, v in rest.items()
                            if not re.search(r"(branch|line|path|cell|curve)", cols[c])})
    grp = next((c for c in rest if re.search(r"(branch|line|path|cell|curve|polyline).*(id|idx|index|nr|no)?$", cols[c])
                and c != lab), None)
    rad = pick_radius_array(rest)
    out = []
    groups = [df] if grp is None else [g for _, g in df.groupby(grp, sort=False)]
    for g in groups:
        pts = g[xyz].to_numpy(float)
        labels = g[lab].tolist() if lab else None
        r = g[rad].to_numpy(float) if rad else None
        out.append(Poly(pts, labels, r, source, explicit=False))
    meta = {"columns": [str(c) for c in df.columns][:30], "xyz": [str(c) for c in xyz],
            "label_array": lab, "group_column": grp, "n_lines": len(out)}
    return out, meta


def parse_xml(text, source):
    root = ET.fromstring(text)
    groups = defaultdict(list)
    for parent in root.iter():
        for el in parent:
            att = {k.lower(): v for k, v in el.attrib.items()}
            if all(a in att for a in "xyz"):
                groups[parent].append(el)
            else:
                kids = {c.tag.lower(): (c.text or "").strip() for c in el}
                if all(a in kids for a in "xyz"):
                    groups[parent].append(el)
    out = []
    for parent, els in groups.items():
        lab = _label_of({k: v for k, v in parent.attrib.items()}) or parent.tag
        pts, labels = [], []
        for el in els:
            att = {k.lower(): v for k, v in el.attrib.items()}
            kids = {c.tag.lower(): (c.text or "").strip() for c in el}
            src = att if all(a in att for a in "xyz") else kids
            pts.append([float(src["x"]), float(src["y"]), float(src["z"])])
            labels.append(_label_of(src) or lab)
        out.append(Poly(pts, labels, None, source, explicit=False))
    return out, {"xml_root": root.tag, "n_lines": len(out)}


def parse_member(name, data):
    e = ext(name)
    if e.endswith(".gz"):
        import gzip
        data, e = gzip.decompress(data), e[:-3]
    stem_label = Path(name).name.split(".")[0]
    if e == ".vtk":  # own reader first (ASCII and binary, VTK 4.x and 5.1); vtk package as backup
        try:
            polys, meta = parse_vtk_legacy(data)
        except Exception as ex:  # noqa: BLE001
            res = parse_vtk_lib(data, e)
            if res is None:
                raise ValueError(f"{ex} (and the vtk package is not installed)") from ex
            polys, meta = res
    elif e == ".vtp":
        res = parse_vtk_lib(data, e)
        polys, meta = res if res is not None else parse_vtp_ascii(data.decode("latin-1"))
    elif e == ".json":
        polys, meta = parse_json(json.loads(data.decode("utf-8-sig")), name)
    elif e in (".csv", ".txt", ".tsv", ".dat", ".ctl", ".cl"):
        text = data.decode("utf-8-sig", errors="replace")
        first = next((ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")), "")
        header = re.search(r"[A-Za-z]", first) is not None
        df = pd.read_csv(io.StringIO(text), sep=None, engine="python", comment="#",
                         header=0 if header else None)
        polys, meta = split_rows(df, name)
    elif e == ".xml":
        polys, meta = parse_xml(data.decode("utf-8-sig", errors="replace"), name)
    elif e in (".npy", ".npz"):
        z = np.load(io.BytesIO(data), allow_pickle=False)
        arrs = {stem_label: z} if e == ".npy" else dict(z)
        polys = [Poly(a[:, :3], [k] * len(a), a[:, 3] if a.shape[1] > 3 else None, name)
                 for k, a in arrs.items() if a.ndim == 2 and a.shape[1] in (3, 4)]
        meta = {"arrays": {k: list(a.shape) for k, a in arrs.items()}, "n_lines": len(polys)}
    else:
        raise ValueError(f"unsupported file type {e}")
    # a file with no labels inside: use the file name as the label (e.g. LAD.vtp)
    if all(l is None for p in polys for l in p.labels):
        for p in polys:
            p.labels = [stem_label] * len(p.pts)
        meta["label_from_filename"] = True
    return polys, meta


# ============================================================ labels
_numbering = None


_code_names = {}


def norm_key(v):
    s = str(v).strip().lower()
    if re.fullmatch(r"-?\d+(\.0+)?", s):
        return str(int(float(s)))
    return re.sub(r"[\s_\-\.()/]+", "", s)


def normalise_label(v):
    """Raw label -> segment name, None (unlabelled) or '?raw' (not recognised)."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    m = re.match(r"^\s*-?\d+\s*:\s*(.+)$", str(v))  # "code:name" from a lookup: use the name
    if m:
        v = m.group(1)
    k = norm_key(v)
    if k in UNLABELLED:
        return None
    if k.lstrip("-").isdigit() and int(k) in _code_names:
        return normalise_label(_code_names[int(k)])
    if k.lstrip("-").isdigit():
        if _numbering == "scct" and int(k) in SCCT:
            return SCCT[int(k)]
        return f"#{k}"
    if k in ALIASES:
        return ALIASES[k]
    for alias in sorted(ALIASES, key=len, reverse=True):  # e.g. "seg_pLAD_v2", "LAD_centerline"
        if len(alias) >= 3 and re.search(rf"(^|[^a-z]){alias}($|[^a-z])", str(v).lower().replace("_", " ")):
            return ALIASES[alias]
    return f"?{str(v).strip()[:30]}"


def decide_numbering(raw_values):
    global _numbering
    if LABEL_NUMBERING != "auto":
        _numbering = LABEL_NUMBERING
        return
    nums = [int(norm_key(v)) for v in raw_values if norm_key(v).lstrip("-").isdigit()]
    _numbering = "scct" if nums and all(-1 <= n <= 18 for n in nums) else "raw"


# ============================================================ graph metrics
def nearest(query, ref):
    """Distance and index of the nearest ref point for each query point."""
    try:
        from scipy.spatial import cKDTree
        return cKDTree(ref).query(query)
    except ImportError:
        d = np.empty(len(query)); idx = np.empty(len(query), int)
        for s in range(0, len(query), 256):
            dd = np.linalg.norm(query[s:s + 256, None] - ref[None], axis=2)
            idx[s:s + 256] = dd.argmin(1); d[s:s + 256] = dd.min(1)
        return d, idx


def count_codes(polys, meta, code_use):
    """Per file: which integer label codes are used, and are they named in its own segment_names."""
    lookup = {}
    for v in meta.get("field_data", {}).values():
        if isinstance(v, list) and v and all(isinstance(x, str) for x in v):
            lookup.update(lookup_from_field({"x": v}) or {})
    used = Counter()
    for p in polys:
        for l in p.labels:
            m = re.match(r"^\s*(-?\d+)\s*:", str(l))
            if m:
                used[int(m.group(1))] += 1
            elif isinstance(l, (int, float, np.number)) and l == l and float(l).is_integer():
                used[int(l)] += 1
    for c, n in used.items():
        u = code_use[c]
        u["files"] += 1
        u["points"] += n
        if c in lookup:
            u["names"][lookup[c].split(":", 1)[1]] += 1
        else:
            u["unnamed"] += 1


# ====================================================================================================
# tracer_io (was CGPS_data/thesis_final/tracer_io.py)
# ====================================================================================================
# the CoronaryExplorer reader: tracer ids, files, ostia, lumen surface, tree
# Full description: DOC_LABELS in s01_extraction.py.


TRACER_DIR = "/data/kimbr/centerlines_for_mathilde"


LUMEN_DIR = "/data/kimbr/predictions_CGPS-10Y_folds_01234"


MEDIS_TREES = Path(ROOT) / "Medis" / "Analysis_Processed" / "centerline_tree"


PATTERN = "{visit}_{pid}.coronary_{side}_centerline_ostium_pruned.vtk"


SIDES = ("left", "right")


# Tracer code -> split_trunks name per side (None = not used); from tracer_labels.md, 2026-11-18.
CODES = {
    "left": {1: "lm", 2: "lad", 3: "cx", 4: "d1", 5: "d2", 6: "om1", 7: "om2", 8: "im"},
    "right": {9: "rca", 10: "pda", 11: "pla"},
}


def read_side(path):
    """[(points (n, 3), codes (n,)), ...], one entry per LINES cell (branch) of one tracer file."""
    v = read_vtk_legacy(Path(path).read_bytes())
    P, code = v["points"], np.asarray(v["point_data"]["segment_voted"]).astype(int)
    return [(P[np.asarray(c)], code[np.asarray(c)]) for c in v["cells"].get("LINES", []) if len(c) >= 2]


def tracer_files(pid, src=TRACER_DIR, visit="BL"):
    return [Path(src) / PATTERN.format(visit=visit, pid=pid, side=s) for s in SIDES]


def tracer_ids(src=TRACER_DIR, visit="BL"):
    """Study ids with both pruned files of the visit (BL or FU)."""
    have = [{id_from_name(p.name.split(".", 1)[0])
             for p in Path(src).glob(PATTERN.format(visit=visit, pid="*", side=s))}
            for s in SIDES]
    return have[0] & have[1]


def tracer_ostia(pid, src=TRACER_DIR, visit="BL"):
    """{"LAD": o, "CX": o, "RCA": q}: the first point of each file's root branch (cell data parent = -1), the
    ostium where the tracer started (the _ostium_pruned files are cut there). Passed to split_trunks.split as
    roots, so the ostium is not guessed from the labels. The first root branch in file order is used."""
    out = {}
    for side, f in zip(SIDES, tracer_files(pid, src, visit)):
        v = read_vtk_legacy(Path(f).read_bytes())
        cells = v["cells"].get("LINES", [])
        parent = np.asarray(v["cell_data"]["parent"]).astype(int)
        root = next((c for c, p in zip(cells, parent) if p == -1 and len(c) >= 2), None)
        if root is not None:
            o = v["points"][root[0]]
            out |= {"LAD": o, "CX": o} if side == "left" else {"RCA": o}
    return out


def tracer_lumen(pid, src=LUMEN_DIR):
    """Path of the predicted BL lumen surface (triangle mesh, LPS mm) that goes with the pruned centerlines."""
    return Path(src) / f"BL_{pid}.lumen_surface_ostium_pruned.vtk"


def tracer_tree(pid, src=TRACER_DIR, visit="BL"):
    """Both pruned files of one participant and visit in the structure of hoe10y_qc.tree_points."""
    return [(P, [CODES[side].get(int(c)) for c in code])
            for side, f in zip(SIDES, tracer_files(pid, src, visit)) for P, code in read_side(f)]


# ====================================================================================================
# split_trunks (was CGPS_data/split_trunks.py)
# ====================================================================================================
# division of the LAD, LCx and RCA into proximal, mid and distal segments (graph, split)
# Full description: DOC_SPLIT in s01_extraction.py.


TRUNK = {
    "LAD": {"plad", "mlad", "dlad", "lad"},
    "CX": {"pcx", "mcx", "dcx", "cx"},
    "RCA": {"prca", "mrca", "drca", "rca"},
}


NAMES = {
    "LAD": ("plad", "mlad", "dlad"),
    "CX": ("pcx", "mcx", "dcx"),
    "RCA": ("prca", "mrca", "drca"),
}


BRANCH = {"LAD": r"^d\d", "CX": r"^om\d", "RCA": r"^pda$"}


MIN_BRANCH = 15.0


# Where landmark_cuts puts a boundary without its landmark (2026-12-27, user: landmark, then published definition, then the
# Medis median, judgement last). pm: fraction of the artery length; md: of the distance from pm to the end.
# Measured by s01_extraction.py medis_fractions on the server, 2026-12-27, full Medis arteries (n, median, IQR):
#   LAD_PM 464, 0.166 (0.11 to 0.23), was 0.25; LAD_MD 464, 0.281 (0.22 to 0.38), was 0.29; LCX_PM 465, 0.348 (0.26 to
#   0.56), was 1/3; RCA_ACUTE 455, 0.671 (0.67 to 0.67), unchanged. The RCA IQR has no width: Medis seems to place this
#   boundary at two thirds by rule. LCX_MD: Medis names no OM2 (0 arteries), so by the rule fixed before measuring the
#   ImageCAS-X median of the labelled OM2 (n 294, 0.33, IQR 0.19 to 0.49; segment_rule_check.py), was 0.5.
LAD_PM_FRAC = 0.17
LAD_MD_FRAC = 0.28
LCX_PM_FRAC = 0.35
LCX_MD_FRAC = 0.33


ACUTE = "fraction"


#   distal of the chord point, "chord" = farthest from the ostium-crux chord (rule before 2026-11-01)
RCA_ACUTE_FRAC = 0.67


TURN_CHORD = 10.0


BRIDGE = 3.0


ARTERY_OF = {k: a.lower() for a, ks in TRUNK.items() for k in ks}


PART = {s: i for segs in NAMES.values() for i, s in enumerate(segs)}


DISTAL = {"LAD": ("dlad",), "CX": ("dcx", "cx"), "RCA": ("drca",)}


def adjacency(X, E):
    w = np.linalg.norm(X[E[:, 0]] - X[E[:, 1]], axis=1)
    return coo_matrix(
        (np.r_[w, w], (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])),
        shape=(len(X),) * 2,
    ).tocsr()


def graph(tree):
    """Nodes (LPS mm), the segment label of each node (plad, cx, d1, ... or None) and the edge graph."""
    P = np.concatenate([p for p, _ in tree])
    labels = [l for _, ls in tree for l in ls]
    _, node = np.unique(np.round(P, 2), axis=0, return_inverse=True)
    node = node.ravel()
    X, lab = np.zeros((node.max() + 1, 3)), [None] * (node.max() + 1)
    X[node] = P
    for i, l in enumerate(labels):
        lab[node[i]] = lab[node[i]] or l
    starts = np.cumsum([0] + [len(p) for p, _ in tree])
    E = {
        tuple(sorted(e))
        for a, b in zip(starts[:-1], starts[1:])
        for e in zip(node[a : b - 1], node[a + 1 : b])
        if e[0] != e[1]
    }
    for a, b in zip(starts[:-1], starts[1:]):  # join loose polyline ends within 1 mm
        for e in (a, b - 1):
            d = np.linalg.norm(P - P[e], axis=1)
            d[a:b] = np.inf
            if d.min() <= 1.0 and node[e] != node[d.argmin()]:
                E.add(tuple(sorted((node[e], node[d.argmin()]))))
    for e in starts[:-1].tolist() + (starts[1:] - 1).tolist():  # bridge gaps up to BRIDGE mm between pieces
        _, comp = connected_components(adjacency(X, np.array(sorted(E))), directed=False)
        d = np.linalg.norm(X - X[node[e]], axis=1)
        d[comp == comp[node[e]]] = np.inf
        if d.min() <= BRIDGE:
            E.add(tuple(sorted((node[e], int(d.argmin())))))
    return X, lab, adjacency(X, np.array(sorted(E)))


def shared_prefix(p, q):
    """Number of leading nodes the paths p and q share, up to their first difference (the LM bifurcation for
    the LAD and CX paths). Nodes the paths meet again further on, through a bridged loop, do not count."""
    p, q = p or [], q or []
    return next((k for k, (a, b) in enumerate(zip(p, q)) if a != b), min(len(p), len(q)))


def trunk_path(X, lab, G, artery, root=None):
    """Node path from the ostium (LM bifurcation for LAD/CX after split()) to the trunk's far end,
    inside the piece of the tree that holds most of the artery's labelled points. root: the node of the
    ostium when the tree gives it (the tracer, tracer_io.tracer_ostia); otherwise it is found from the labels."""
    nodes = [i for i, l in enumerate(lab) if ARTERY_OF.get(l) == artery.lower()]
    if not nodes:
        return None
    _, comp = connected_components(G, directed=False)
    main = np.bincount(comp[nodes]).argmax()
    nodes = [i for i in nodes if comp[i] == main]
    deg = np.diff(G.indptr)
    ends = [i for i in np.where((comp == main) & (deg == 1))[0]]
    proximal = NAMES[artery][0]
    ok = {"rca"} if artery == "RCA" else {"lad", "cx"}
    root = root if root is not None else max(
        [e for e in ends if lab[e] == "lm"]
        or [e for e in ends if lab[e] == proximal]
        or [e for e in ends if ARTERY_OF.get(lab[e]) in ok or lab[e] is None]
        or ends
        or nodes,
        key=lambda e: X[e, 2],
    )  # ostium: LM end, else the most superior proximal / trunk end (LPS +z)
    # Without an "lm" end the fallback can pick a side-branch tip above the ostium, and O is then not the LM
    # bifurcation (tracer participant 1160, 2026-11-18). Tracer trees therefore pass the tracer's own ostium
    # as root, and the angle and the asymmetry need an "lm" label (bifurcation_angle.has_lm).
    D, pred = dijkstra(G, indices=root, return_predecessors=True)
    far = [i for i in nodes if lab[i] in DISTAL[artery] and np.isfinite(D[i])] or [
        i for i in nodes if np.isfinite(D[i])
    ]
    p = [max(far, key=lambda i: D[i])]
    while p[-1] != root:
        p.append(pred[p[-1]])
    return p[::-1]


def branches(p, G, lab):
    """(arc length, length, label) of each side branch leaving the path."""
    on, s, out = (
        set(p),
        np.r_[0, np.cumsum([G[a, b] for a, b in zip(p[:-1], p[1:])])],
        [],
    )
    for k, v in enumerate(p):
        for u in G[v].indices:
            if u in on:
                continue
            seen, stack, length, labs = {v, u}, [u], G[v, u], []
            while stack:
                x = stack.pop()
                labs += [lab[x]] if lab[x] else []
                for y in G[x].indices:
                    if y not in seen and y not in on:
                        seen.add(y)
                        stack.append(y)
                        length += G[x, y]
            out.append((s[k], length, max(set(labs), key=labs.count) if labs else ""))
    return out, s


def landmark_cuts(a, p, X, br, s, use_labels=True):
    """(pm, md, end, rule) from side branches and trunk shape (no trunk labels needed)."""
    L = s[-1]
    labelled = sorted(b[0] for b in br if use_labels and re.match(BRANCH[a], b[2]) and b[0] > 1.0)
    marks = labelled or sorted(b[0] for b in br if b[1] >= MIN_BRANCH and b[0] > 1.0)
    rule = "labelled branch" if labelled else "long branch" if marks else "fraction of length"
    if a == "LAD":
        pm = marks[0] if marks else LAD_PM_FRAC * L
        d1 = next((b[2] for b in br if use_labels and b[0] == pm), None)
        d2 = sorted(b[0] for b in br if use_labels and re.match(BRANCH[a], b[2]) and b[2] != d1 and b[0] > pm + 1.0)
        return pm, d2[0] if d2 else pm + LAD_MD_FRAC * (L - pm), L, rule + ("; m/d at D2" if d2 else "")
    if a == "CX":
        pm = marks[0] if marks else LCX_PM_FRAC * L
        md = next((m for m in marks if m > pm + 1.0), None)
        return pm, pm + LCX_MD_FRAC * (L - pm) if md is None else md, L, rule + ("" if md is None else "; m/d at next branch")
    crux = next((m for m in marks if m > 0.3 * L), L)
    Y = X[p]
    chord = Y[max(np.searchsorted(s, crux) - 1, 1)] - Y[0]
    dist = np.linalg.norm(np.cross(Y - Y[0], chord), axis=1)
    mid = (s > 0.2 * crux) & (s < 0.9 * crux)
    acute = s[mid][dist[mid].argmax()] if mid.any() else 2 / 3 * crux
    if ACUTE == "fraction":
        acute = RCA_ACUTE_FRAC * crux
    elif ACUTE == "turn":  # the bulge sits ~20 mm proximal of the Medis m/d: take the sharpest bend after it
        acute = sharpest_bend(Y, s, acute, crux - TURN_CHORD) or acute
    found = any(m > 0.3 * L for m in marks)
    return acute / 2, acute, crux, f"acute margin; crux at {rule}" if found else "acute margin; crux at trunk end"


def sharpest_bend(Y, s, lo, hi):
    """Arc length in [lo, hi] with the largest angle between the chords TURN_CHORD mm before and
    after it, or None if the window is empty."""
    best, angle = None, -1.0
    for i in np.flatnonzero((s >= lo) & (s <= hi)):
        u = Y[i] - Y[np.searchsorted(s, s[i] - TURN_CHORD)]
        v = Y[min(np.searchsorted(s, s[i] + TURN_CHORD), len(s) - 1)] - Y[i]
        t = np.arctan2(np.linalg.norm(np.cross(u, v)), u @ v)
        if t > angle:
            best, angle = s[i], t
    return best


def cut(s, part, k):
    """Arc length that best separates labelled nodes with part < k from those with part >= k
    (fewest nodes on the wrong side; the middle of an unlabelled gap). One side missing: the edge
    of the other side's run."""
    keep = ~np.isnan(part)
    s, after = s[keep], part[keep] >= k
    if not after.any():
        return s.max()
    if after.all():
        return s.min()
    cand = np.r_[s[0], (s[1:] + s[:-1]) / 2, s[-1]]
    wrong = np.r_[0, np.cumsum(after)] + np.r_[np.cumsum((~after)[::-1])[::-1], 0]
    best = np.flatnonzero(wrong == wrong.min())
    return cand[best[len(best) // 2]]


def label_cuts(a, p, lab, br, s):
    """(pm, md, end, rule) from the Medis segment labels along the path, or None without p/m/d labels."""
    L = [lab[v] for v in p]
    part = np.array([PART.get(l, np.nan) for l in L], dtype=float)
    lcx = np.array([l == "cx" for l in L]) if a == "CX" else np.zeros(len(L), bool)
    if np.isnan(part).all():
        return None  # only artery-level labels: use the landmark rule
    end = s[max(i for i, l in enumerate(L) if ARTERY_OF.get(l) == a.lower())]
    if a == "CX" and lcx.any() and not (part >= 1).any():  # Medis 13 = LCx: one label for mcx + dcx
        part[lcx] = 1
        pm = cut(s, part, 1)
        om = sorted(b[0] for b in br if pm + 1.0 < b[0] < end and (b[2] == "om2" or (b[1] >= MIN_BRANCH and b[2] != "om1")))
        md, how = (om[0], "OM2 / long branch") if om else (pm + LCX_MD_FRAC * (end - pm), "fraction")
        return pm, md, end, f"medis label; mcx/dcx at {how}"
    pm = cut(s, part, 1)
    md = max(cut(s, part, 2), pm)
    return pm, md, max(end, md), "medis label"


def start_at_bifurcation(lad, cx, lab):
    """The LAD and CX paths from the LM bifurcation: cut at the end of their shared prefix when they share
    a start. Only when they do not (one path missing, or no shared start), a path starts after its
    labelled LM. With a shared start the LM labels are not used: the voted tracer lm code can reach a few
    points into one daughter, and trimming it then moved that daughter's start past O (code review
    2026-11-19), so the two paths no longer shared their first point."""
    common = shared_prefix(lad, cx)
    if common:
        return lad[common - 1 :], cx[common - 1 :]
    out = []
    for p in (lad, cx):
        if p and lab[p[0]] == "lm":
            k = next((i for i, v in enumerate(p) if lab[v] != "lm"), len(p))
            p = p[max(k - 1, 0) :]
        out.append(p)
    return tuple(out)


def full_artery(artery, labels):
    """(full, reason) of one artery path from the segment labels of its nodes in path order (info[artery]
    ["path_labels"] of split), for a Medis tree. Full when the first label of this artery along the path is its
    proximal segment, the last is its distal segment (DISTAL), and its proximal, mid and distal segments all occur
    along it. The LCx: pCx and Medis' one label for mCx and dCx (cx), or both mCx and dCx. No minimum length
    (decided 2026-11-19 with the user, after curvature_view.png showed 14-27 mm Medis fragments compared with whole
    tracer arteries, before the outcome was linked)."""
    own = [l for l in labels if ARTERY_OF.get(l) == artery.lower()]
    if not own:
        return False, "no segment label"
    p, m, d = NAMES[artery]
    if own[0] != p:
        return False, "does not start in the proximal segment"
    if own[-1] not in DISTAL[artery]:
        return False, "does not end in the distal segment"
    have = set(own)
    if not ({m, d} <= have or (artery == "CX" and "cx" in have)):
        return False, "a segment is missing"
    return True, "full"


def left_main(X, lab, G, roots=None):
    """Points of the left main from the ostium down to O (the shared prefix of the LAD and CX paths, O
    included); empty without a shared start. roots as for split."""
    roots = roots or {}
    pl, pc = (trunk_path(X, lab, G, a, int(np.argmin(np.linalg.norm(X - roots[a], axis=1))) if a in roots else None)
              for a in ("LAD", "CX"))
    k = shared_prefix(pl, pc)
    return X[pl[:k]] if k else np.empty((0, 3))


def left_labelled(lab):
    """True when the tree has an LM, a LAD and an LCx label (2026-12-07, user: "only take the ones with all 3, LM, LAD
    and LCx"). Without them the LM bifurcation cannot be placed and the LAD may start at the ostium and hold the LM and
    part of the LCx (label_counts: 29 of 931 LADs of the analysed cohort, no LM label and no LCx to cut at); split()
    then returns neither the LAD nor the LCx. The RCA does not depend on it. Decided before the outcome was linked."""
    present = set(lab)
    return "lm" in present and bool(present & TRUNK["LAD"]) and bool(present & TRUNK["CX"])




def split(X, lab, G, info=None, roots=None):
    """{artery: (pm, md, end, rule, trunk points, arc length)}. Pass a dict as info to get, per artery,
    the reason code, the rule source and the landmark boundaries (with / without branch labels).
    roots: {artery: ostium point (3,)} when the tree gives its ostia (the tracer); the nearest node is the root."""
    info = {} if info is None else info
    roots = roots or {}
    paths = {}
    for a in TRUNK:
        try:
            r = int(np.argmin(np.linalg.norm(X - roots[a], axis=1))) if a in roots else None
            paths[a] = trunk_path(X, lab, G, a, r)
        except Exception as ex:  # noqa: BLE001 - recorded per artery
            paths[a], info[a] = None, {"reason": f"error:{type(ex).__name__}"}
    paths["LAD"], paths["CX"] = start_at_bifurcation(paths["LAD"], paths["CX"], lab)
    if not left_labelled(lab):
        for a in ("LAD", "CX"):
            if a not in info:
                paths[a], info[a] = None, {"reason": "incomplete_left"}
    out = {}
    for a, p in paths.items():
        if a in info:
            continue
        if p is None:
            info[a] = {"reason": "no_label"}
            continue
        if len(p) < 3:
            info[a] = {"reason": "too_short"}
            continue
        try:
            br, s = branches(p, G, lab)
            lc = label_cuts(a, p, lab, br, s)
            lm = landmark_cuts(a, p, X, br, s)
            pm, md, end, rule = lc or lm
            source = "medis_label" if lc else "fraction" if lm[3].startswith("fraction") else "landmark"
            info[a] = {"reason": "ok_label" if lc else "ok_landmark", "source": source,
                       "landmark": lm[:3] if lc else None, "landmark_rule": lm[3] if lc else None,
                       "label_free": landmark_cuts(a, p, X, br, s, use_labels=False)[:3] if lc else None,
                       "path_labels": [lab[v] for v in p]}
            out[a] = (pm, md, end, rule, X[p], s)  # trunk points and arc length, for per-segment features
        except Exception as ex:  # noqa: BLE001 - recorded per artery
            info[a] = {"reason": f"error:{type(ex).__name__}"}
    return out


def table(header, rows):
    return (
        "\n".join(
            [
                "| " + " | ".join(map(str, header)) + " |",
                "|" + "---|" * len(header),
                *["| " + " | ".join(map(str, r)) + " |" for r in rows],
            ]
        )
        + "\n"
    )


# ====================================================================================================
# curvature_feature (was CGPS_data/thesis_final/curvature_feature.py)
# ====================================================================================================
# curvature: Menger curvature profile and segment means (sec:method-curvature)
# Full description: DOC_CURVATURE in s02_features.py.


CHORD = 5.0


def chord_point(P, i, l, step):
    """The point on the polyline P (n, 3), walking from P[i] in direction step (+1 ahead, -1 behind),
    exactly l mm from P[i] in a straight line, by linear interpolation on the first polyline step that
    crosses that distance; None when the polyline ends first."""
    Q = P[i::step]
    hit = np.linalg.norm(Q[1:] - Q[0], axis=1) >= l
    if not hit.any():
        return None
    j = int(np.argmax(hit))  # Q[1 + j] is the first point l or more away
    a, v = Q[j], Q[1 + j] - Q[j]
    w = a - Q[0]
    A, B, C = v @ v, 2 * v @ w, w @ w - l * l  # |a + t v - Q[0]| = l, solved for t in [0, 1]
    t = (-B + np.sqrt(max(B * B - 4 * A * C, 0.0))) / (2 * A)
    return a + min(max(t, 0.0), 1.0) * v


def menger_curvature(b, p, f):
    """Inverse radius of the circle through the 3D points b, p and f (Menger's formula), in 1/length:
    4 * triangle area / product of the three side lengths, with 4 * area = 2 |(p - b) x (f - p)|.
    0 for three points on a line. If b and f coincide (the artery doubles back on itself), the circle
    with diameter |p - b| is taken, 2 / |p - b|, the limit of the formula."""
    a, c = p - b, f - p
    ab, ac, bf = np.linalg.norm(a), np.linalg.norm(c), np.linalg.norm(f - b)
    if bf == 0:
        return 2 / ab
    return 2 * np.linalg.norm(np.cross(a, c)) / (ab * ac * bf)


def curvature_profile(P, l=CHORD, s=None):
    """(arc length, curvature in 1/mm) at every point of P with a chord end l mm before and after it.
    s is the arc length of P (default: the summed point-to-point steps)."""
    P = np.asarray(P, float)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))] if s is None else np.asarray(s, float)
    pos, kappa = [], []
    for i in range(1, len(P) - 1):
        b, f = chord_point(P, i, l, -1), chord_point(P, i, l, 1)
        if b is not None and f is not None:
            pos.append(s[i])
            kappa.append(menger_curvature(b, P[i], f))
    return np.array(pos), np.array(kappa)


def segment_mean(pos, kappa, lo, hi):
    """Arc-length mean (trapezoid rule) of the profile points with lo <= pos < hi, in 1/mm; nan below two points."""
    k = (pos >= lo) & (pos < hi)
    if k.sum() < 2:
        return np.nan
    p, t = pos[k], kappa[k]
    return ((t[1:] + t[:-1]) / 2 * np.diff(p)).sum() / (p[-1] - p[0])


def artery_curvature(Y, s, bounds, chord=CHORD):
    """Average curvature of each segment [lo, hi) of one artery, bounds = (0, pm, md, end) in mm along it."""
    pos, kappa = curvature_profile(Y, chord, s)
    return [segment_mean(pos, kappa, lo, hi) for lo, hi in zip(bounds[:-1], bounds[1:])]


# ====================================================================================================
# bifurcation_angle (was CGPS_data/thesis_final/bifurcation_angle.py)
# ====================================================================================================
# LM bifurcation angle (sec:method-angle)
# Full description: DOC_ANGLE in s02_features.py.


DEPTHS = np.arange(5.0, 10.0 + 1e-9, 0.5)


def point_at_depth(Y, s, d):
    """The point on the polyline Y (n, 3) at arc length d, by linear interpolation; None when the
    artery is shorter than d."""
    s = np.asarray(s, float)
    if s[-1] < d:
        return None
    return np.array([np.interp(d, s, Y[:, j]) for j in range(3)])


def angle_between(u, v):
    """The angle in degrees between the 3D vectors u and v, atan2(|u x v|, u . v)."""
    return float(np.degrees(np.arctan2(np.linalg.norm(np.cross(u, v)), u @ v)))


def artery_direction(Y, s, depths=DEPTHS):
    """Unit direction of the least-squares line through the points of (Y, s) at depths, pointing from the
    first depth towards the last; None when the artery is shorter than the last depth."""
    pts = [point_at_depth(Y, s, d) for d in depths]
    if any(q is None for q in pts):
        return None
    pts = np.array(pts)
    u = np.linalg.svd(pts - pts.mean(axis=0))[2][0]  # first principal axis of the points
    return u if u @ (pts[-1] - pts[0]) >= 0 else -u


def lm_angle(lad, cx, depths=DEPTHS, method="fit"):
    """Angle in degrees between the LAD and the LCx at the bifurcation point. lad and cx are (Y, s):
    centerline points (n, 3) and arc length (n,) from the bifurcation point.
    method "fit": the angle between the lines fitted to each artery's points at depths (the feature);
    "origin": the mean over depths of the angle between the lines from the bifurcation point."""
    (Yl, sl), (Yc, sc) = lad, cx
    if not np.allclose(Yl[0], Yc[0]):
        return np.nan  # no shared bifurcation point
    if method == "fit":
        ul, uc = artery_direction(Yl, sl, depths), artery_direction(Yc, sc, depths)
        return np.nan if ul is None or uc is None else angle_between(ul, uc)
    O = Yl[0]
    theta = []
    for d in depths:
        L, C = point_at_depth(Yl, sl, d), point_at_depth(Yc, sc, d)
        if L is None or C is None:
            return np.nan
        theta.append(angle_between(L - O, C - O))
    return float(np.mean(theta))


def has_lm(tree):
    """Whether any point of the tree is labelled lm. Without it the bifurcation point cannot be placed reliably
    (tracer participant 1160, 2026-11-18: no LM code, and O fell on two LAD-coded vessels), so the angle and
    the asymmetry are missing then. The rule needs no reference and is the same for every tree."""
    return any(l == "lm" for _, labels in tree for l in labels)


def tree_angle(tree, depths=DEPTHS, method="fit", roots=None):
    """LM bifurcation angle (degrees) of one tree, nan where the LM label, the LAD or the LCx is missing.
    roots: the tree's own ostia, as split_trunks.split takes them (tracer_io.tracer_ostia)."""

    if not has_lm(tree):  # the rule is in angle_with_reason; checked here only to skip split
        return np.nan
    return angle_with_reason(tree, split(*graph(tree), roots=roots), depths, method)[0]


def angle_with_reason(tree, arteries, depths=DEPTHS, method="fit"):
    """(angle in degrees or nan, reason) of one tree already divided by split_trunks.split. The one rule for
    the cohort feature (tree_angle) and the tracer-Medis comparison (medis_compare.py)."""
    if not has_lm(tree):
        return np.nan, "no LM label"
    if "LAD" not in arteries or "CX" not in arteries:
        return np.nan, "LAD or LCx missing"
    (*_, Yl, sl), (*_, Yc, sc) = arteries["LAD"], arteries["CX"]
    theta = lm_angle((Yl, sl), (Yc, sc), depths, method)
    return theta, "ok" if np.isfinite(theta) else "no shared O or a daughter under 10 mm"


# ====================================================================================================
# daughter_ratio (was CGPS_data/thesis_final/daughter_ratio.py)
# ====================================================================================================
# LAD/LCx asymmetry from the lumen surface (sec:method-ratio)
# Full description: DOC_ASYMMETRY in s02_features.py.


ASYM_DEPTHS = (5.0, 10.0)


LM_OSTIUM = (0.0, 2.0)


STEP = 0.5


SECTION_DEPTHS = np.arange(ASYM_DEPTHS[0], ASYM_DEPTHS[1] + 1e-9, STEP)


TANGENT = 1.0


CUT_RADIUS = 10.0


def contour_area(ring):
    """Area of the closed lumen contour ring (m, 3) in 3D: half the norm of the summed cross products of
    consecutive vertices about the centroid (exact for a planar polygon)."""
    r = np.asarray(ring, float)
    r = r - r.mean(axis=0)
    return 0.5 * float(np.linalg.norm(np.cross(r, np.roll(r, -1, axis=0)).sum(axis=0)))


def contour_diameter(ring):
    """Area-equivalent diameter 2 sqrt(A / pi) of one lumen contour, in the unit of the points (mm)."""
    return 2.0 * np.sqrt(contour_area(ring) / np.pi)


def reference_diameter(s, D, lo=ASYM_DEPTHS[0], hi=ASYM_DEPTHS[1], step=STEP):
    """Median of D taken every step mm over [lo, hi] (linear interpolation between the contours with a
    diameter), so the value does not depend on how densely the points are spaced; nan when the vessel does
    not reach hi or fewer than 2 points with a diameter fall in the interval."""
    s, D = np.asarray(s, float), np.asarray(D, float)
    if len(s) == 0 or s[-1] < hi:
        return np.nan
    ok = np.isfinite(D)
    if ((s >= lo) & (s <= hi) & ok).sum() < 2:
        return np.nan
    return float(np.median(np.interp(np.arange(lo, hi + 1e-9, step), s[ok], D[ok])))


def lm_ratios(lad, cx, lm, depths=ASYM_DEPTHS, lm_window=LM_OSTIUM):
    """The two features from (s, D) of the LAD, the LCx and the LM: arc length from O for the daughters,
    from the ostium for the LM. The asymmetry is kept when the LM diameter is missing."""
    d_lad, d_cx = (reference_diameter(s, D, *depths) for s, D in (lad, cx))
    d_lm = reference_diameter(*lm, *lm_window)
    asym = float(np.log(d_cx / d_lad)) if np.isfinite(d_lad) and np.isfinite(d_cx) else np.nan
    finet = float(d_lm / (d_lad + d_cx)) if np.isfinite(asym) and np.isfinite(d_lm) else np.nan
    return {"asymmetry": asym, "finet": finet}


def surface(path):
    """(vertices (n, 3), triangles (m, 3)) of a legacy VTK surface: POLYGONS fan-triangulated, TRIANGLE_STRIPS
    unrolled; ValueError when the file has neither (a contour file of rings or lines, not a surface)."""

    v = read_vtk_legacy(Path(path).read_bytes(), arrays=True)
    return np.asarray(v["points"], float), triangles(v["cells"])


def triangles(cells):
    """(m, 3) triangles from the cells of read_vtk_legacy: POLYGONS fan-triangulated, then TRIANGLE_STRIPS
    unrolled, in cell order. A cell type read as one (n, k) array is split without a loop over the cells."""
    fans = lambda w: [(0, k, k + 1) for k in range(1, w - 1)]  # noqa: E731
    strips = lambda w: [(k, k + 1, k + 2) for k in range(w - 2)]  # noqa: E731
    out = []
    for name, pick in (("POLYGONS", fans), ("TRIANGLE_STRIPS", strips)):
        c = cells.get(name, [])
        if isinstance(c, np.ndarray):
            idx = pick(c.shape[1])
            if idx:
                out.append(np.stack([c[:, list(i)] for i in idx], axis=1).reshape(-1, 3))
        elif name == "POLYGONS":
            out.append([(p[0], p[k], p[k + 1]) for p in c for k in range(1, len(p) - 1)])
        else:
            out.append([(p[k], p[k + 1], p[k + 2]) for p in c for k in range(len(p) - 2)])
    tris = np.concatenate([np.asarray(t, int).reshape(-1, 3) for t in out])
    if not len(tris):
        raise ValueError("no POLYGONS or TRIANGLE_STRIPS: not a surface")
    return tris


def merge(surfaces):
    """One (vertices, triangles) from several, e.g. the Medis lumen meshes of one participant."""
    V, F, k = [], [], 0
    for v, f in surfaces:
        V.append(v)
        F.append(f + k)
        k += len(v)
    return np.concatenate(V), np.concatenate(F)


def section_loops(V, F, p, n):
    """Closed loops (points (k, 3)) in which the plane through p with normal n cuts the mesh (V, F), using the
    triangles with a vertex within CUT_RADIUS of p. A vertex on the plane counts as on its positive side.
    Chains that do not close (a mesh border, or the radius) are dropped."""
    F = F[(np.linalg.norm(V - p, axis=1) <= CUT_RADIUS)[F].any(axis=1)]
    d = (V - p) @ n
    pos = d[F] >= 0
    point, links = {}, {}
    for tri in F[pos.any(axis=1) & ~pos.all(axis=1)]:
        ends = []
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            if (d[a] >= 0) != (d[b] >= 0):
                e = (min(a, b), max(a, b))
                point.setdefault(e, V[a] + d[a] / (d[a] - d[b]) * (V[b] - V[a]))
                ends.append(e)
        links.setdefault(ends[0], []).append(ends[1])
        links.setdefault(ends[1], []).append(ends[0])
    loops, seen = [], set()
    for start in links:
        if start in seen:
            continue
        chain, prev, cur, closed = [start], None, start, False
        seen.add(start)
        while len(links[cur]) == 2:
            nxt = links[cur][0] if links[cur][0] != prev else links[cur][1]
            if nxt == start:
                closed = True
                break
            if nxt in seen:
                break
            chain.append(nxt)
            seen.add(nxt)
            prev, cur = cur, nxt
        if closed and len(chain) >= 3:
            loops.append(np.array([point[e] for e in chain]))
    return loops


def _inside(loop, q, p, n):
    """Whether q (in the plane) lies inside the closed loop, in the plane's own 2D coordinates (ray casting)."""
    e1 = np.cross(n, [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    x, y = (loop - q) @ e1, (loop - q) @ e2
    x2, y2 = np.roll(x, -1), np.roll(y, -1)
    cross = (y > 0) != (y2 > 0)
    xs = x[cross] + (0 - y[cross]) * (x2[cross] - x[cross]) / (y2[cross] - y[cross])
    return bool((xs > 0).sum() % 2)


def crossings(Y, p, n):
    """Points where the polyline Y crosses the plane through p with normal n, within CUT_RADIUS of p."""
    d = (Y - p) @ n
    k = np.flatnonzero((d[:-1] >= 0) != (d[1:] >= 0))
    q = Y[k] + (d[k] / (d[k] - d[k + 1]))[:, None] * (Y[k + 1] - Y[k])
    return q[np.linalg.norm(q - p, axis=1) <= CUT_RADIUS]


def section(V, F, Y, s, other, dep):
    """(loop (k, 3) or None, p, n): the cross-section of the mesh (V, F) at depth dep of the daughter (Y, s), the
    centerline point p and the plane normal n. None when the daughter is too short, no closed loop encloses p,
    or the loop also encloses a point where the other daughter's centerline (other) crosses the plane."""
    p, a, b = (point_at_depth(Y, s, x) for x in (dep, max(dep - TANGENT, 0.0), dep + TANGENT))
    if p is None or b is None:
        return None, p, None
    n = (b - a) / np.linalg.norm(b - a)
    inner = [lp for lp in section_loops(V, F, p, n) if _inside(lp, p, p, n)]
    if not inner:
        return None, p, n
    lp = min(inner, key=contour_area)
    merged = any(_inside(lp, q, p, n) for q in crossings(np.asarray(other, float), p, n))
    return (None if merged else lp), p, n


def surface_diameters(V, F, Y, s, other, depths=SECTION_DEPTHS):
    """Area-equivalent lumen diameter (mm) at each depth of one daughter (Y, s: arc length from O), from the
    mesh (V, F); other: the other daughter's centerline points. nan at a depth without a clean cross-section."""
    loops = [section(V, F, Y, s, other, dep)[0] for dep in depths]
    return np.array([np.nan if lp is None else contour_diameter(lp) for lp in loops])


MIN_CUTS = 5  # usable cuts a daughter needs, of the 11 of SECTION_DEPTHS


def free_median(D, need=MIN_CUTS):
    """Median of the diameters D of one daughter over its free cuts (those with a diameter, surface_diameters); nan
    with fewer than need of them. The rule of the cohort feature since 2026-12-27 (user: "there still need to be 5
    usable areas"), set after the first run with free cuts (one was enough: 849 participants, |a| against Medis ICC 0.49
    in 52 pairs) and the strict rule before it (all 11 cuts: 797 participants, ICC 0.65 in 39 pairs) had been seen."""
    D = np.asarray(D, float)
    free = D[np.isfinite(D)]
    return float(np.median(free)) if len(free) >= need else np.nan


FEW_CUTS = f"fewer than {MIN_CUTS} usable cuts"


def daughter_asymmetry(V, F, lad, cx, depths=SECTION_DEPTHS):
    """{"asym": ln(D_LCx / D_LAD), "D_LAD", "D_CX", "n_cut_LAD", "n_cut_CX", "reason"} from one tree's own lumen
    surface (V, F) and its daughters lad, cx = (Y, s), arc length from O. A daughter's D is the median of its free
    cuts, at least MIN_CUTS of them (free_median); a cut around both lumens, or without a closed contour, is not free. Both
    daughters must reach the last depth, as for the angle."""
    (Yl, sl), (Yc, sc) = lad, cx
    out = {}
    if min(sl[-1], sc[-1]) < depths[-1]:
        return {"asym": np.nan, "D_LAD": np.nan, "D_CX": np.nan, "reason": f"a daughter under {depths[-1]:g} mm"}
    for a, D in (("LAD", surface_diameters(V, F, Yl, sl, Yc, depths)), ("CX", surface_diameters(V, F, Yc, sc, Yl, depths))):
        out[f"n_cut_{a}"] = int(np.isfinite(D).sum())
        out[f"D_{a}"] = free_median(D)
    out["asym"] = float(np.log(out["D_CX"] / out["D_LAD"]))
    return out | {"reason": "ok" if np.isfinite(out["asym"]) else FEW_CUTS}


def tree_asymmetry(tree, surf, roots=None, arteries=None):
    """daughter_asymmetry of one tree from its own lumen surface surf = (V, F), with the rules of the angle
    (bifurcation_angle.angle_with_reason): nan without an LM label, the LAD or the LCx, or a shared O. The one rule
    for the cohort feature and both trees of medis_compare.py. arteries: the tree already divided by split_trunks.split."""

    nan = {"asym": np.nan, "D_LAD": np.nan, "D_CX": np.nan}
    if not has_lm(tree):
        return nan | {"reason": "no LM label"}
    arteries = split(*graph(tree), roots=roots) if arteries is None else arteries
    if "LAD" not in arteries or "CX" not in arteries:
        return nan | {"reason": "LAD or LCx missing"}
    (*_, Yl, sl), (*_, Yc, sc) = arteries["LAD"], arteries["CX"]
    if not np.allclose(Yl[0], Yc[0]):
        return nan | {"reason": "no shared O"}
    return daughter_asymmetry(*surf, (Yl, sl), (Yc, sc))






# ====================================================================================================
# split_check (was CGPS_data/thesis_final/split_check.py)
# ====================================================================================================
# Medis contours and visual reads per segment, for the split check and the contour coverage
# Full description: DOC_SPLIT_CHECK in s01_extraction.py.


PLAQUE = ("minimal", "mild", "moderate", "severe", "occlusion")


OFF_TRUNK = 2.0


MIN_OVERLAP = 2.0


COVERS = {**{s: (s,) for segs in NAMES.values() for s in segs}, "cx": ("mcx", "dcx"),
          "lad": NAMES["LAD"], "rca": NAMES["RCA"]}


ORDER = [s for segs in NAMES.values() for s in segs]


def contour_files(medis):
    """(id, segment) -> {centerline/lumen/outer: path} for the BL trunk contours."""
    out = defaultdict(dict)
    for p in Path(medis).rglob("*.vtk"):
        m = CONTOUR_RE.match(p.name)
        if m and m["visit"].upper() == "BL":
            out[(norm_id(m["id"]), seg_key(m["seg"]))][m["kind"].lower()] = p
    return out


def contour_points(files):
    """Centres of the lumen (else outer-wall) rings: the stretch Medis contoured. The contour's own
    centerline file runs along the whole vessel, so it is used only to group points into rings."""
    cl = read_vtk_legacy(files["centerline"].read_bytes())["points"] if "centerline" in files else None
    kind = "lumen" if "lumen" in files else "outer" if "outer" in files else None
    if kind is None:
        raise ValueError("no ring file")
    rings, _ = read_rings(files[kind], cl)
    return np.array([r.mean(0) for r in rings if len(r) >= 3])


def visual(bl, pid, seg):
    """BL visual class of a segment: plaque / none / unevaluable / no read."""
    col = f"ct_cag_{seg}_stenosis"
    if pid not in bl.index or col not in bl:
        return "no read"
    g = grade_of(bl.at[pid, col])
    return "plaque" if g in PLAQUE else g if g in ("none", "unevaluable") else "no read"


def build(trees, contours, bl, load=tree_points):
    cons, segs = [], []
    by_id = defaultdict(dict)
    for (pid, name), files in contours.items():
        by_id[pid][name] = files
    for f in trees:
        pid = id_from_name(f.name)
        info = {}
        try:
            res = split(*graph(load(f)), info=info)
        except NotImplementedError:
            raise
        except Exception:  # noqa: BLE001 - counted as no split
            res = {}
        bounds = {}
        for a, (pm, md, end, _, Y, s) in res.items():
            for seg, lo, hi in zip(NAMES[a], (0, pm, md), (pm, md, end)):
                bounds[seg] = (lo, hi, info[a]["source"])
        located, overlaps, landed = defaultdict(bool), defaultdict(bool), {}
        for name, files in by_id.get(pid, {}).items():
            a = ARTERY_OF.get(name, "").upper()
            row = {"id": pid, "name": name, "artery": a or "side branch"}
            if not a:
                cons.append(row | {"status": "side branch"})
                continue
            if a not in res:
                cons.append(row | {"status": "artery not split"})
                landed[name] = "artery not split"
                continue
            try:
                P = contour_points(files)
            except Exception:  # noqa: BLE001 - counted
                cons.append(row | {"status": "unreadable"})
                landed[name] = "unreadable"
                continue
            Y, s = res[a][4], res[a][5]
            d, j = nearest(P, Y)
            if len(P) < 2 or np.median(d) > OFF_TRUNK:
                cons.append(row | {"status": "off trunk"})
                landed[name] = "off trunk"
                continue
            lo, hi = np.percentile(s[np.ravel(j)], [5, 95])
            overlap = {g: max(0.0, min(hi, b[1]) - max(lo, b[0])) for g, b in bounds.items() if g in NAMES[a]}
            assigned = max(overlap, key=overlap.get)
            named = COVERS.get(name, ())
            row |= {"status": "on trunk", "assigned": assigned, "length": hi - lo,
                    "source": info[a]["source"],
                    "frac_named": sum(overlap[g] for g in named if g in overlap) / max(hi - lo, 1e-6),
                    "visual_named": "plaque" if any(visual(bl, pid, g) == "plaque" for g in named) else visual(bl, pid, named[0]) if named else "",
                    "visual_assigned": visual(bl, pid, assigned)}
            if name in bounds:  # boundary offsets only for p/m/d names (not cx / lad / rca)
                row |= {"start_off": lo - bounds[name][0], "end_off": hi - bounds[name][1]}
            located[assigned] = True
            landed[name] = assigned
            for g, o in overlap.items():
                overlaps[g] |= o >= MIN_OVERLAP
            cons.append(row)
        names = by_id.get(pid, {})
        for seg in ORDER:
            if seg in bounds and bounds[seg][1] - bounds[seg][0] >= 1.0:
                segs.append({"id": pid, "segment": seg, "visual": visual(bl, pid, seg),
                             "grade": grade_of(bl.at[pid, f"ct_cag_{seg}_stenosis"])
                             if pid in bl.index and f"ct_cag_{seg}_stenosis" in bl else "",
                             "by_name": any(seg in COVERS.get(n, ()) for n in names),
                             "by_location": located[seg], "by_overlap": overlaps[seg],
                             "landed": next((landed.get(n, "unreadable") for n in names if seg in COVERS.get(n, ())),
                                            "no contour named"),
                             "source": bounds[seg][2],
                             **{k: yes(pd.Series([bl.at[pid, f"ct_cag_{seg}_{k}"]])).iloc[0]
                                if pid in bl.index and f"ct_cag_{seg}_{k}" in bl else np.nan
                                for k in ("medis_finished", "medis_egnet")}})
    return pd.DataFrame(cons), pd.DataFrame(segs)


# ====================================================================================================
# cohort_tables (was CGPS_data/thesis_final/cohort_tables.py)
# ====================================================================================================
# feature rows per participant, the cohort and outcome, feature-row loading, report tables
# Full description: DOC_COHORT in s04_statistical_model.py.


ARTERIES = ("LAD", "CX", "RCA")


ARTERY_LABEL = {"LAD": "LAD", "CX": "LCx", "RCA": "RCA"}


PARTS = ("Proximal", "Mid", "Distal")


SEGS = tuple(s for a in ARTERIES for s in NAMES[a])


SEG_LABEL = {s: f"{p} {ARTERY_LABEL[a]}" for a in ARTERIES for p, s in zip(PARTS, NAMES[a])}


BIF_SEGS = ("plad", "pcx")


RISK = {"age": "scan_age", "male": "male", "smoking": "hist_smoking_current", "sbp": "clin_bp_sys_mean",
        "tc": "tot_cholesterol", "hdl": "hdl"}


AGE_FALLBACK = "prevent_age"  # scan_age is not in Kit's corrected sheets of 2026-12-07; check prevent_age_diff


PREVENT = "prevent_ascvd_10y"  # s06 models --adjust prevent (2026-12-07, user, exploratory)


MILD = 2


FU_QUALITY = ("ct_cag_uneval", "ct_cag_incomplete")


MODERATE = 3


# ---------------------------------------------------------------- features (server)

def participant(pid):
    """Feature row of one participant: curvature T_<seg> (1/mm) and length L_<seg> (mm) of the nine segments, the
    angle, a, D_LAD and D_CX, and the reason behind every missing value. One task of the pool."""

    out = {"id": pid, **{f"{k}_{s}": np.nan for s in SEGS for k in ("T", "L")},
           "angle": np.nan, "asym": np.nan, "D_LAD": np.nan, "D_CX": np.nan}
    try:
        tree, roots, info = tracer_tree(pid), tracer_ostia(pid), {}
        X, lab, G = graph(tree)
        arts = split(X, lab, G, info=info, roots=roots)
    except Exception as ex:  # noqa: BLE001 - counted
        err = f"error:{type(ex).__name__}"
        return out | {f"reason_{a}": err for a in ARTERIES} | {"reason_angle": err, "reason_asym": err}
    for a in ARTERIES:
        if a not in arts:
            out[f"reason_{a}"] = ("no LM, LAD or LCx label" if info.get(a, {}).get("reason") == "incomplete_left"
                                  else "artery missing")
            continue
        pm, md, end, _, Y, s = arts[a]
        bounds = (0.0, pm, md, end)
        try:
            T, out[f"reason_{a}"] = artery_curvature(Y, s, bounds), "ok"
        except Exception as ex:  # noqa: BLE001 - counted
            T, out[f"reason_{a}"] = [np.nan] * 3, f"error:{type(ex).__name__}"
        for seg, lo, hi, t in zip(NAMES[a], bounds[:-1], bounds[1:], T):
            out[f"T_{seg}"], out[f"L_{seg}"] = t, hi - lo
    try:
        out["angle"], out["reason_angle"] = angle_with_reason(tree, arts)
    except Exception as ex:  # noqa: BLE001 - counted
        out["reason_angle"] = f"error:{type(ex).__name__}"
    f = tracer_lumen(pid)
    if not f.exists():
        out["reason_asym"] = "no lumen surface"
    else:
        try:
            surf = surface(f)
            res = tree_asymmetry(tree, surf, roots, arts)
            out |= {k: res.get(k, np.nan) for k in ("asym", "D_LAD", "D_CX", "n_cut_LAD", "n_cut_CX")}
            out["reason_asym"] = res.get("reason", "ok")
        except Exception as ex:  # noqa: BLE001 - counted
            out["reason_asym"] = f"error:{type(ex).__name__}"
    return out


def features(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            return pd.DataFrame(pool.map(participant, ids, chunksize=4))
    return pd.DataFrame([participant(pid) for pid in ids])


# ---------------------------------------------------------------- cohort (pure pandas, tested by --check)

def by_id(df):
    return df.assign(id=df["study_id"].map(norm_id)).drop_duplicates("id").set_index("id")


def ranks(df, segs):
    """FU grade per segment as a rank 0 (none) .. 5 (occlusion); NaN when unevaluable, missing or unrecognised."""
    rank = {g: i for i, g in enumerate(GRADES)}
    return pd.DataFrame({s: (df[f"ct_cag_{s}_stenosis"].map(grade_of).map(rank) if f"ct_cag_{s}_stenosis" in df
                             else np.nan) for s in segs}, index=df.index).astype(float)


COHORTS = {"plaque_free": "plaque-free at baseline",
           "plaque": "plaque at baseline, no segment moderate or worse"}


def cohort(bl, fu, have, F, which="plaque_free", min_rank=1):
    """(flow, person table P of the cohort, segment table S of the analysed cohort). bl and fu are indexed by id
    (by_id), have is the set of ids with tracer files, F the feature rows (participant). which: the plaque-free
    cohort of the main models, or "plaque" (2026-12-07, user; out of the thesis since 2026-12-10, kept for the
    exploratory scripts): BL ct_cag_sis > 0 and no BL segment graded moderate or worse (an ungraded BL segment does
    not exclude). Everything after the baseline selection is the same for both. min_rank: the FU grade that counts as
    the outcome; 1 (minimal or worse, any plaque) is the thesis outcome since 2026-12-09/10 (user: plaque development
    only); the exploratory scripts pass MILD or MODERATE. The plaque cohort's BL rule stays moderate or worse."""

    clean = (num(bl["ct_cag_sis"]) == 0) & (num(bl["ct_cag_sss"]) == 0)
    if which == "plaque_free":
        keep = clean
    elif which == "plaque":
        obstructive = (ranks(bl, SEGMENTS) >= MODERATE).any(axis=1)
        keep = (num(bl["ct_cag_sis"]) > 0) & ~obstructive
    else:
        raise ValueError(which)
    P = pd.DataFrame(index=bl.index[keep])
    fu_c = fu.reindex(P.index)
    bad = pd.Series(False, index=P.index)
    for c in FU_QUALITY:
        if c in fu_c:
            bad |= yes(fu_c[c]).fillna(0) > 0
    bad |= ~P.index.isin(fu.index)
    tracer = P.index.isin(list(have))
    P["status"] = np.where(bad, "fu_quality", np.where(~tracer, "no_tracer", "analysed"))

    for k, c in RISK.items():
        c = AGE_FALLBACK if k == "age" and c not in bl else c
        P[k] = (yes if k in ("male", "smoking") else num)(bl.loc[P.index, c]) if c in bl else np.nan
    P["prevent"] = num(bl.loc[P.index, PREVENT]) if PREVENT in bl else np.nan
    P["years"] = ((pd.to_datetime(fu_c["scandate"], errors="coerce") if "scandate" in fu_c else pd.NaT)
                  - pd.to_datetime(bl.loc[P.index, "scandate"], errors="coerce")).dt.days / 365.25
    P["risk_ok"] = P[list(RISK) + ["years"]].notna().all(axis=1)
    P["dominance"] = dominance_group(bl.loc[P.index, "ct_cag_dominance"])[0] if "ct_cag_dominance" in bl else None

    R = ranks(fu_c, SEGMENTS)
    graded = R.notna().any(axis=1)
    P["developed"] = (R >= min_rank).any(axis=1).astype(float).where(graded & ~bad)
    P["bif_y"] = (R[list(BIF_SEGS)] >= min_rank).any(axis=1).astype(float).where(R[list(BIF_SEGS)].notna().all(axis=1) & ~bad)
    P["bif_any"] = (R[list(BIF_SEGS)] >= min_rank).any(axis=1).astype(float).where(~bad)  # location table: in either
    for s in SEGS:
        P[f"y_{s}"] = (R[s] >= min_rank).astype(float).where(R[s].notna() & ~bad)

    feats = [f"{k}_{s}" for s in SEGS for k in ("T", "L")] + ["angle", "asym", "D_LAD", "D_CX"]
    F = F.reindex(columns=list(dict.fromkeys(["id", *feats, *F.columns])))  # all columns, also with no rows yet (run)
    F["id"] = F["id"].astype(str)
    P = P.join(F.set_index("id"), how="left")
    A = P[P["status"] == "analysed"]
    S = pd.DataFrame([{"id": i, "seg": s, "T": A.at[i, f"T_{s}"], "L": A.at[i, f"L_{s}"], "y": A.at[i, f"y_{s}"],
                       "risk_ok": A.at[i, "risk_ok"]} for i in A.index for s in SEGS],
                     columns=["id", "seg", "T", "L", "y", "risk_ok"])

    flow = Counter()
    flow["BL participants"] = len(bl)
    if which == "plaque_free":
        flow["plaque at baseline"] = int((~clean).sum())
    else:
        flow["plaque-free at baseline"] = int(clean.sum())
        flow["plaque at baseline, a segment moderate or worse"] = int((~clean & ~keep).sum())
    flow[COHORTS[which]] = len(P)
    flow["follow-up image quality too low (or no FU row)"] = int(bad.sum())
    flow["follow-up scan gradable"] = int((~bad).sum())
    flow["no tracer centerlines"] = int((P["status"] == "no_tracer").sum())
    flow["analysed cohort"] = len(A)
    return flow, P, S


def models(P, S):
    """(curvature model segment rows, bifurcation model person rows), complete cases."""
    A = P[P["status"] == "analysed"]
    curv = S[S["T"].notna() & S["y"].notna() & S["risk_ok"].astype(bool)]
    bif = A[A["angle"].notna() & A["asym"].notna() & A["bif_y"].notna() & A["risk_ok"]]
    return curv, bif


# ---------------------------------------------------------------- report

def n_pct(k, n):
    """'k (pct)' with k hidden as <5 or 'hidden' (cgps_stats.count_of) and the percentage kept (user)."""
    k, n = int(k), int(n)
    return "-" if n == 0 else f"{count_of(k, n)} ({100 * k / n:.1f})"


def mean_sd(x, nd=1):
    x = pd.Series(x, dtype=float).dropna()
    return "" if len(x) < MIN_CELL else f"{x.mean():.{nd}f} ({x.std(ddof=1):.{nd}f})"


def md_table(header, rows):
    return ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + \
           ["| " + " | ".join(str(c) for c in r) + " |" for r in rows] + [""]


# ---------------------------------------------------------------- run

def cohort_sheets():
    return by_id(load(BL_PATH)), by_id(load(FU_PATH))


def load_rows(folder):
    folder = Path(folder)
    F = pd.read_csv(folder / "cohort_features.csv", dtype={"id": str})
    have = set((folder / "cohort_tracer_ids.txt").read_text(encoding="utf-8").split())
    return have, F


# ---------------------------------------------------------------- checks

def synthetic(seed=0, n=120):
    """BL and FU sheets, tracer ids and feature rows with known answers."""
    rng = np.random.default_rng(seed)
    ids = np.arange(1, n + 1)
    bl = pd.DataFrame({"study_id": ids, "ct_cag_sis": (ids > 100).astype(int), "ct_cag_sss": 0,
                       "scan_age": rng.normal(58, 9, n), "male": rng.integers(0, 2, n),
                       "hist_smoking_current": rng.integers(0, 2, n), "clin_bp_sys_mean": rng.normal(134, 18, n),
                       "tot_cholesterol": rng.normal(5.5, 1, n), "hdl": rng.normal(1.6, 0.5, n),
                       "ct_cag_dominance": np.where(ids % 10 == 0, "Left", "Right"),
                       "scandate": pd.Timestamp("2012-01-01")})
    bl.loc[bl["study_id"] == 7, "hdl"] = np.nan  # one missing risk factor
    fu = pd.DataFrame({"study_id": ids, "ct_cag_uneval": (ids <= 4).astype(int), "ct_cag_incomplete": 0,
                       "scandate": pd.Timestamp("2022-03-01")})
    for s in SEGMENTS:
        fu[f"ct_cag_{s}_stenosis"] = "none"
    fu.loc[fu["study_id"] % 2 == 0, "ct_cag_plad_stenosis"] = "moderate"  # even ids develop obstructive plaque in the pLAD
    fu.loc[fu["study_id"] % 5 == 0, "ct_cag_mlad_stenosis"] = "severe"
    fu.loc[fu["study_id"] == 9, "ct_cag_om1_stenosis"] = "occlusion"  # side branch only
    fu.loc[fu["study_id"] == 23, "ct_cag_plad_stenosis"] = "mild"  # plaque, not obstructive
    fu.loc[fu["study_id"] == 27, "ct_cag_mcx_stenosis"] = "minimal"
    fu.loc[fu["study_id"] == 11, "ct_cag_plad_stenosis"] = "uneval_motion"  # no bifurcation outcome
    fu.loc[fu["study_id"] % 14 == 0, "ct_cag_lm_stenosis"] = "moderate"  # LM outcome; these already developed plaque
    have = {str(i) for i in ids if i not in (5, 6)}  # 5 and 6 without tracer files
    F = pd.DataFrame({"id": [str(i) for i in ids], "angle": rng.normal(75, 24, n), "asym": rng.normal(0, 0.2, n),
                      **{f"T_{s}": rng.normal(0.06, 0.02, n) for s in SEGS},
                      **{f"L_{s}": 20.0 for s in SEGS},
                      "reason_angle": "ok", "reason_asym": "ok", **{f"reason_{a}": "ok" for a in ARTERIES}})
    F.loc[F["id"].isin(["13", "15", "17"]), ["asym", "reason_asym"]] = [np.nan, FEW_CUTS]
    F.loc[F["id"] == "19", ["angle", "reason_angle"]] = [np.nan, "no LM label"]
    F.loc[F["id"] == "21", "T_dcx"] = np.nan
    return by_id(bl), by_id(fu), have, F


# ====================================================================================================
# dominance_check (was CGPS_data/thesis_final/dominance_check.py)
# ====================================================================================================
# dominance group of a participant
# Full description: DOC_DOMINANCE in s03_reliability.py.


FIRST = {"r": "right", "l": "left", "c": "co-dominant", "b": "co-dominant"}


def dominance_group(s):
    """ct_cag_dominance -> right / left / co-dominant, None when missing or another level."""
    s = s.astype(str).str.strip().str.lower().where(s.notna())
    return s.str[:1].map(FIRST).where(s.notna()), s


# ====================================================================================================
# association_models (was CGPS_data/thesis_final/association_models.py)
# ====================================================================================================
# logistic GLM fit, likelihood ratio test, odds ratio with 95% CI
# Full description: DOC_MODELS in s06_association_prediction.py.


# ---------------------------------------------------------------- engines

def fit_glm(X, y, tol=1e-10):
    """Logistic regression by Newton steps: coefficients, standard errors, their covariance and log-likelihood."""
    w = np.zeros(X.shape[1])
    for _ in range(200):
        p = expit(X @ w)
        H = X.T @ (X * (p * (1 - p))[:, None])
        step = np.linalg.lstsq(H, X.T @ (y - p), rcond=None)[0]
        w += step
        if np.abs(step).max() < tol:
            break
    eta = X @ w
    p = expit(eta)
    H = X.T @ (X * (p * (1 - p))[:, None])
    ll = float(np.sum(y * eta - np.logaddexp(0, eta)))
    cov = np.linalg.pinv(H)
    return {"beta": w, "se": np.sqrt(np.clip(np.diag(cov), 0, None)), "cov": cov, "ll": ll, "ok": True}


def lr_test(f0, f1, q):
    lr = 2 * (f1["ll"] - f0["ll"])
    return lr, float(chi2.sf(max(lr, 0.0), q))


# Cumulative logit (proportional odds) models of the severity analysis (sec:method-secondary, s07 severity; user,
# 2026-12-10). Moved here from bifurcation_questions.py, which imports them; fit_ordinal_glmm added for the curvature.

def _ordinal_eta(theta, X, Z, K):
    """n x K linear predictors of P(grade >= k): alpha_k + X beta, plus Z gamma_k at the cut points after the first."""
    p = X.shape[1]
    eta = theta[:K][None, :] + (X @ theta[K:K + p])[:, None]
    if Z.shape[1]:
        eta[:, 1:] += Z @ theta[K + p:].reshape(K - 1, Z.shape[1]).T
    return eta


def _ordinal_nll(theta, X, Z, g, K):
    """Negative log-likelihood of the cumulative logit model and its gradient."""
    S = expit(_ordinal_eta(theta, X, Z, K))
    Sx = np.hstack([np.ones((len(g), 1)), S, np.zeros((len(g), 1))])  # Sx[:, c] = P(grade >= c)
    i = np.arange(len(g))
    P = np.maximum(Sx[i, g] - Sx[i, g + 1], 1e-300)
    ks = np.arange(1, K + 1)
    W = ((g[:, None] == ks).astype(float) - (g[:, None] + 1 == ks)) * S * (1 - S) / P[:, None]
    grad = np.concatenate([W.sum(0), X.T @ W.sum(1), (W[:, 1:].T @ Z).ravel()])
    return -float(np.log(P).sum()), -grad


def _ordinal_checks(r, S, grad):
    """What the "ok" flag of an ordinal fit merges, kept apart (2026-12-11, user: "add code that checks" which severity
    fit warns): the optimiser's own verdict and message, the largest absolute gradient at the solution (near zero at a
    maximum, whatever the verdict), and the rows whose cumulative probabilities cross, per pair of cut points (k, k + 1):
    their number and the largest excess P(grade >= k + 1) - P(grade >= k). In the GLMM the gap between two cut points
    does not depend on the random intercept, so S at b = 0 shows every crossing."""
    d = np.diff(S, axis=1)
    cross = {k + 1: (int((d[:, k] > 1e-12).sum()), float(max(d[:, k].max(), 0.0))) for k in range(d.shape[1])}
    return {"converged": bool(r.success), "message": str(r.message), "max_grad": float(np.abs(grad).max()),
            "crossing": cross}


def _hessian_cov(fun, theta, args, h=1e-5):
    """Inverse of the Hessian from central differences of the analytic gradient."""
    H = np.array([(fun(theta + h * e, *args)[1] - fun(theta - h * e, *args)[1]) / (2 * h)
                  for e in np.eye(len(theta))])
    return np.linalg.pinv((H + H.T) / 2)


def fit_ordinal(X, g, free=()):
    """Cumulative logit model P(grade >= k) = expit(alpha_k + X beta), k = 1..K, for integer grades 0..K (an OR > 1
    means higher grades). free: column indices of X with their own slope at every cut point (partial proportional
    odds), stored as the change from the first cut point. Wald covariance from the Hessian (central differences of
    the gradient)."""
    g = np.asarray(g, int)
    K = int(g.max())
    Z = X[:, list(free)]
    cum = np.array([(g >= k).mean() for k in range(1, K + 1)])
    x0 = np.concatenate([np.log(cum / (1 - cum)), np.zeros(X.shape[1] + (K - 1) * Z.shape[1])])
    r = minimize(_ordinal_nll, x0, args=(X, Z, g, K), jac=True, method="BFGS", options={"gtol": 1e-8, "maxiter": 2000})
    cov = _hessian_cov(_ordinal_nll, r.x, (X, Z, g, K))
    S = expit(_ordinal_eta(r.x, X, Z, K))
    ok = bool(np.all(np.diff(S, axis=1) <= 1e-12))  # cumulative probabilities do not cross
    checks = _ordinal_checks(r, S, _ordinal_nll(r.x, X, Z, g, K)[1])
    return {"theta": r.x, "cov": cov, "ll": -r.fun, "K": K, "p": X.shape[1], "free": list(free), "ok": ok,
            "checks": checks}


def _ordinal_glmm_nll(theta, X, Z, g, K, starts, row_person, x, logw):
    """Negative marginal log-likelihood of the cumulative logit model with a person random intercept b ~ N(0, s^2)
    (Gauss-Hermite nodes x, log weights logw) and its gradient in (alpha, beta, gamma, log s)."""
    n = len(g)
    u = np.sqrt(2.0) * np.exp(theta[-1]) * x                          # (Q,) values of b at the nodes
    S = expit(_ordinal_eta(theta[:-1], X, Z, K)[:, None, :] + u[None, :, None])  # (n, Q, K)
    Sx = np.concatenate([np.ones((n, len(x), 1)), S, np.zeros((n, len(x), 1))], axis=2)
    i = np.arange(n)
    P = np.maximum(Sx[i, :, g] - Sx[i, :, g + 1], 1e-300)             # (n, Q) P(grade | b)
    a = np.add.reduceat(np.log(P), starts, axis=0) + logw[None]       # (m, Q) participant log-lik per node
    lse = logsumexp(a, axis=1)
    r = np.exp(a - lse[:, None])[row_person]                          # posterior node weights, per row
    ks = np.arange(1, K + 1)
    D = ((g[:, None] == ks).astype(float) - (g[:, None] + 1 == ks))[:, None, :] * S * (1 - S) / P[:, :, None]
    W = (r[:, :, None] * D).sum(1)                                    # (n, K) d log-lik / d eta_k
    grad = np.concatenate([W.sum(0), X.T @ W.sum(1), (W[:, 1:].T @ Z).ravel(),
                           [(r * D.sum(2) * u[None]).sum()]])
    return -float(lse.sum()), -grad


def fit_ordinal_glmm(X, g, ids, nodes=30, free=()):
    """fit_ordinal with a person random intercept (rows sorted by participant), for the segment rows of the curvature
    model. The slopes are conditional on the random intercept. theta and cov hold (alpha, beta, gamma) as in
    fit_ordinal, so slope() reads both; sigma is the SD of the random intercept."""
    g, ids = np.asarray(g, int), np.asarray(ids)
    K = int(g.max())
    Z = X[:, list(free)]
    starts = np.r_[0, np.flatnonzero(ids[1:] != ids[:-1]) + 1]
    row_person = np.repeat(np.arange(len(starts)), np.diff(np.r_[starts, len(ids)]))
    x, w = np.polynomial.hermite.hermgauss(nodes)
    args = (X, Z, g, K, starts, row_person, x, np.log(w / np.sqrt(np.pi)))
    theta0 = np.r_[fit_ordinal(X, g, free)["theta"], np.log(0.5)]
    bounds = [(None, None)] * (len(theta0) - 1) + [(-8.0, 3.0)]  # as s06.LOG_SIGMA_BOUNDS
    r = minimize(_ordinal_glmm_nll, theta0, args=args, jac=True, method="L-BFGS-B", bounds=bounds,
                 options={"maxiter": 10000, "maxfun": 20000, "ftol": 1e-13, "gtol": 1e-7})
    cov = _hessian_cov(_ordinal_glmm_nll, r.x, args)
    S = expit(_ordinal_eta(r.x[:-1], X, Z, K))
    ok = bool(r.success) and bool(np.all(np.diff(S, axis=1) <= 1e-12))
    checks = _ordinal_checks(r, S, _ordinal_glmm_nll(r.x, *args)[1])
    return {"theta": r.x[:-1], "cov": cov[:-1, :-1], "sigma": float(np.exp(r.x[-1])), "ll": -r.fun, "K": K,
            "p": X.shape[1], "free": list(free), "ok": ok, "args": args, "theta_full": r.x, "checks": checks}


def slope(f, j, k):
    """(beta, SE) of column j at cut point k (1..K) of an ordinal fit."""
    c = np.zeros(len(f["theta"]))
    c[f["K"] + j] = 1.0
    if j in f["free"] and k > 1:
        c[f["K"] + f["p"] + (k - 2) * len(f["free"]) + f["free"].index(j)] = 1.0
    return float(c @ f["theta"]), float(np.sqrt(max(c @ f["cov"] @ c, 0.0)))


# ---------------------------------------------------------------- report

def or_ci(b, se):
    return f"{np.exp(b):.2f} ({np.exp(b - 1.96 * se):.2f} to {np.exp(b + 1.96 * se):.2f})"


# ====================================================================================================
# curvature_covariates (was CGPS_data/thesis_final/curvature_covariates.py)
# ====================================================================================================
# FPCA of curves on a grid, means with CI, the figure style
# Full description: DOC_COVARIATES in s05_curvature_profile.py.


K = 3


GRID_N = 50


MIN_LENGTH, MIN_POINTS = 10.0, 5


SEG_SHORT = {s: f"{p[0].lower()}{ARTERY_LABEL[a]}" for a in ARTERIES
             for p, s in zip(PARTS, NAMES[a])}


def mean_ci(x):
    """(n, mean, lower, upper) with a t 95% CI; NaN statistics below two values."""
    x = pd.Series(x, dtype=float).dropna()
    n = len(x)
    if n < 2:
        return n, np.nan, np.nan, np.nan
    m, se = x.mean(), x.std(ddof=1) / np.sqrt(n)
    h = tdist.ppf(0.975, n - 1) * se
    return n, m, m - h, m + h


def fpca(X, k=K):
    """FPCA of the rows of X (curves on the grid) after each is shifted to a mean of zero. Returns the mean centred
    curve, the eigenvectors (k x grid, unit length, positive at t = 0), the eigenvalues, the FVE and the scores
    divided by sqrt(lambda)."""
    C = X - X.mean(axis=1, keepdims=True)
    mu = C.mean(axis=0)
    lam, V = np.linalg.eigh(np.cov(C - mu, rowvar=False))
    order = np.argsort(lam)[::-1]
    lam, V = np.clip(lam[order], 0, None), V[:, order].T
    V = V * np.where(V[:, :1] < 0, -1.0, 1.0)  # sign: positive at t = 0 (sec:method-fpca)
    fve = lam / lam.sum()
    Z = (C - mu) @ V[:k].T / np.sqrt(lam[:k])
    return mu, V[:k], lam[:k], fve[:k], Z


def fpca_score(X, mu, V, lam):
    """Scores (per SD) of the curves X on a fitted FPCA (mu, V, lam of fpca), each curve first shifted by its own
    mean as in fpca: for held-out curves in cross-validation, scored on the components of the training folds."""
    return (X - X.mean(axis=1, keepdims=True) - mu) @ V.T / np.sqrt(lam)


STABLE, BOOT = 0.9, 200


def fpca_stability(X, k=K, boot=BOOT, seed=0):
    """Bootstrap stability of the first k components (sec:method-fpca): FPCA is repeated on boot samples of the curves
    X drawn with replacement; each component of the full sample is compared with the most similar of the first 2k
    components of each sample by the absolute cosine over the grid. Returns the median over the samples per component;
    a component counts as stable when it is at least STABLE."""
    V = fpca(X, k)[1]
    rng = np.random.default_rng(seed)
    cos = np.empty((boot, k))
    for b in range(boot):
        Vb = fpca(X[rng.integers(0, len(X), len(X))], 2 * k)[1]
        cos[b] = np.abs(V @ Vb.T).max(axis=1)
    return np.median(cos, axis=0)


# ---------------------------------------------------------------- figures

def tint(hex_, a):
    """Mix a colour towards white by a."""
    from matplotlib.colors import to_rgb
    return tuple(c + (1 - c) * a for c in to_rgb(hex_))


def darken(hex_, a):
    """Mix a colour towards INK by a."""
    from matplotlib.colors import to_rgb
    return tuple(c + (k - c) * a for c, k in zip(to_rgb(hex_), to_rgb(INK)))


def group_colours(n):
    """Ordered groups as shades of the thesis purple, light to dark (one hue: the order is the meaning)."""
    return [tint(SERIES[2], 0.55), darken(SERIES[2], 0.35)] if n == 2 else \
        [tint(SERIES[2], 0.6), SERIES[2], darken(SERIES[2], 0.45)]


def setup_mpl():
    import matplotlib as mpl
    mpl.use("Agg")
    mpl.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                         "axes.unicode_minus": False, "axes.formatter.use_mathtext": True, "font.size": 10,
                         "text.color": INK, "pdf.fonttype": 42})


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(INK2)
        ax.spines[sp].set_linewidth(0.6)
    ax.tick_params(colors=INK2, labelsize=8, width=0.6)


# Results figures (2026-12-10, user: one clean style; purple whenever a plot has one colour): the text width,
# the single-series colour and the second series. No titles or grids; the caption carries them.
FIG_W = 6.3
ONE = SERIES[2]
TWO = SERIES[1]
OR_TICKS = (0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 1, 1.25, 1.5, 2, 3, 5, 7, 10)


def or_axis(ax, axis="x"):
    """Log odds ratio axis: fixed ticks written as plain numbers, no minor ticks, a reference line at 1."""
    from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
    getattr(ax, f"set_{axis}scale")("log")
    (ax.axvline if axis == "x" else ax.axhline)(1, color=INK2, lw=0.7, zorder=0)
    lo, hi = getattr(ax, f"get_{axis}lim")()
    a = getattr(ax, f"{axis}axis")
    ticks = [v for v in OR_TICKS if lo <= v <= hi]
    if len(ticks) > 7 or hi / lo > 3:  # a wide axis keeps the round ticks only (0.7 and 0.8 collided, 2026-12-10)
        ticks = [v for v in ticks if v not in (0.8, 1.25)]
    a.set_major_locator(FixedLocator(ticks))
    a.set_minor_locator(NullLocator())
    a.set_major_formatter(StrMethodFormatter("{x:g}"))


def save(fig, stem):
    """stem.pdf (the thesis) and stem.png (dpi 200, a quick look); returns both paths."""
    import matplotlib.pyplot as plt
    files = [Path(f"{stem}.{ext}") for ext in ("pdf", "png")]
    for f in files:
        fig.savefig(f, dpi=200)
    plt.close(fig)
    return files


# ====================================================================================================
# fpca_options (was CGPS_data/thesis_final/fpca_options.py)
# ====================================================================================================
# curvature profiles on a common grid per segment and artery
# Full description: DOC_FPCA_OPTIONS in s05_curvature_profile.py.


# ---------------------------------------------------------------- curves (pure, tested by --check)

def smooth(pos, kappa, sd):
    """Gaussian kernel average of the profile along arc length (SD in mm); normalised, so the ends are not pulled."""
    if sd <= 0:
        return np.asarray(kappa, float)
    pos, kappa = np.asarray(pos, float), np.asarray(kappa, float)
    w = np.exp(-0.5 * ((pos[:, None] - pos[None, :]) / sd) ** 2)
    return w @ kappa / w.sum(axis=1)


def to_grid(pos, kappa, knots_pos, knots_t):
    """50 grid values (degrees/mm) of the profile, with arc length mapped to t piecewise linearly through the knots."""
    t = np.interp(pos, knots_pos, knots_t)
    return np.degrees(np.interp(np.linspace(0, 1, GRID_N), t, kappa))


def usable(pos):
    return len(pos) >= MIN_POINTS and pos[-1] - pos[0] >= MIN_LENGTH


def curves(profiles, unit, align, sd, tau=None):
    """Grid matrix of one set-up over the profiles [(pos, kappa, pm, md), ...] of one artery, and the n left out.
    unit: 'artery' or a part index 0/1/2; tau: the landmark t of the two boundaries (cohort means)."""
    rows, left = [], 0
    for pos, kappa, pm, md, *_ in profiles:
        k = smooth(pos, kappa, sd)
        if unit == "artery":
            if not usable(pos):
                left += 1
                continue
            if align == "landmark":
                if not pos[0] < pm < md < pos[-1]:
                    left += 1
                    continue
                rows.append(to_grid(pos, k, (pos[0], pm, md, pos[-1]), (0.0, tau[0], tau[1], 1.0)))
            else:
                rows.append(to_grid(pos, k, (pos[0], pos[-1]), (0.0, 1.0)))
        else:
            lo, hi = ((-np.inf, pm), (pm, md), (md, np.inf))[unit]
            m = (pos >= lo) & (pos < hi)
            if not usable(pos[m]):
                left += 1
                continue
            rows.append(to_grid(pos[m], k[m], (pos[m][0], pos[m][-1]), (0.0, 1.0)))
    return np.array(rows).reshape(-1, GRID_N), left


# ---------------------------------------------------------------- pooling check (pure, tested by --check)

FPCA_SEGMENTS = [(a, part) for a in ARTERIES for part in range(3)]


def seg_grids(P, sd):
    """{(artery, part): (grid matrix, participant ids)} of the segment curves (ends aligned) at smoothing sd."""
    out = {}
    for a, part in FPCA_SEGMENTS:
        rows, ids = [], []
        for i, prof in enumerate(P[a]):
            X, _ = curves([prof], part, "ends", sd)
            if len(X):
                rows.append(X[0])
                ids.append(prof[4] if len(prof) > 4 else f"{a}{i}")
        out[(a, part)] = (np.array(rows).reshape(-1, GRID_N), np.array(ids, dtype=object))
    return out


# ---------------------------------------------------------------- server

def artery_profiles(pid):
    """Raw profile rows (id, artery, pos, kappa) and boundary rows (id, artery, pm, md, end) of one participant."""

    try:
        arts = split(*graph(tracer_tree(pid)), roots=tracer_ostia(pid))
    except Exception:  # noqa: BLE001 - no profiles; counted as missing
        return [], []
    prof, meta = [], []
    for a in ARTERIES:
        if a not in arts:
            continue
        pm, md, end, _, Y, s = arts[a]
        pos, kappa = curvature_profile(Y, s=s)
        prof += [(pid, a, p, k) for p, k in zip(pos, kappa)]
        meta.append((pid, a, pm, md, end))
    return prof, meta


def collect(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            res = pool.map(artery_profiles, ids, chunksize=4)
    else:
        res = [artery_profiles(pid) for pid in ids]
    prof = pd.DataFrame([r for p, _ in res for r in p], columns=["id", "artery", "pos", "kappa"])
    meta = pd.DataFrame([r for _, m in res for r in m], columns=["id", "artery", "pm", "md", "end"])
    return prof, meta


def by_artery(prof, meta):
    """{artery: [(pos, kappa, pm, md, id), ...]} in participant order."""
    out = {a: [] for a in ARTERIES}
    groups = dict(tuple(prof.groupby(["id", "artery"], sort=False)))
    for r in meta.itertuples(index=False):
        g = groups.get((r.id, r.artery))
        if g is not None:
            out[r.artery].append((g["pos"].to_numpy(float), g["kappa"].to_numpy(float), r.pm, r.md, r.id))
    return out


# ====================================================================================================
# profile_extremes_3d (was CGPS_data/thesis_final/profile_extremes_3d.py)
# ====================================================================================================
# segment grids of the curvature profiles
# Full description: DOC_EXTREMES in s05_curvature_profile.py.


# ---------------------------------------------------------------- curves and choice (pure)

def segment_grids(profiles, part, sd, portion=(0.0, 1.0), min_length=MIN_LENGTH):
    """(ids, grid matrix, raw curves) of one segment, cut and gridded exactly as fpca_options.curves; portion keeps
    the fraction a..b of the segment's arc length (default the whole segment); a cut curve shorter than min_length mm
    (default 10, as fpca_options.usable) or with fewer than five points is left out."""
    ids, rows = [], []
    for pos, kappa, pm, md, pid in profiles:
        k = smooth(pos, kappa, sd)
        lo, hi = ((-np.inf, pm), (pm, md), (md, np.inf))[part]
        m = (pos >= lo) & (pos < hi)
        if portion != (0.0, 1.0) and m.any():
            p0, p1 = pos[m][0], pos[m][-1]
            m &= (pos >= p0 + portion[0] * (p1 - p0)) & (pos <= p0 + portion[1] * (p1 - p0))
        if m.sum() < MIN_POINTS or pos[m][-1] - pos[m][0] < min_length:
            continue
        rows.append(to_grid(pos[m], k[m], (pos[m][0], pos[m][-1]), (0.0, 1.0)))
        ids.append(pid)
    return ids, np.array(rows).reshape(-1, GRID_N)


# ====================================================================================================
# baseline_plaque_geometry (was CGPS_data/thesis_final/baseline_plaque_geometry.py)
# ====================================================================================================
# plaque groups at baseline, risk-factor matrix, FPCA, score test, p-value formats
# Full description: DOC_BASELINE in s07_secondary_plaque.py.


KINDS = {  # the two definitions of the group with plaque; every comparison is run for both (user, 2026-12-05)
    "obstructive": dict(min_rank=3, sick="obstructive", Sick="Obstructive", plaque="obstructive plaque",
                        title="obstructive plaque at baseline", group="obstructive in the segment", suffix=""),
    "any": dict(min_rank=1, sick="plaque", Sick="Plaque", plaque="plaque",
                title="any plaque at baseline (minimal or worse)", group="plaque in the segment", suffix="_any")}


W = dict(KINDS["obstructive"])


def use(kind):
    W.clear()
    W.update(KINDS[kind])


CONT = ("age", "sbp", "tc", "hdl")


FPCA_K = 1


FPCA_MIN = max(MIN_CELL, FPCA_K + 1)


# ---------------------------------------------------------------- groups (pure, tested by --check)

def groups(bl, have, min_rank=MODERATE, word="obstructive"):
    """(flow, person table D) of the participants who can enter a comparison: plaque-free or with plaque graded
    min_rank or worse (MODERATE: obstructive; 1: any plaque) in at least one of the nine segments, with BL tracer files
    and the six risk factors. Columns: clean (1 plaque-free), obs_<seg> (1 graded min_rank or worse in that segment at
    BL) and the risk factors. bl indexed by id (cohort_tables.by_id), have the ids with tracer files."""

    clean = (num(bl["ct_cag_sis"]) == 0) & (num(bl["ct_cag_sss"]) == 0)
    obs = (ranks(bl, SEGS) >= min_rank) & ~clean.to_numpy()[:, None]
    D = pd.DataFrame({"clean": clean.astype(float), **{f"obs_{s}": obs[s].astype(float) for s in SEGS}})
    for k, c in RISK.items():
        c = AGE_FALLBACK if k == "age" and c not in bl else c
        D[k] = (yes if k in ("male", "smoking") else num)(bl[c]) if c in bl else np.nan
    tracer = D.index.isin(list(have))
    risk_ok = D[list(RISK)].notna().all(axis=1)
    any_obs = obs.any(axis=1)
    bif = obs[list(BIF_SEGS)].any(axis=1)

    flow = Counter()
    flow["BL participants"] = len(bl)
    flow["plaque-free at baseline"] = int(clean.sum())
    flow[f"{word} in the pLAD or pLCx"] = int(bif.sum())
    for s in SEGS:
        flow[f"{word} in the {SEG_SHORT[s]}"] = int(obs[s].sum())
    flow[f"plaque, none {GRADES[min_rank]} or worse in the nine segments (in no comparison)"] = \
        int((~clean & ~any_obs).sum())
    for name, m in (("plaque-free", clean), (f"{word} in any of the nine", any_obs)):
        flow[f"{name}: no tracer files"] = int((m & ~tracer).sum())
        flow[f"{name}: missing risk factor"] = int((m & tracer & ~risk_ok).sum())
        flow[f"{name}: with tracer files and risk factors"] = int((m & tracer & risk_ok).sum())
    return flow, D[(clean | any_obs) & tracer & risk_ok]


def group_of(D, segs):
    """0 plaque-free, 1 obstructive in any of segs, NaN for everyone else (left out of this comparison)."""
    y = pd.Series(np.nan, index=D.index)
    y[D["clean"] == 1] = 0.0
    y[(D[[f"obs_{s}" for s in segs]] == 1).any(axis=1)] = 1.0
    return y


def risk_matrix(D, ref=None):
    """The six risk factors: the four continuous ones centred and divided by their SD over ref (default D)."""
    ref = D if ref is None else ref
    cols = [(D[c] - ref[c].mean()) / ref[c].std() for c in CONT] + [D["male"], D["smoking"]]
    return np.column_stack(cols).astype(float)


def _fpca(X, k):
    """curvature_covariates.fpca without the warning for a zero eigenvalue in a small group (scores unused)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return fpca(X, k)


# ---------------------------------------------------------------- part 3: scores on shared shapes

def score_test(X, g, d, k=FPCA_K):
    """Shared FPCA of the curves X (both groups), then obstructive ~ risk factors + average curvature (+ the k scores):
    LR test q = k, OR per SD of each score, and each group's mean score with its 95% CI."""
    _, V, lam, fve, Z = _fpca(X, k)
    Z = Z / Z.std(axis=0, ddof=1)
    avg = X.mean(axis=1)
    X0 = np.column_stack([np.ones(len(g)), risk_matrix(d), (avg - avg.mean()) / avg.std(ddof=1)])
    f0 = fit_glm(X0, g)
    f1 = fit_glm(np.column_stack([X0, Z]), g)
    lr, p = lr_test(f0, f1, k)
    return {"V": V, "fve": fve, "b": f1["beta"][-k:], "se": f1["se"][-k:], "lr": lr, "p": p,
            "means": [[mean_ci(Z[g == gv, j]) for j in range(k)] for gv in (0, 1)]}


# ---------------------------------------------------------------- report

def fmt_p(p):
    return "" if p is None or np.isnan(p) else (f"{p:.3f}" if p >= 0.001 else "<0.001")


def fmt_p_tex(p):
    """'= 0.012' or '< 0.001' for a figure (cmr10 has no '<' glyph, so it goes through mathtext)."""
    t = fmt_p(p)
    return f"$<$ {t[1:]}" if t.startswith("<") else f"= {t}"
