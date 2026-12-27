"""Geometric Features (sec:method-features): the checks of the bifurcation angle, the LAD/LCx asymmetry and the curvature on synthetic shapes.

    python CGPS_data/thesis_final/s02_features.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/s02_features.py --check               # every check of this section, no data

Commands (each was a script of its own until 2026-12-06; its docstring is DOC_<COMMAND> below):
  angle                  Left main bifurcation angle: the bifurcation feature of the who model (sec:method-angle, 03a_bifurcation_angle.tex).
  asymmetry              Left main diameter ratios: the two ratio features of the who model (sec:method-ratio, 03b_daughter_ratio.tex).
  curvature              Average curvature per segment: the curvature feature of the who model (sec:method-curvature, 03d_curvature.tex).

Shared functions are in helpers.py.
"""


import argparse
import sys
from pathlib import Path

import numpy as np

import helpers
from helpers import point_at_depth


# ====================================================================================================
# angle: was CGPS_data/thesis_final/bifurcation_angle.py
# ====================================================================================================

DOC_ANGLE = """Left main bifurcation angle: the bifurcation feature of the who model (sec:method-angle, 03a_bifurcation_angle.tex).

    from helpers import tree_angle
    tree_angle(tree)  # degrees, or nan

    python CGPS_data/thesis_final/s02_features.py angle --check   # synthetic shapes, needs no data

The angle between the LAD and the LCx (angle B of the European Bifurcation Club, the distal angle of
Medrano-Gracia et al. 2016), in 3D. Depth is arc length from the LM bifurcation point O, the first point
that helpers.split gives both arteries (arc length 0 on each). Each artery is represented by its
eleven points at DEPTHS, 5 to 10 mm in 0.5 mm steps (point_at_depth, linear interpolation between
centerline points), and its direction is the least-squares line through them, pointing away from O
(artery_direction). The feature is the angle between the two directions (method="fit", the default).
Fewer than 10 mm of either artery, or two arteries with no shared start (the LAD and LCx paths of
helpers.split start after a labelled LM then): nan. No smoothing of the points.

method="origin" keeps the previous definition, the mean over DEPTHS of the angle between the lines from
O to the two points at each depth; for a sensitivity run only. Fitted line chosen 2026-11-11 (with the
user, bifurcation_plan.md): with lines from O a true 75 deg reads about 65 deg when O sits 1 mm upstream
of the real split and 54 deg at 2 mm, while the fitted line stays at 75 deg (check()). Its costs: more
sensitive to point noise, and bends within 5 to 10 mm enter more (arteries curving apart from 60 deg).
It is also the closer reading of the atlas ("linear approximations of the centrelines", "average in the
5-10 mm depth interval"); the paper does not say how its lines were fitted.
Angles not used: LM-LAD and LM-LCx (only LAD-LCx was associated with stenosis when all three were
measured in the same patients, Cui et al. 2017), the inflow angle (no difference between stenosed and
stenosis-free bifurcations, Zhang et al. 2024). The LM is 10.5 +- 5.3 mm long in the atlas, so LM-based
angles often lack a 5 to 10 mm stretch.

Replaces who_where_readiness.lm_bifurcation_angle (Medis labels, a 2 to 8 mm centroid direction, a
bifurcation point per daughter).
"""


# ---------------------------------------------------------------- checks on synthetic shapes (no data)

def _arc_angle(s):
    return np.r_[0, np.cumsum(np.linalg.norm(np.diff(s, axis=0), axis=1))]


def _straight(deg, n=200, length=30.0, plane_tilt=0.0):
    """Two straight daughters from the origin with `deg` between them, in a plane tilted by plane_tilt."""
    t = np.linspace(0, length, n)
    a = np.radians(deg / 2)
    u = np.array([np.cos(a), np.sin(a), 0.0])
    v = np.array([np.cos(a), -np.sin(a), 0.0])
    out = []
    for w in (u, v):
        Y = t[:, None] * w
        c, s_ = np.cos(plane_tilt), np.sin(plane_tilt)
        Y = Y @ np.array([[1, 0, 0], [0, c, -s_], [0, s_, c]]).T
        out.append((Y, _arc_angle(Y)))
    return out


def _upstream(lad, cx, delta):
    """The same two daughters with a shared straight stem of delta mm before the true split, so the
    bifurcation point O sits delta mm upstream of it."""
    stem = np.linspace(-delta, 0, 50)[:-1, None] * np.array([1.0, 0.0, 0.0])
    out = []
    for Y, _ in (lad, cx):
        Z = np.r_[stem, Y]
        out.append((Z, _arc_angle(Z)))
    return out


def _circles(start_deg=60, R=30.0, length=20.0):
    """Two daughters on circles of radius R through the origin, start_deg apart, curving away from each other."""
    t = np.linspace(0, length / R, 4000)
    a = np.radians(start_deg / 2)
    arcs = []
    for sign in (1, -1):
        phi = sign * a
        centre = R * np.array([-np.sin(phi), np.cos(phi), 0.0]) * sign
        ang = np.arctan2(-centre[1], -centre[0])
        Y = np.c_[centre[0] + R * np.cos(ang + sign * t), centre[1] + R * np.sin(ang + sign * t), 0 * t]
        arcs.append((Y, _arc_angle(Y)))
    return arcs


def check_angle():
    """Known answers for both methods. Prints the effect of a misplaced bifurcation point and of bends."""
    rng = np.random.default_rng(0)
    for method in ("fit", "origin"):
        for deg in (40, 75, 90, 120, 160):
            lad, cx = _straight(deg)
            Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
            lad_r, cx_r = (lad[0] @ Q.T + 3.0, lad[1]), (cx[0] @ Q.T + 3.0, cx[1])
            assert abs(helpers.lm_angle(lad, cx, method=method) - deg) < 1e-6, f"{method}: straight daughters at {deg} deg"
            assert abs(helpers.lm_angle(lad_r, cx_r, method=method) - deg) < 1e-6, f"{method}: rigid motion changed the angle"

        # unevenly spaced points on the same lines give the same angle
        lad, cx = _straight(75, n=4000)
        sub = []
        for Y, s in (lad, cx):
            k = np.unique(np.r_[0, np.sort(rng.choice(np.arange(1, 3999), 120, replace=False)), 3999])
            sub.append((Y[k], s[k]))
        assert abs(helpers.lm_angle(*sub, method=method) - 75) < 1e-3, f"{method}: the angle depends on point spacing"

        short, other = _straight(60, length=9.0)
        assert np.isnan(helpers.lm_angle(short, other, method=method)), f"{method}: an artery under 10 mm must give nan"
        lad, cx = _straight(60)
        cx = (cx[0] + 1.0, cx[1])
        assert np.isnan(helpers.lm_angle(lad, cx, method=method)), f"{method}: no shared start must give nan"

    # bifurcation point placed upstream of the true split of two straight daughters 75 degrees apart
    print("straight daughters 75 deg apart, bifurcation point delta mm upstream of the true split")
    for delta in (0.0, 0.5, 1.0, 2.0, 3.0):
        arms = _upstream(*_straight(75), delta) if delta else _straight(75)
        fit, orig = helpers.lm_angle(*arms), helpers.lm_angle(*arms, method="origin")
        print(f"  delta {delta:>3} mm: fit {fit:.1f} deg, from O {orig:.1f} deg")
        assert abs(fit - 75) < 1e-6, "the fitted angle must not depend on where O sits before the split"

    # circular daughters bending away from each other: the angle widens with depth
    arcs = _circles()
    print("daughters on circles of radius 30 mm, 60 deg apart at the start: angle from O at depth d")
    for d in (2, 5, 7.5, 10, 15):
        L, C = helpers.point_at_depth(*arcs[0], d), helpers.point_at_depth(*arcs[1], d)
        print(f"  d {d:>4} mm: {helpers.angle_between(L, C):.1f} deg")
    print(f"  fit {helpers.lm_angle(*arcs):.1f} deg, from O (mean over 5 to 10 mm) {helpers.lm_angle(*arcs, method='origin'):.1f} deg")

    print("all checks passed")


def main_angle():
    ap = argparse.ArgumentParser(description=DOC_ANGLE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic-shape checks")
    if ap.parse_args().check:
        check_angle()
    else:
        ap.print_help()


# ====================================================================================================
# asymmetry: was CGPS_data/thesis_final/daughter_ratio.py
# ====================================================================================================

DOC_ASYMMETRY = """Left main diameter ratios: the two ratio features of the who model (sec:method-ratio, 03b_daughter_ratio.tex).

    from helpers import tree_ratios
    tree_ratios(tree, rings_of)  # {"asymmetry": ln(D_LCx / D_LAD), "finet": D_LM / (D_LAD + D_LCx)}, nan where missing
    narrower_rows(asymmetry)     # {"plad": ..., "pcx": ...}, the asymmetry's value on the two model rows

    python CGPS_data/thesis_final/s02_features.py asymmetry --check   # synthetic shapes, needs no data

Diameter of one cross-section: the area-equivalent diameter 2 sqrt(A / pi) of the lumen contour, A the area
of the contour polygon in 3D (contour_diameter), the "effective radius" (A = pi R^2) of Medrano-Gracia et
al. 2016. Diameter of one vessel (reference_diameter), the median of these diameters over a stretch, taken
every 0.5 mm (STEP, the depths of s02_features.py (angle)) by linear interpolation between contours, so densely
sampled parts of the stretch do not count more (2026-11-18; before, the median over the points):
  LAD, LCx  5 to 10 mm downstream of the LM bifurcation point O (DEPTHS). O and the interval are those of
            s02_features.py (angle), so the angle and the diameters describe the same stretch, clear of the
            widened confluence at O.
  LM        0 to 2 mm downstream of the ostium (LM_OSTIUM). The atlas reports the LM at the ostium, one
            cross-section; the 2 mm median over a few contours is this thesis's extension of it (2026-11-11,
            user), so one contour at the aortic junction does not set the value.
The median, so one cross-section widened by a side-branch origin does not move the value.

The features (lm_ratios):
    asymmetry = ln(D_LCx / D_LAD)            0 for equal daughters, < 0 when the LCx is the narrower
    finet     = D_LM / (D_LAD + D_LCx)       Finet et al. 2008 report 0.678 on average
The LM diameter enters Finet's ratio only, so its error (the ostium contour is the least certain in the
tree, and a left main of under about 4 mm puts the ostium window in the confluence) does not reach the
asymmetry. Missing: a daughter shorter than 10 mm, or no shared start of the LAD and the LCx (as for the
angle) -> both nan; a left main shorter than 2 mm or with fewer than 2 contours in its first 2 mm -> Finet
nan, asymmetry kept.

Model rows (narrower_rows, decided 2026-11-18): |asymmetry| enters only the proximal segment of the narrower
daughter, 0 on the wider one, so pLAD = max(a, 0) and pCX = max(-a, 0). Garcha and Grande Gutierrez 2025
(p. 6, Fig. 4) found low wall shear stress "in the smaller-of-the-two branches". The model scales the value
by its SD over persons but does not centre it, so 0 keeps meaning equal daughters or the wider one.

Not used (header of 03b_daughter_ratio.tex): the LM->LAD and LM->LCx ratios planned before 2026-11-11.
Diameters from a lumen surface (surface_diameters, 2026-11-19). The lumen predictions hold no contour per
step, only a triangle mesh (lumen_probe.md: lumen_surface_ostium_pruned.vtk). The surface is cut with the plane
through the centerline point at each depth of SECTION_DEPTHS (5 to 10 mm from O every STEP mm), perpendicular
to the centerline (the direction from the point 1 mm before to the point 1 mm after). Of the closed loops of
the cut, the one that encloses the centerline point is the cross-section (the smallest, if several do), and
its area-equivalent diameter is taken. A vessel's diameter is the median of its free cuts, at least helpers.MIN_CUTS = 5 of them (helpers.free_median,
2026-12-27; before, one cut without a diameter left the participant out). No diameter at that depth when no closed loop encloses the point (the
surface ends, or the cut leaves CUT_RADIUS), or when the loop also encloses the point where the other
daughter's centerline crosses the plane (both daughters in one loop near O). The same function is used for
the tracer and the Medis lumen in s03_reliability.py (medis), so both diameters come from one method.
tree_asymmetry (2026-11-19) is the cohort feature: one tree and its own surface, nothing from another tree, so
s03_reliability.py (medis) runs it unchanged on the tracer and on Medis. Open: tracer_rings (a contour per point) stays
unimplemented; tree_asymmetry is not yet wired into progression_who_pooled.py.
"""


def narrower_rows(asym):
    """Value of the asymmetry a = ln(D_LCx / D_LAD) on the pLAD and pCX rows: |a| on the narrower daughter,
    0 on the wider one (a > 0: the LAD is the narrower). nan on both when a is missing."""
    if not np.isfinite(asym):
        return {"plad": np.nan, "pcx": np.nan}
    return {"plad": max(asym, 0.0), "pcx": max(-asym, 0.0)}


def _arc_asymmetry(Y):
    return np.r_[0, np.cumsum(np.linalg.norm(np.diff(Y, axis=0), axis=1))]


def tracer_rings(path):
    """Lumen contour per centerline point of a tracer tree."""
    raise NotImplementedError(
        "tracer_rings: the lumen predictions hold a surface mesh, no contour per step (lumen_probe.md, "
        "2026-11-19); use surface_diameters on tracer_io.tracer_lumen")


def tree_ratios(tree, rings_of, roots=None):
    """Asymmetry and Finet's ratio of one tree. rings_of(Y) gives the lumen contour (m, 3) of each
    centerline point of Y (n, 3), or None where there is none. nan without an LM label (bifurcation_angle.has_lm).
    roots: the tree's own ostia, as split_trunks.split takes them (tracer_io.tracer_ostia)."""
    from helpers import has_lm
    from helpers import graph, left_main, split  # here so --check runs without the shared modules

    nan = {"asymmetry": np.nan, "finet": np.nan}
    if not has_lm(tree):
        return nan
    X, lab, G = graph(tree)
    roots = roots or {}
    arteries = split(X, lab, G, roots=roots)
    if "LAD" not in arteries or "CX" not in arteries:
        return nan
    (*_, Yl, sl), (*_, Yc, sc) = arteries["LAD"], arteries["CX"]
    if not np.allclose(Yl[0], Yc[0]):
        return nan  # no shared bifurcation point, as in bifurcation_angle.lm_angle
    Ym = left_main(X, lab, G, roots)
    out = []
    for Y, s in ((Yl, sl), (Yc, sc), (Ym, _arc_asymmetry(Ym))):
        rings = rings_of(Y)
        out.append((s, [helpers.contour_diameter(r) if r is not None else np.nan for r in rings]))
    return helpers.lm_ratios(*out)


# ---------------------------------------------------------------- checks on synthetic shapes (no data)

def _ring(centre, normal, a, b, m=720):
    """Ellipse with semi-axes a and b around centre, in the plane perpendicular to normal."""
    n = normal / np.linalg.norm(normal)
    e1 = np.cross(n, [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    t = np.linspace(0, 2 * np.pi, m, endpoint=False)
    return centre + a * np.cos(t)[:, None] * e1 + b * np.sin(t)[:, None] * e2


def _tube(direction, D, length, rng, widen_at=None):
    """Straight vessel from the origin with unevenly spaced points and circular contours of diameter D;
    widen_at (mm) widens the one contour nearest to it to 1.6 D."""
    s = np.r_[0, np.cumsum(rng.uniform(0.3, 1.2, 400))]
    s = s[s <= length]
    u = np.asarray(direction, float) / np.linalg.norm(direction)
    Y = s[:, None] * u
    Ds = np.full(len(s), D)
    if widen_at is not None:
        Ds[np.argmin(np.abs(s - widen_at))] = 1.6 * D
    rings = [_ring(y, u, d / 2, d / 2) for y, d in zip(Y, Ds)]
    return s, np.array([helpers.contour_diameter(r) for r in rings])


def check_asymmetry():
    """Known answers."""
    rng = np.random.default_rng(0)
    # contours: circle and ellipse of known area, under a rigid motion
    for a, b in ((1.5, 1.5), (2.0, 1.0), (1.8, 1.2)):
        Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        ring = _ring(np.zeros(3), np.array([0.3, -0.5, 1.0]), a, b)
        for r in (ring, ring @ Q.T + np.array([10.0, -4.0, 2.5])):
            assert abs(helpers.contour_diameter(r) - 2 * np.sqrt(a * b)) < 1e-4, f"ellipse {a} x {b}"
    sq = np.array([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0.0]])
    assert abs(helpers.contour_area(sq) - 4.0) < 1e-12 and abs(helpers.contour_area(sq[::-1]) - 4.0) < 1e-12, "orientation"

    # tubes of known diameter, unevenly spaced points: exact asymmetry and Finet's ratio
    d_lm, d_lad, d_cx = 3.39, 2.75, 2.25  # Finet's ratio 3.39 / 5.00 = 0.678, the mean of Finet et al. 2008
    lad = _tube([1, 0.4, 0], d_lad, 30, rng)
    cx = _tube([1, -0.6, 0.2], d_cx, 30, rng)
    lm = _tube([-1, 0, 0.1], d_lm, 14, rng, widen_at=13.0)  # widened at its O end: outside the ostium window
    r = helpers.lm_ratios(lad, cx, lm)
    assert abs(r["asymmetry"] - np.log(d_cx / d_lad)) < 1e-4, "asymmetry of known tubes"
    assert abs(r["finet"] - 0.678) < 1e-4, "Finet's ratio of known tubes"
    print(f"tubes LM {d_lm}, LAD {d_lad}, LCx {d_cx} mm: asymmetry {r['asymmetry']:.4f} "
          f"(ln {d_cx}/{d_lad} = {np.log(d_cx / d_lad):.4f}), Finet {r['finet']:.4f}")
    assert abs(helpers.lm_ratios(cx, cx, lm)["asymmetry"]) < 1e-12, "equal daughters must give asymmetry 0"

    # model rows: |a| on the narrower daughter only
    rows = narrower_rows(r["asymmetry"])  # the LCx (2.25 mm) is the narrower
    assert rows["plad"] == 0.0 and abs(rows["pcx"] - np.log(d_lad / d_cx)) < 1e-4, "narrower LCx: pCX row only"
    rows = narrower_rows(helpers.lm_ratios(cx, lad, lm)["asymmetry"])  # swapped: the LAD is the narrower
    assert rows["pcx"] == 0.0 and abs(rows["plad"] - np.log(d_lad / d_cx)) < 1e-4, "narrower LAD: pLAD row only"
    assert narrower_rows(helpers.lm_ratios(cx, cx, lm)["asymmetry"]) == {"plad": 0.0, "pcx": 0.0}, "equal daughters: 0, 0"
    assert all(np.isnan(v) for v in narrower_rows(np.nan).values()), "missing asymmetry: nan on both rows"

    # one cross-section widened (side-branch origin) inside the window leaves the median unchanged
    lad_w = _tube([1, 0.4, 0], d_lad, 30, rng, widen_at=7.0)
    assert np.max(lad_w[1]) > 1.5 * d_lad, "the widened contour must be in the data"
    assert abs(helpers.reference_diameter(*lad_w) - d_lad) < 1e-4, "one widened cross-section must not move the median"

    # missing rules
    lm_short = _tube([-1, 0, 0], d_lm, 1.5, rng)
    r = helpers.lm_ratios(lad, cx, lm_short)
    assert np.isnan(r["finet"]) and np.isfinite(r["asymmetry"]), "LM under 2 mm: Finet nan, asymmetry kept"
    r = helpers.lm_ratios(lad, cx, _tube([-1, 0, 0], d_lm, 4.0, rng))
    assert abs(r["finet"] - 0.678) < 1e-4, "a 4 mm LM still has its ostium window"
    cx_short = _tube([1, -0.6, 0.2], d_cx, 9, rng)
    r = helpers.lm_ratios(lad, cx_short, lm)
    assert np.isnan(r["finet"]) and np.isnan(r["asymmetry"]), "short daughter: both nan"
    assert np.isnan(helpers.reference_diameter([0.0, 5.0, 10.0], [2.0, np.nan, np.nan])), "fewer than 2 points"

    # the window must not depend on point spacing: a dense and a sparse sampling of one tapering vessel
    s_dense = np.linspace(0, 20, 4001)
    s_sparse = np.unique(np.r_[0, np.sort(rng.uniform(0, 20, 60)), 20])
    taper = lambda s: 3.0 - 0.02 * s  # noqa: E731
    a, b = helpers.reference_diameter(s_dense, taper(s_dense)), helpers.reference_diameter(s_sparse, taper(s_sparse))
    assert abs(a - taper(7.5)) < 1e-9 and abs(b - taper(7.5)) < 1e-9, "median of a linear taper is mid-window"
    # points crowded into the first millimetre of the window must not pull the median there
    s_crowd = np.r_[np.linspace(0, 5, 11), np.linspace(5, 6, 200), np.linspace(6.5, 20, 28)]
    assert abs(helpers.reference_diameter(s_crowd, taper(s_crowd)) - taper(7.5)) < 1e-9, "crowded points must not count more"
    check_surface()
    check_reader()
    print("all checks passed")


def _vtk_bytes(V, cells, layout="5.1", binary=False, kind="POLYGONS"):
    """A legacy VTK POLYDATA file of points V and one block of cells (index lists), for check_reader."""
    def block(a, dt):
        a = np.asarray(a)
        return a.astype(">" + dt).tobytes() + b"\n" if binary else (" ".join(map(str, a.tolist())) + "\n").encode()
    head = f"# vtk DataFile Version {'5.1' if layout == '5.1' else '4.2'}\ncheck\n{'BINARY' if binary else 'ASCII'}\n"
    out = (head + f"DATASET POLYDATA\nPOINTS {len(V)} double\n").encode() + block(np.ravel(V), "f8")
    if layout == "5.1":
        offs = np.r_[0, np.cumsum([len(c) for c in cells])]
        out += f"{kind} {len(offs)} {offs[-1]}\nOFFSETS vtktypeint64\n".encode() + block(offs, "i8")
        out += b"CONNECTIVITY vtktypeint64\n" + block(np.concatenate(cells), "i8")
    else:
        flat = np.concatenate([np.r_[len(c), c] for c in cells])
        out += f"{kind} {len(cells)} {len(flat)}\n".encode() + block(flat, "i4")
    return out


def check_reader():
    """surface() reads the triangles of the arrays fast path exactly as the list path did (same triangles, same
    order), in both VTK layouts, ASCII and binary, for triangles, mixed polygons and triangle strips."""
    import tempfile


    def slow(data):  # the list path of surface() before 2026-11-25
        v = helpers.read_vtk_legacy(data)
        tris = [(c[0], c[k], c[k + 1]) for c in v["cells"].get("POLYGONS", []) for k in range(1, len(c) - 1)]
        tris += [(c[k], c[k + 1], c[k + 2]) for c in v["cells"].get("TRIANGLE_STRIPS", []) for k in range(len(c) - 2)]
        return np.asarray(v["points"], float), np.asarray(tris, int)

    V, F = _tube_mesh(np.zeros(3), [1, 0.4, 0], 2.5, 3)
    meshes = {"triangles": ("POLYGONS", [list(f) for f in F]),
              "mixed": ("POLYGONS", [list(f) for f in F[:10]] + [[0, 1, 2, 3], [4, 5, 6, 7, 8]]),
              "quads": ("POLYGONS", [[0, 1, 65, 64], [1, 2, 66, 65]]),
              "strips": ("TRIANGLE_STRIPS", [[0, 64, 1, 65, 2, 66], [3, 67, 4, 68, 5, 69]])}
    with tempfile.TemporaryDirectory() as tmp:
        for name, (kind, cells) in meshes.items():
            for layout in ("5.1", "4.2"):
                for binary in (False, True):
                    data = _vtk_bytes(V, cells, layout, binary, kind)
                    f = Path(tmp) / f"{name}_{layout}_{binary}.vtk"
                    f.write_bytes(data)
                    (V1, F1), (V2, F2) = helpers.surface(f), slow(data)
                    assert np.array_equal(V1, V2) and np.array_equal(F1, F2), (name, layout, binary)
        assert helpers.read_vtk_legacy(_vtk_bytes(V, meshes["triangles"][1]))["cells"]["POLYGONS"][0] == list(F[0])  # default unchanged
    print("surface reader: arrays fast path equals the list path (2 layouts, ASCII and binary, 4 meshes)")


def _tube_mesh(origin, direction, D, length, step=0.25, m=64):
    """Triangle mesh of a straight open tube of diameter D (rings of m points every step mm)."""
    u = np.asarray(direction, float) / np.linalg.norm(direction)
    rings = [_ring(np.asarray(origin, float) + x * u, u, D / 2, D / 2, m) for x in np.arange(0, length + 1e-9, step)]
    V = np.concatenate(rings)
    F = [(i * m + j, i * m + (j + 1) % m, (i + 1) * m + j) for i in range(len(rings) - 1) for j in range(m)]
    F += [(i * m + (j + 1) % m, (i + 1) * m + (j + 1) % m, (i + 1) * m + j) for i in range(len(rings) - 1) for j in range(m)]
    return V, np.array(F)


def check_surface():
    """Known diameters from plane cuts of tube meshes."""
    d_lad, d_cx = 2.75, 2.25
    u_lad, u_cx = np.array([1, 0.4, 0.0]), np.array([1, -0.6, 0.2])
    V, F = helpers.merge([_tube_mesh(0.5 * u_lad / np.linalg.norm(u_lad), u_lad, d_lad, 30),
                  _tube_mesh(0.5 * u_cx / np.linalg.norm(u_cx), u_cx, d_cx, 30)])
    line = lambda u, L: np.linspace(0, L, 121)[:, None] * u / np.linalg.norm(u)  # noqa: E731
    lad, cx = line(u_lad, 30), line(u_cx, 30)
    D_lad = helpers.surface_diameters(V, F, lad, _arc_asymmetry(lad), cx)
    D_cx = helpers.surface_diameters(V, F, cx, _arc_asymmetry(cx), lad)
    poly = np.sqrt(64 * np.sin(2 * np.pi / 64) / (2 * np.pi))  # a 64-gon's area-equivalent diameter / D
    assert np.allclose(D_lad, d_lad * poly, rtol=2e-3) and np.allclose(D_cx, d_cx * poly, rtol=2e-3), (D_lad, D_cx)
    a = np.log(helpers.reference_diameter(helpers.SECTION_DEPTHS, D_cx) / helpers.reference_diameter(helpers.SECTION_DEPTHS, D_lad))
    assert abs(a - np.log(d_cx / d_lad)) < 1e-3, a
    print(f"plane cuts of tube meshes: LAD {np.median(D_lad):.3f}, LCx {np.median(D_cx):.3f} mm "
          f"(64-gons of {d_lad}, {d_cx}); asymmetry {a:.4f}")
    # the mesh ends at 8 mm: no closed loop beyond it
    V8, F8 = _tube_mesh(np.zeros(3), u_lad, d_lad, 8)
    D8 = helpers.surface_diameters(V8, F8, lad, _arc_asymmetry(lad), cx)
    assert np.isfinite(D8[helpers.SECTION_DEPTHS <= 7.5]).all() and np.isnan(D8[helpers.SECTION_DEPTHS >= 8.5]).all(), D8
    # one wide tube around both daughters (they run 0.75 mm apart at 5 mm): no diameter
    near_cx = line([1, 0.15, 0], 30)
    Vw, Fw = _tube_mesh(np.zeros(3), [1, 0, 0], 8.0, 30)
    assert np.isnan(helpers.surface_diameters(Vw, Fw, line([1, 0, 0], 30), _arc_asymmetry(line([1, 0, 0], 30)), near_cx)).all()
    # the free cuts: a daughter whose lumen ends at 8 mm keeps its diameter from the cuts before that
    r = helpers.daughter_asymmetry(V, F, (lad, _arc_asymmetry(lad)), (cx, _arc_asymmetry(cx)))
    assert r["reason"] == "ok" and abs(r["asym"] - np.log(d_cx / d_lad)) < 1e-3, r
    V2, F2 = helpers.merge([_tube_mesh(0.5 * u_lad / np.linalg.norm(u_lad), u_lad, d_lad, 8),
                    _tube_mesh(0.5 * u_cx / np.linalg.norm(u_cx), u_cx, d_cx, 30)])
    r = helpers.daughter_asymmetry(V2, F2, (lad, _arc_asymmetry(lad)), (cx, _arc_asymmetry(cx)))
    assert r["reason"] == "ok" and abs(r["asym"] - np.log(d_cx / d_lad)) < 1e-3, r
    assert 0 < r["n_cut_LAD"] < len(helpers.SECTION_DEPTHS) == r["n_cut_CX"], r
    # merged lumens near O (one wide tube to 5.5 mm): those cuts are left out and the free ones give the known diameters
    Vm, Fm = _tube_mesh(np.zeros(3), [1, 0, 0], 11.0, 5.5)
    n = lambda V, F, keep: (V, F[keep(V[F].mean(1))])  # noqa: E731 - the daughters' surfaces beyond the wide tube only
    parts = [n(*_tube_mesh(0.5 * u / np.linalg.norm(u), u, d, 30), lambda c: c[:, 0] > 5.5)
             for u, d in ((u_lad, d_lad), (u_cx, d_cx))]
    r = helpers.daughter_asymmetry(*helpers.merge([(Vm, Fm), *parts]), (lad, _arc_asymmetry(lad)), (cx, _arc_asymmetry(cx)))
    assert r["reason"] == "ok" and abs(r["asym"] - np.log(d_cx / d_lad)) < 1e-3, r
    assert all(helpers.MIN_CUTS <= r[k] < len(helpers.SECTION_DEPTHS) for k in ("n_cut_LAD", "n_cut_CX")), r
    # the limit itself: 5 usable cuts give the median, 4 do not
    D = np.r_[[2.0, 2.2, 2.4, 2.6], np.full(7, np.nan)]
    assert np.isnan(helpers.free_median(D)) and helpers.free_median(np.r_[D, 2.8]) == 2.4
    # too few free cuts, and a daughter under 10 mm: missing
    r = helpers.daughter_asymmetry(*_tube_mesh(np.zeros(3), u_lad, d_lad, 4), (lad, _arc_asymmetry(lad)), (cx, _arc_asymmetry(cx)))
    assert np.isnan(r["asym"]) and r["reason"] == helpers.FEW_CUTS == "fewer than 5 usable cuts", r
    short = line(u_lad, 9)
    r = helpers.daughter_asymmetry(V, F, (short, _arc_asymmetry(short)), (cx, _arc_asymmetry(cx)))
    assert np.isnan(r["asym"]) and r["reason"] == "a daughter under 10 mm", r


def main_asymmetry():
    ap = argparse.ArgumentParser(description=DOC_ASYMMETRY, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic-shape checks")
    if ap.parse_args().check:
        check_asymmetry()
    else:
        ap.print_help()


# ====================================================================================================
# curvature: was CGPS_data/thesis_final/curvature_feature.py
# ====================================================================================================

DOC_CURVATURE = """Average curvature per segment: the curvature feature of the who model (sec:method-curvature, 03d_curvature.tex).

    from helpers import segment_curvature
    segment_curvature(tree)  # {(artery, 0/1/2 for p/m/d): 1/mm or nan}

    python CGPS_data/thesis_final/s02_features.py curvature --check   # synthetic shapes, needs no data

Each artery of helpers.split gets a curvature profile. At every centerline point P_i with a point
CHORD mm away in a straight line both before (B_i) and after (F_i) it, the chord ends are found by
linear interpolation between centerline points (chord_point), and the curvature is the inverse radius
of the circle through B_i, P_i and F_i, by Menger's formula (menger_curvature):
kappa = 4 A / (|P_i - B_i| |F_i - P_i| |F_i - B_i|), A the area of the triangle, in 1/mm. In 3D the
three points span one plane and A = |a x b| / 2 with a = P_i - B_i, b = F_i - P_i. Three points on a
line give 0. This is the curvature van Zandwijk et al. 2020 computed at 5 mm on CCTA. On a circle it is
exactly 1/R for every radius; the turning angle per mm, theta / CHORD, overestimates it on tight bends
(+4.7 % at R = 5 mm). With both chords CHORD long, kappa = 2 sin(theta / 2) / CHORD, theta the angle
between the chords (the form used until 2026-11-10; same values). No extra smoothing of the points.

The profile is computed on the whole artery and then cut at the segment boundaries, and each segment
gets the arc-length mean of its profile points (trapezoid rule over arc length), so densely sampled
stretches do not count more. Fewer than two profile points in a segment: nan.

Replaces turning_feature.py (theta / CHORD, 2026-11-09). The chord solver is the one of
tortuosity/curvature.py (_at_chord), copied here so thesis_final/ imports nothing from that package.
"""


def segment_curvature(tree, chord=helpers.CHORD, roots=None):
    """{(artery, part): average curvature in 1/mm} for the LAD, LCx and RCA segments of one tree, part 0/1/2 = p/m/d.
    roots: the tree's own ostia, as split_trunks.split takes them (tracer_io.tracer_ostia)."""
    from helpers import graph, split  # imported here so --check runs without the shared modules

    out = {}
    for a, (pm, md, end, _, Y, s) in split(*graph(tree), roots=roots).items():
        for part, T in enumerate(helpers.artery_curvature(Y, s, (0, pm, md, end), chord)):
            out[(a, part)] = T
    return out


# ---------------------------------------------------------------- checks on synthetic shapes (no data)

def _circle(R, n=6000):
    t = np.linspace(0, 1.5 * np.pi, n)
    return np.c_[R * np.cos(t), R * np.sin(t), 0 * t]


def _wavy(s):
    """A made-up 3D artery: a sideways wave with a slow upward drift, sampled at arc-length-ish positions s."""
    return np.c_[s, 4 * np.sin(2 * np.pi * s / 25), 3 * np.cos(s / 9)]


def check_curvature():
    """Known answers. Prints the theta / l vs kappa table used in the 05a header comment."""
    line = np.c_[np.linspace(0, 100, 400), np.zeros(400), np.zeros(400)]
    _, k = helpers.curvature_profile(line)
    assert np.abs(k).max() < 1e-12, "a straight line must have curvature 0"

    print("circle of radius R, chord 5 mm: mean of theta / l and of kappa against 1/R (1/mm)")
    for R in (3, 5, 10, 20, 40):
        P = _circle(R)
        _, kappa = helpers.curvature_profile(P)
        theta_l = 2 * np.arcsin(kappa * helpers.CHORD / 2) / helpers.CHORD  # the turning angle per mm, from kappa (equal chords)
        print(f"  R {R:>2} mm: theta/l {theta_l.mean():.4f} ({100 * (theta_l.mean() * R - 1):+.1f}%), "
              f"kappa {kappa.mean():.4f} ({100 * (kappa.mean() * R - 1):+.2f}%), 1/R {1 / R:.4f}")
        assert np.allclose(kappa, 1 / R, rtol=1e-4), f"kappa must be 1/R on a circle (R = {R})"

    a, b = 8.0, 3.0  # helix: curvature a / (a^2 + b^2), a 3D curve with torsion
    t = np.linspace(0, 6 * np.pi, 8000)
    _, kappa = helpers.curvature_profile(np.c_[a * np.cos(t), a * np.sin(t), b * t])
    true = a / (a * a + b * b)
    print(f"helix a {a}, b {b}: kappa {kappa.mean():.4f} vs true {true:.4f}")
    assert abs(kappa.mean() / true - 1) < 0.01, "helix curvature must be within 1%"

    rng = np.random.default_rng(0)
    s = np.linspace(0, 90, 300)
    P = _wavy(s)
    Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    T0 = helpers.artery_curvature(P, None, (0, 30, 60, 90))
    T1 = helpers.artery_curvature(P @ Q.T + 5.0, None, (0, 30, 60, 90))
    assert np.allclose(T0, T1), "a rigid motion must not change T"

    # Unevenly spaced points (each step 0.4 to 1.6 times the mean spacing h). The boundaries are set on
    # the true arc length, so the check isolates the averaging from where the boundaries fall. Asserted
    # for mean spacings up to 0.5 mm; the 1 mm row is printed only: there the straight polyline steps
    # cut the bends, which shifts T by a few percent whatever the averaging does.
    print("same made-up artery traced at different point densities: T per segment (1/mm)")
    dense = _wavy(np.linspace(0, 90, 20000))
    ds = np.r_[0, np.cumsum(np.linalg.norm(np.diff(dense, axis=0), axis=1))]
    Ts = {}
    for h in (0.125, 0.25, 0.5, 1.0):
        u = np.r_[0, np.cumsum(rng.uniform(0.4 * h, 1.6 * h, int(2 * ds[-1] / h)))]
        u = u[u <= ds[-1]]
        Y = np.c_[[np.interp(u, ds, dense[:, j]) for j in range(3)]].T
        Ts[h] = helpers.artery_curvature(Y, u, (0, 40, 80, u[-1]))
        print(f"  mean spacing {h:<5} mm, {len(u):>4} points: " + ", ".join(f"{x:.4f}" for x in Ts[h]))
    fine = np.array([Ts[h] for h in (0.125, 0.25, 0.5)])
    spread = (fine.max(0) - fine.min(0)) / fine.mean(0)
    print(f"  largest spread, mean spacing 0.125 to 0.5 mm: {100 * spread.max():.1f}%")
    assert spread.max() < 0.03, f"T must not depend on point density (spread {spread.max():.3f})"

    pos, kappa = helpers.curvature_profile(P)
    assert np.isnan(helpers.segment_mean(pos, kappa, 45.0, 45.1)), "fewer than two profile points must give nan"
    print("all checks passed")


def main_curvature():
    ap = argparse.ArgumentParser(description=DOC_CURVATURE, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic-shape checks")
    if ap.parse_args().check:
        check_curvature()
    else:
        ap.print_help()


# ====================================================================================================
# command line
# ====================================================================================================

COMMANDS = {
    "angle": main_angle,
    "asymmetry": main_asymmetry,
    "curvature": main_curvature,
}
CHECKS = ("angle", "asymmetry", "curvature")  # the commands with a --check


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
