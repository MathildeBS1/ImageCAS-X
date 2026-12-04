"""Figure for the Introduction (fig:intro-models, was fig:intro-bifurcation and fig:intro-curvature): one real coronary tree,
then a zoom on the part each model is about. The question itself is in the caption.

    python Thesis_coronary/content/introduction/figures/intro_question_figures.py
    python Thesis_coronary/content/introduction/figures/intro_question_figures.py --sheet 1 100 162   # pick a scan

The tree is scan SCAN_ID of the public ImageCAS-X data set (~/Desktop/Speciale/ImageCAS-X_dataset): its lumen surface
and its left and right centerlines, which carry the CoronaryExplorer codes of tracer_io.CODES (field segment_label,
where the CGPS files have segment_voted). No CGPS data. Everything drawn is computed by the thesis code in
CGPS_data/thesis_final/: split_trunks.split divides the LAD, LCx and RCA into proximal, mid and distal;
bifurcation_angle gives O, the points 5 to 10 mm along each daughter, their fitted directions and theta;
daughter_ratio gives the cross-sections and D_LAD, D_LCx; curvature_feature gives the Menger circles, the profile and
the averages. The numbers are printed.
The surface is drawn by a small renderer here (render): triangles facing the viewer, shaded by a light from the
upper left with a specular highlight, semi-transparent as in utils/display_in_slicer.py, painted back to front;
the centerline is drawn where no other vessel lies in front of it. Each surface vertex takes the colour of the
nearest centerline point: proximal, mid, distal in SERIES (yellow, pink, purple), everything else grey.
Panels, left to right:
- intro_bifurcation: the whole tree (anterior view) with the proximal LAD and LCx in yellow and a box around the
  LM bifurcation; the zoom seen along u_LAD x u_LCx, so theta is drawn at its true size: O, the points 5 to 10 mm,
  the fitted lines, theta, and the cross-sections at 7.5 mm with D_LAD and D_LCx.
- intro_curvature: scan CURVATURE_SCAN alone, the whole tree with all nine segments coloured, one panel WC wide.
2026-12-02 (user): first version, flat made-up schematics, two contrasting panels each.
2026-12-02 (user: "way more advanced, draw the full tree from how the display in slicer input were and then zoom in
depending on the feature"): rewritten as above.
2026-12-02 (user): scan 947; the box on the tree stays, the dashed lines from it to the close-up are removed. pyvista/VTK offscreen rendering hangs on this machine, hence render.
2026-12-02 (user): the bifurcation figure on scan 144 (as fig:intro-design), only the curvature figure on 947; the
curvature figure keeps only the whole tree (close-up and profile removed); intro_curvature_shape removed.
2026-12-02 (user): the two figures joined in one, intro_models: the bifurcation tree and close-up on top, the
curvature tree below, centred.
2026-12-02 (user): one row, the bifurcation close-up on the left and the curvature tree on the right; the whole tree
of the bifurcation scan removed.
2026-12-02 (user): the curvature panel wider than the bifurcation panel; each panel headed by its model name.
Writes intro_models.{pdf,png} next to this file.
2026-12-02 (user): intro_models is no longer in the thesis; draw_bifurcation and draw_curvature are now the middle
panels of intro_bifurcation and intro_curvature, written by intro_design_figure.py.
"""
import argparse
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle
from scipy.ndimage import minimum_filter
from scipy.spatial import ConvexHull, cKDTree

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "CGPS_data" / "thesis_final"))
sys.path.insert(0, str(ROOT / "CGPS_data"))
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "setup"))
import centerline_qc as cq  # noqa: E402
from bifurcation_angle import DEPTHS, artery_direction, lm_angle, point_at_depth  # noqa: E402
from curvature_feature import curvature_profile, segment_mean  # noqa: E402
from daughter_ratio import section, surface, surface_diameters  # noqa: E402
from figure_colours import GRID, INK, INK2, MUTED, PALETTE, SERIES  # noqa: E402
from split_trunks import graph, split  # noqa: E402
from tracer_io import CODES  # noqa: E402

DATA = Path.home() / "Desktop" / "Speciale" / "ImageCAS-X_dataset"
SCAN_ID = "195"  # the bifurcation figure: a left main that divides in two, no branch inside the angle
CURVATURE_SCAN = "947"
OUT = Path(__file__).resolve().parent
W = 6.3  # inches, the text width
ANTERIOR = (np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]))  # LPS: look from the front, head up
LAO = np.radians(40)  # the whole tree is seen from 40 degrees left anterior oblique, so the LAD and LCx separate
TREE = (np.array([-np.sin(LAO), np.cos(LAO), 0.0]), ANTERIOR[1])

mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False, "axes.formatter.use_mathtext": True,
    "font.size": 10, "text.color": INK, "pdf.fonttype": 42,
})


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


def darken(hex_, a=0.3):
    c = np.array(to_rgb(hex_))
    return tuple((1 - a) * c + a * np.array(to_rgb(INK)))


PMD = tuple(np.array(to_rgb(c)) for c in SERIES)  # proximal, mid, distal
GREY = np.array(tint(MUTED, 0.55))
ANG_COL = PALETTE[2]  # green: theta, as in the Methods figures
NAMES = {"LAD": "LAD", "CX": "LCx", "RCA": "RCA"}


# ---------------------------------------------------------------- data, through the thesis code
def tree_of(sid):
    """Both centerline files of one scan in the structure of tracer_io.tracer_tree (codes from segment_label)."""
    out = []
    for side in ("left", "right"):
        v = cq.read_vtk_legacy((DATA / "centerlines" / f"{sid}.coronary_{side}_centerline.vtk").read_bytes())
        P, code = v["points"], np.asarray(v["point_data"]["segment_label"]).astype(int)
        out += [(P[np.asarray(c)], [CODES[side].get(int(x)) for x in code[np.asarray(c)]])
                for c in v["cells"].get("LINES", []) if len(c) >= 2]
    return out


class Scan:
    def __init__(self, sid):
        self.tree = tree_of(sid)
        self.art = split(*graph(self.tree))
        self.V, self.F = surface(DATA / "surfaces" / f"{sid}.coronary_surface.vtk")
        # the part of each artery point, (artery, 0/1/2) on the LAD, LCx and RCA; a surface vertex takes the part of
        # the nearest artery point unless another centerline point (a side branch, the LM) is clearly nearer
        Ya, part = [], []
        for a, (pm, md, end, _, Y, s) in self.art.items():
            Ya.append(Y)
            part += [(a, int(np.searchsorted([pm, md], x, side="right"))) for x in s]
        Ya = np.concatenate(Ya)
        da, ia = cKDTree(Ya).query(self.V)
        self.cl_pts = np.concatenate([p for p, _ in self.tree])
        kd = cKDTree(self.cl_pts)
        do = kd.query(self.V)[0]
        self.vpart = [part[i] if d <= e + 0.4 else None for i, d, e in zip(ia, da, do)]
        tri = self.V[self.F]
        n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
        c = tri.mean(1)
        out = np.einsum("ij,ij->i", c - self.cl_pts[kd.query(c)[1]], n)
        self.normal = n * np.where(out < 0, -1.0, 1.0)[:, None]  # outward, whatever the mesh's own orientation
        self.centroid = c

    def colours(self, show):
        """RGB per vertex: show maps (artery, part) to a colour; everything else grey."""
        return np.array([np.asarray(show.get(p, GREY)) if p else GREY for p in self.vpart])


# ---------------------------------------------------------------- the renderer
def basis(forward, up):
    f = forward / np.linalg.norm(forward)
    r = np.cross(f, up); r /= np.linalg.norm(r)
    return r, np.cross(r, f), f  # right, up, forward (depth grows away from the viewer)


def project(B, P):
    r, u, f = B
    P = np.atleast_2d(P)
    return np.c_[P @ r, P @ u], P @ f


def render(ax, sc, vcol, B, centre=None, radius=None, lw=0.5, cl_alpha=0.85):
    """Draw the surface of sc seen along B, only the part within radius of centre when given, and its centerline over
    its own lumen (as through the semi-transparent wall of the Slicer view) where no other vessel lies in front."""
    r, u, f = B
    keep = (sc.normal @ f) < 0  # facing the viewer
    if centre is not None:
        keep &= np.linalg.norm(sc.centroid - centre, axis=1) < radius
    F, n = sc.F[keep], sc.normal[keep]
    L = -f + 0.55 * u - 0.45 * r; L /= np.linalg.norm(L)
    H = L - f; H /= np.linalg.norm(H)
    diff = np.clip(n @ L, 0, 1)[:, None]
    spec = np.clip(n @ H, 0, 1)[:, None] ** 12
    rgb = np.clip(vcol[F].mean(1) * (0.55 + 0.45 * diff) + 0.40 * spec, 0, 1)
    xy, z = project(B, sc.V)
    order = np.argsort(-z[F].mean(1))  # back to front
    ax.add_collection(PolyCollection(xy[F[order]], facecolors=rgb[order], edgecolors=rgb[order], linewidths=0.25,
                                     rasterized=True, zorder=1))
    # depth of the nearest front surface on a 0.5 mm grid, to hide centerline behind other vessels
    g, lo = 0.5, xy.min(0)
    ij = ((xy[F].reshape(-1, 2) - lo) / g).astype(int)
    zb = np.full(ij.max(0) + 1, np.inf)
    np.minimum.at(zb, (ij[:, 0], ij[:, 1]), z[F].reshape(-1))
    zb = minimum_filter(zb, size=5)
    for P, _ in sc.tree:
        q, d = project(B, P)
        k = np.clip(((q - lo) / g).astype(int), 0, np.array(zb.shape) - 1)
        vis = d <= zb[k[:, 0], k[:, 1]] + 4.0
        if centre is not None:
            vis &= np.linalg.norm(P - centre, axis=1) < radius - 2
        q = np.where(vis[:, None], q, np.nan)
        ax.plot(q[:, 0], q[:, 1], color=INK, lw=lw, alpha=cl_alpha, solid_capstyle="round", zorder=2)


# ---------------------------------------------------------------- layout
def boxes(H, widths, gap=0.018, L=0.012, R=0.988, PB=0.02, PT=0.98):
    fig = plt.figure(figsize=(W, H))
    bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
    bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)
    avail = R - L - gap * (len(widths) - 1)
    ws = [w * avail for w in widths]
    x0s = L + np.r_[0, np.cumsum(np.array(ws) + gap)][:-1]
    for x0, w in zip(x0s, ws):
        bg.add_patch(FancyBboxPatch((x0, PB), w, PT - PB, transform=fig.transFigure,
                     boxstyle="round,pad=0,rounding_size=0.02", fc=tint(MUTED, 0.08),
                     ec=tint(MUTED, 0.30), lw=0.8, mutation_aspect=W / H))
    return fig, list(zip(x0s, ws))


def panel_box(fig, rect, H, ls="-"):
    """A rounded panel box at rect = (x0, w, y0, h) in figure fractions, drawn below everything else."""
    x0, w, y0, h = rect
    bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
    bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)
    bg.add_patch(FancyBboxPatch((x0, y0), w, h, transform=fig.transFigure, boxstyle="round,pad=0,rounding_size=0.02",
                 fc=tint(MUTED, 0.08), ec=tint(MUTED, 0.30), lw=0.8, ls=ls, mutation_aspect=W / H))
    return bg


def view(fig, box, H, xy_c, half, bottom=0.015, top=0.015, pad=0.012):
    """An equal-aspect axes filling box, centred on xy_c and at least half mm from the centre to each side. box is
    (x0, w) for a box of the full height, or (x0, w, y0, h)."""
    x0, w, y0, h = box if len(box) == 4 else (*box, 0.02, 0.96)
    hgt = h - bottom - top
    ax = fig.add_axes([x0 + pad, y0 + bottom, w - 2 * pad, hgt])
    ax.set_axis_off()
    aspect = (w - 2 * pad) * W / (hgt * H)
    hx, hy = (half * aspect, half) if aspect >= 1 else (half, half / aspect)
    ax.set_xlim(xy_c[0] - hx, xy_c[0] + hx); ax.set_ylim(xy_c[1] - hy, xy_c[1] + hy)
    ax.set_aspect("equal")
    return ax


def tree_panel(fig, box, H, sc, show, zoom_pts, vcol=None, margin=1.06, pad=0.015):
    """The whole tree (TREE view) with a box around the projection of zoom_pts; returns the axes and box. vcol, when
    given, replaces the colours from show."""
    B = basis(*TREE)
    xy, _ = project(B, sc.V)
    ax = view(fig, box, H, (xy.min(0) + xy.max(0)) / 2, (xy.max(0) - xy.min(0)).max() / 2 * margin,
              bottom=pad, top=pad)  # margin: room for labels
    render(ax, sc, sc.colours(show) if vcol is None else vcol, B, lw=0.35)
    if zoom_pts is None:
        lo = hi = None
    else:
        q, _ = project(B, zoom_pts)
        lo, hi = q.min(0) - 4, q.max(0) + 4
        ax.add_patch(Rectangle(lo, *(hi - lo), fill=False, ec=INK, lw=0.8, ls=(0, (3, 2)), zorder=6))
    mid = (xy.min(0) + xy.max(0)) / 2
    for a, txt in NAMES.items():
        if a in sc.art:
            p = project(B, sc.art[a][4][-1])[0][0]
            d = (p - mid) / np.linalg.norm(p - mid)
            ax.annotate(txt, p, xytext=tuple(9 * d), textcoords="offset points", ha="center", va="center",
                        color=INK2, fontsize=8.5, zorder=9)
    return ax, (lo, hi)


def label(ax, B, P, text, dx=0, dy=0, **kw):
    q, _ = project(B, P)
    ax.annotate(text, q[0], xytext=(dx, dy), textcoords="offset points", ha="center", va="center",
                fontsize=kw.pop("fontsize", 9.5), zorder=9, **kw)


def beside(B, Y, s, at, away, gap):
    """Offset in points from the projected point at arc length at of (Y, s), perpendicular to the vessel, on the side
    away from the 3D point away."""
    i = int(np.searchsorted(s, at))
    q, _ = project(B, Y[max(i - 4, 0):i + 5])
    d = q[-1] - q[0]
    nn = np.r_[-d[1], d[0]] / np.linalg.norm(d)
    if (project(B, away)[0][0] - q[len(q) // 2]) @ nn > 0:
        nn = -nn
    return Y[i], gap * nn


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", dpi=300)
    fig.savefig(OUT / f"{name}.png", dpi=200)
    plt.close(fig)


def plane_view(P):
    """A viewing basis along the normal of the best-fitting plane of the points P, from the side of the TREE view, so
    the zoom keeps the orientation of the whole tree."""
    return facing(np.linalg.svd(P - P.mean(0))[2][2], P[-1] - P[0])


def facing(n, v):
    """Look along n (from the side of the TREE view), turned about n so that the direction v points on the page as
    it does in the TREE view."""
    r, u, f = basis(n if n @ TREE[0] >= 0 else -n, TREE[1])
    a = np.arctan2(*project((r, u, f), v)[0][0][::-1]) - np.arctan2(*project(basis(*TREE), v)[0][0][::-1])
    return r * np.cos(a) + u * np.sin(a), u * np.cos(a) - r * np.sin(a), f


# ---------------------------------------------------------------- 1. bifurcation
def cylinder(ax, B, p0, p1, r, edge, n=90):
    """A see-through cylinder of radius r from p0 to p1 (3D), drawn as the outline of its two end circles."""
    u = (p1 - p0) / np.linalg.norm(p1 - p0)
    e1 = np.cross(u, [0.0, 0.0, 1.0] if abs(u[2]) < 0.9 else [1.0, 0.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    t = np.linspace(0, 2 * np.pi, n)
    ring = r * (np.outer(np.cos(t), e1) + np.outer(np.sin(t), e2))
    q0, _ = project(B, p0 + ring)
    q1, _ = project(B, p1 + ring)
    hull = ConvexHull(np.r_[q0, q1])
    ax.add_patch(Polygon(np.r_[q0, q1][hull.vertices], closed=True, fc=(1, 1, 1, 0.38), ec=edge, lw=0.9, zorder=6))
    for q in (q0, q1):
        ax.plot(q[:, 0], q[:, 1], color=edge, lw=0.7, zorder=6)


def draw_bifurcation(fig, b2, H, sc):
    """The close-up of the LM bifurcation in box b2."""
    (*_, Yl, sl), (*_, Yc, sx) = sc.art["LAD"], sc.art["CX"]
    O = Yl[0]
    theta = lm_angle((Yl, sl), (Yc, sx))
    ul, uc = artery_direction(Yl, sl), artery_direction(Yc, sx)
    Dl = np.median(surface_diameters(sc.V, sc.F, Yl, sl, Yc))
    Dc = np.median(surface_diameters(sc.V, sc.F, Yc, sx, Yl))
    print(f"theta {theta:.1f} deg, D_LAD {Dl:.2f} mm, D_LCx {Dc:.2f} mm, a = ln(D_LCx/D_LAD) {np.log(Dc / Dl):.2f}")

    show = {("LAD", 0): PMD[0], ("CX", 0): PMD[0]}

    B = facing(np.cross(ul, uc), ul + uc)
    c2, _ = project(B, O + 6 * (ul + uc) / 2)
    ax2 = view(fig, b2, H, c2[0], 12.5, bottom=0.01, top=0.01)
    render(ax2, sc, sc.colours(show), B, centre=O, radius=16, lw=0.8)  # ends inside the drawing, no box to cut it

    edge = darken(SERIES[0], 0.55)
    for Y, s, u, D in ((Yl, sl, ul, Dl), (Yc, sx, uc, Dc)):
        pts = np.array([point_at_depth(Y, s, d) for d in DEPTHS])
        m = pts.mean(0)
        a, _ = project(B, np.r_[[m - u * ((m - O) @ u)], [m + u * 8]])
        ax2.plot(a[:, 0], a[:, 1], color=INK, lw=0.9, zorder=5)
        # the diameter as a see-through cylinder of that diameter on the fitted line, over the 5 to 10 mm stretch
        cylinder(ax2, B, m + u * ((pts[0] - m) @ u), m + u * ((pts[-1] - m) @ u), D / 2, edge)
    # theta: an arc at O between the two fitted directions, which lie in the plane of the view
    o = project(B, O)[0][0]
    ang = [np.degrees(np.arctan2(*(project(B, O + u)[0][0] - o)[::-1])) for u in (ul, uc)]
    lo_a, hi_a = sorted(ang)
    if hi_a - lo_a > 180:
        lo_a, hi_a = hi_a, lo_a + 360
    t = np.radians(np.linspace(lo_a, hi_a, 60))
    R = 6.5
    ax2.plot(o[0] + R * np.cos(t), o[1] + R * np.sin(t), color=ANG_COL, lw=1.5, zorder=7)
    tm = t[len(t) // 2]
    ax2.text(o[0] + (R + 3.0) * np.cos(tm), o[1] + (R + 3.0) * np.sin(tm), r"$\theta$",
             ha="center", va="center", color=ANG_COL, fontsize=10, zorder=9)
    ax2.plot(*o, "o", ms=3.6, color=INK, mec="white", mew=0.6, zorder=8)
    label(ax2, B, O, "$O$", dx=-9, dy=5, fontsize=10.5)
    for Y, s, name in ((Yl, sl, "LAD"), (Yc, sx, "LCx")):
        P, off = beside(B, Y, s, 13.5, O + 30 * (ul + uc), 16)  # inside the drawn stretch
        label(ax2, B, P, name, dx=off[0], dy=off[1], color=INK2, fontsize=9)
    lm = np.array([q for P, l in sc.tree for q, x in zip(P, l) if x == "lm"])
    if len(lm):
        far = lm[np.argmax(np.linalg.norm(lm - O, axis=1))]
        P, off = beside(B, np.r_[[far], [O]], np.r_[0, np.linalg.norm(O - far)], 0, O + 30 * (ul + uc), 14)
        label(ax2, B, far, "LM", dx=off[0], dy=off[1], color=INK2, fontsize=9)


# ---------------------------------------------------------------- 2. average curvature
def curvature_colours(sc, strength=0.5, full=80):
    """Per-vertex colour of the nine segments, its hue the segment's (yellow, pink, purple) and its strength the local
    curvature there (curvature_profile, at the nearest artery point): light where the artery runs straight, full
    colour in its bends (the full-th percentile and up). Side branches and the LM grey."""
    pts, kaps = [], []
    for a in ("LAD", "CX", "RCA"):
        pm, md, end, _, Y, s = sc.art[a]
        pos, kap = curvature_profile(Y, s=s)
        means = [segment_mean(pos, kap, lo, hi) for lo, hi in ((0, pm), (pm, md), (md, end + 1))]
        print(f"{NAMES[a]} average curvature (1/mm), proximal, mid, distal:", " ".join(f"{m:.3f}" for m in means))
        pts.append(Y)
        kaps.append(np.interp(s, pos, kap))
    k = np.concatenate(kaps)[cKDTree(np.concatenate(pts)).query(sc.V)[1]]
    w = np.clip(k / np.percentile(np.concatenate(kaps), full), 0, 1)[:, None]
    hue = sc.colours({(a, j): PMD[j] for a in ("LAD", "CX", "RCA") for j in range(3)})
    shaded = 1 - (1 - strength + strength * w) * (1 - hue)
    on = np.array([p is not None for p in sc.vpart])[:, None]
    return np.where(on, shaded, GREY)


def draw_curvature(fig, b, H, sc):
    """The whole tree alone, the nine segments coloured, stronger where the artery bends."""
    tree_panel(fig, b, H, sc, None, None, vcol=curvature_colours(sc), margin=1.0, pad=0.0)  # the full height of b


def figure_models(sc_bif, sc_curv):
    """The two models side by side, each panel headed by its model: the bifurcation close-up on the left, the
    curvature tree (the wider panel) on the right."""
    H = 3.3
    fig = plt.figure(figsize=(W, H))
    row = (0.02, 0.96)  # (y0, h)
    b1, b2 = (0.012, 0.43), (0.46, 0.528)
    head = 0.08  # room at the top of each panel for its name
    for b, name in ((b1, "Bifurcation model"), (b2, "Curvature model")):
        bg = panel_box(fig, (*b, *row), H)
        bg.text(b[0] + b[1] / 2, row[0] + row[1] - head / 2, name, ha="center", va="center", fontsize=10, color=INK)
    inner = (row[0], row[1] - head)
    draw_bifurcation(fig, (*b1, *inner), H, sc_bif)
    draw_curvature(fig, (*b2, *inner), H, sc_curv)
    save(fig, "intro_models")


def sheet(ids):
    """A contact sheet of candidate scans (TREE view, nine segments coloured) to choose SCAN_ID by eye."""
    fig, axs = plt.subplots(1, len(ids), figsize=(2.2 * len(ids), 2.6))
    for ax, sid in zip(np.atleast_1d(axs), ids):
        sc = Scan(sid)
        B = basis(*TREE)
        xy, _ = project(B, sc.V)
        ax.set_axis_off(); ax.set_aspect("equal")
        ax.set_xlim(xy[:, 0].min(), xy[:, 0].max()); ax.set_ylim(xy[:, 1].min(), xy[:, 1].max())
        render(ax, sc, sc.colours({(a, k): PMD[k] for a in ("LAD", "CX", "RCA") for k in range(3)}), B, lw=0.3)
        ax.set_title(sid, fontsize=9)
        print(sid, "rendered", flush=True)
    fig.savefig(OUT / "_sheet.png", dpi=150)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", nargs="*")
    ap.add_argument("--scan", default=SCAN_ID)
    args = ap.parse_args()
    if args.sheet:
        sheet(args.sheet)
    else:
        figure_models(Scan(args.scan), Scan(CURVATURE_SCAN))
