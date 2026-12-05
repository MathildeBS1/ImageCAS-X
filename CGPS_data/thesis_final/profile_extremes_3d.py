"""3D views of two participants at opposite ends of one FPCA component of one segment's curvature profile, with
their profiles (server only: the figure shows single participants).

    python CGPS_data/thesis_final/profile_extremes_3d.py [--rows DIR] [--artery LAD] [--segment all]
                                                         [--component 1] [--smooth 0] [--pick sd|extreme] [--sd 2]
    python CGPS_data/thesis_final/profile_extremes_3d.py --check   # a made-up artery, needs no data

Written 2026-12-04 (user: "a very well 3d figure of the artery with the most of component 1 in the proximal lad and one
with the opposite"; then "do it also for the mid and distal": --segment all, the default, runs one FPCA and one
figure per segment; then "there should be the component underneath in each, so make 3 plots": under each view its
own panel with that participant's curve, and --component all, the default, one figure per component 1-3). No outcome
is read.

Curves: the raw profiles that fpca_options.py saved (--rows, profiles.csv and boundaries.csv), cut to the segment and
put on the grid exactly as fpca_options.curves does for a segment (ends aligned, the --smooth Gaussian SD in mm, each
curve minus its own mean, segments under 10 mm or five points left out); FPCA by curvature_covariates.fpca (sign:
positive at t = 0; scores per SD).

Participants: --pick sd (default) takes the participant whose score is closest to +--sd and the one closest to -SD;
--pick extreme the highest and the lowest score. The default avoids the extremes, which are the curves most likely
to hold a tracing error, so the two views show the component rather than an outlier. The ids and scores are printed
to the terminal only; the figure and file names hold no id.

Each view (2026-12-04, user: "do they render like the figure made from image cas in figure 1.1"): the renderer and
the view of Figure 1.1 (intro_question_figures.render and TREE, 40 degrees left anterior oblique, head up, the whole
tree drawn, the centerline over its own lumen; --frame segment (default; 2026-12-04, user: "zoom in on the segment
I am doing fpca on") fills the view with that segment, --frame artery with the artery, --frame tree shows the whole
tree as Figure 1.1), so the views match the Introduction and face the same way
in both participants. --renderer pyvista renders with PyVista off screen instead (camera along the artery's smallest
principal axis); untested, as off-screen OpenGL hangs on the Mac where --check runs. In both: the CoronaryExplorer lumen surface (tracer_io.tracer_lumen), each vertex
coloured by the nearest centerline point: the chosen artery's proximal, mid and distal segments in the thesis colours
(yellow, pink, purple; split_trunks.split boundaries, as the cohort), every other branch light grey. --colour curvature
colours the chosen segment by its curvature profile instead (a light-to-dark map of the segment's colour, shared by
both views) and the rest of the artery grey. The camera looks along the smallest principal axis of the artery's
centerline, so the artery lies in the image plane, with its ostium at the top.

Figure profile_extremes_<artery>_<segment>_pc<k> (.pdf, .png) in --rows/profile_extremes, nine by default (three
segments x three components): the two views side by side and, under each, that participant's curve of the segment on
the grid (degrees/mm against t, minus its own mean), the cohort mean, the component's shape as the two modes
mean +- 2 sqrt(lambda_k) phi_k (dotted +, dashed -), and the part of the curve the component accounts for, mean +
xi_k phi_k (2026-12-04, user: "add the shape it represents ... I want to include what it came from"). Each panel also
gives the participant's average curvature, the mean of the 50 grid values that was taken out before the FPCA, with
the cohort mean of these averages (2026-12-04, user: "add their average curvature to the plot"), and its score with
the share of its shape that is the component, xi_k^2 / ||x - mu||^2 of the curve minus its own mean (as
curvature_covariates.shares; 2026-12-04, user: "how much of that shape the artery contains"). Single participants: check with the data rules before copying it off the server.

--groups obstructive|any (2026-12-05, user: "overstatement promotes understanding: take one in the high group from the
low from the sick"): an exaggerated illustration of the shape-score result of baseline_plaque_geometry.py (part 3).
The profiles, groups and FPCA are those of that script: its saved rows (--rows, default
<OUT_DIR>/baseline_plaque_geometry), the participants of the segment's comparison (plaque-free against plaque in the
segment, obstructive or any grade, baseline_plaque_geometry.groups and group_of), and one FPCA over both groups. The
group with plaque leans to one side of the component (the sign of its mean score minus the plaque-free mean); the
figure shows the participant with plaque whose score is closest to that side's --sd, and the plaque-free participant
closest to the opposite side. It shows the direction of the difference at its most visible, not a typical pair: the
two groups overlap, and the mean shift is printed to the terminal. Files profile_groups_<artery>_<segment>_pc<k>
(_any for any plaque). With --groups only component 1 is drawn, for every segment of every artery whose shape-score
test (baseline_plaque_geometry.score_test, first component, q = 1, same participants) has p below --alpha (0.05);
the p of every segment is printed (2026-12-05, user: "it should just be the first component ... in all segments where
the significance level is below 0.05"). --artery and --segment then only narrow the search.

--groups ... --quantiles --artery A --segment S [--portion a b] (2026-12-05, user: "find the shape of the first component
only on the first half of the distal rca and give me 3 of the obstructive that are in the top quarter, middle and
bottom ... and do the same for healthy, also have the score below as usual"): one FPCA (component 1) of the segment's
curves cut to the fraction a..b of its arc length (--portion 0 0.5: the first half), over the participants of the
segment's comparison (as --groups). In each group the participants whose scores are closest to the group's 87.5th,
50th and 12.5th percentiles (the middle of the top quarter, the median, the middle of the bottom quarter). Figure
profile_quantiles_<artery>_<segment>_<a>-<b>_pc1[_any]: six views, a column of three on top of each other per group
(plaque left, plaque-free right), and under each column that group's curve plot, with that group's three curves (minus their own means) in light,
middle and dark shades of the segment colour, matching the view titles, over the cohort mean and mean +- 2 sqrt(lambda)
phi (2026-12-05, user: "6 arteries and 2 plots"); the first-score test p of the cut curves (score_test, q = 1) and
the group mean scores in the title. The views show the whole segment in its colour; the curve is the cut part only.
Examples (after baseline_plaque_geometry.py has saved its rows):
    the first half of the dRCA:  --groups obstructive --quantiles --artery RCA --segment distal --portion 0 0.5
    the first third of the mLAD: --groups obstructive --quantiles --artery LAD --segment mid --portion 0 0.3333
(--groups any for any plaque; the interval scan's fraction column gives --portion).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # the shared modules in CGPS_data/
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))
import cohort_tables as ct  # noqa: E402
import curvature_covariates as cc  # noqa: E402
import fpca_options as fo  # noqa: E402
from figure_colours import INK, INK2, MUTED, SERIES  # noqa: E402

PARTS = {"proximal": 0, "mid": 1, "distal": 2}
OTHER = cc.tint(MUTED, 0.55)  # every branch that is not the chosen artery
WINDOW = (1400, 1400)  # render size in pixels
MARGIN = 8.0  # mm around the framed segment or artery in the view


# ---------------------------------------------------------------- curves and choice (pure)

def segment_grids(profiles, part, sd, portion=(0.0, 1.0), min_length=cc.MIN_LENGTH):
    """(ids, grid matrix, raw curves) of one segment, cut and gridded exactly as fpca_options.curves; portion keeps
    the fraction a..b of the segment's arc length (default the whole segment); a cut curve shorter than min_length mm
    (default 10, as fpca_options.usable) or with fewer than five points is left out."""
    ids, rows = [], []
    for pos, kappa, pm, md, pid in profiles:
        k = fo.smooth(pos, kappa, sd)
        lo, hi = ((-np.inf, pm), (pm, md), (md, np.inf))[part]
        m = (pos >= lo) & (pos < hi)
        if portion != (0.0, 1.0) and m.any():
            p0, p1 = pos[m][0], pos[m][-1]
            m &= (pos >= p0 + portion[0] * (p1 - p0)) & (pos <= p0 + portion[1] * (p1 - p0))
        if m.sum() < cc.MIN_POINTS or pos[m][-1] - pos[m][0] < min_length:
            continue
        rows.append(fo.to_grid(pos[m], k[m], (pos[m][0], pos[m][-1]), (0.0, 1.0)))
        ids.append(pid)
    return ids, np.array(rows).reshape(-1, cc.GRID_N)


def choose(z, pick="sd", sd=2.0):
    """Row indices (high, low) of the score vector z."""
    if pick == "extreme":
        return int(np.argmax(z)), int(np.argmin(z))
    return int(np.argmin(np.abs(z - sd))), int(np.argmin(np.abs(z + sd)))


def choose_groups(z, y, sd=2.0):
    """Row indices (high, low) for --groups: the participant with plaque (y = 1) closest to the side its group leans
    to (+-sd), the plaque-free one (y = 0) closest to the other side; and whether the plaque group leans low."""
    z, y = np.asarray(z, float), np.asarray(y, float)
    low = z[y == 1].mean() < z[y == 0].mean()
    sick, healthy = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    s = sick[np.argmin(np.abs(z[sick] - (-sd if low else sd)))]
    h = healthy[np.argmin(np.abs(z[healthy] - (sd if low else -sd)))]
    return (h, s, True) if low else (s, h, False)


QUANTS = (0.875, 0.5, 0.125)  # the middle of the top quarter, the median, the middle of the bottom quarter
QUANT_NAMES = ("top quarter", "median", "bottom quarter")


def choose_quantiles(z, qs=QUANTS):
    """Row indices of the scores closest to the quantiles qs of z, all different."""
    z = np.asarray(z, float)
    out = []
    for q in qs:
        order = np.argsort(np.abs(z - np.quantile(z, q)))
        out.append(int(next(i for i in order if i not in out)))
    return out


# ---------------------------------------------------------------- geometry and colours

def segment_of(s, pm, md):
    """0, 1, 2 (proximal, mid, distal) for each arc length s of the artery."""
    return np.digitize(s, (pm, md))


def vertex_colours(verts, Y, s, pm, md, others, part=None, kappa=None, cmap=None, norm=None):
    """RGB per lumen vertex from its nearest centerline point: the artery's segment colour, or (part, kappa given) the
    curvature colour inside that segment and grey elsewhere on the artery; OTHER for the nearest point of any other
    branch."""
    from scipy.spatial import cKDTree

    d_art, j = cKDTree(Y).query(verts)
    d_oth = cKDTree(others).query(verts)[0] if len(others) else np.full(len(verts), np.inf)
    seg = segment_of(s[j], pm, md)
    rgb = np.tile(OTHER, (len(verts), 1))
    on = d_art <= d_oth + 1e-6
    if kappa is None:
        for p in range(3):
            rgb[on & (seg == p)] = cc.darken(SERIES[p], 0.05)
    else:
        k = np.interp(s[j], *kappa)
        inside = on & (seg == part)
        rgb[on & ~inside] = cc.tint(MUTED, 0.3)
        rgb[inside] = np.asarray(cmap(norm(k[inside])))[:, :3]
    return rgb


def camera(Y):
    """(position, focal point, view up) looking along the smallest principal axis of Y, ostium at the top."""
    c = Y.mean(axis=0)
    _, _, W = np.linalg.svd(Y - c, full_matrices=False)
    normal = W[2]
    up = Y[0] - Y[-1]
    up = up - (up @ normal) * normal
    up /= np.linalg.norm(up) or 1.0
    size = np.ptp(Y, axis=0).max()
    return tuple(c + normal * 4.0 * size), tuple(c), tuple(up)


def render(geo, out, part=None, kappa=None, cmap=None, norm=None):
    """One off-screen view of a participant's lumen, coloured as vertex_colours, saved as PNG with a white
    background."""
    import pyvista as pv

    pv.OFF_SCREEN = True
    faces = np.hstack([np.full((len(geo["tris"]), 1), 3), geo["tris"]]).ravel()
    mesh = pv.PolyData(np.asarray(geo["verts"], float), faces).compute_normals(auto_orient_normals=True)
    mesh["rgb"] = vertex_colours(mesh.points, geo["Y"], geo["s"], geo["pm"], geo["md"], geo["others"], part, kappa,
                                 cmap, norm)
    pl = pv.Plotter(off_screen=True, window_size=WINDOW, lighting="three lights")
    pl.set_background("white")
    pl.add_mesh(mesh, scalars="rgb", rgb=True, smooth_shading=True, specular=0.25, specular_power=20,
                ambient=0.15, diffuse=0.8)
    pl.camera_position = camera(geo["Y"])
    pl.camera.parallel_projection = True
    pl.reset_camera(bounds=pv.PolyData(geo["Y"]).bounds)
    pl.camera.zoom(1.05)
    pl.enable_anti_aliasing("ssaa")
    pl.screenshot(str(out))
    pl.close()
    return out


INTRO = Path(__file__).resolve().parents[2] / "Thesis_coronary" / "content" / "introduction" / "figures"


def scan_like(geo):
    """The geometry in the form intro_question_figures.render draws (its Scan): tree, V, F, outward face normals
    (pointing away from the nearest centerline point, whatever the mesh's own orientation) and face centroids."""
    from types import SimpleNamespace
    from scipy.spatial import cKDTree

    V, F = np.asarray(geo["verts"], float), np.asarray(geo["tris"], int)
    T = V[F]
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
    c = T.mean(axis=1)
    cl = np.concatenate([P for P, _ in geo["tree"]])
    out = np.einsum("ij,ij->i", c - cl[cKDTree(cl).query(c)[1]], n)
    return SimpleNamespace(tree=geo["tree"], V=V, F=F, normal=n * np.where(out < 0, -1.0, 1.0)[:, None], centroid=c)


def render_mpl(geo, out, part=None, kappa=None, cmap=None, norm=None, frame="segment", zoom=0):
    """The view of Figure 1.1 (fig:intro-design): the renderer of intro_question_figures (faces towards the viewer,
    key light from the upper left with a specular highlight, painted back to front, the centerline over its own
    lumen) and its view TREE, 40 degrees left anterior oblique with the head up. frame 'segment': segment zoom
    (0, 1, 2) of the chosen artery plus MARGIN mm fills the view, the rest of the tree around it as context;
    'artery': the whole chosen artery; 'tree': the whole tree."""
    import matplotlib.pyplot as plt

    sys.path.insert(0, str(INTRO))
    import intro_question_figures as iq

    sc = scan_like(geo)
    vcol = vertex_colours(sc.V, geo["Y"], geo["s"], geo["pm"], geo["md"], geo["others"], part, kappa, cmap, norm)
    B = iq.basis(*iq.TREE)
    fig = plt.figure(figsize=(WINDOW[0] / 200, WINDOW[1] / 200), dpi=200)
    ax = fig.add_axes((0, 0, 1, 1))
    iq.render(ax, sc, vcol, B, lw=0.4)
    target = {"tree": sc.V, "artery": geo["Y"],
              "segment": geo["Y"][segment_of(geo["s"], geo["pm"], geo["md"]) == zoom]}[frame]
    xy, _ = iq.project(B, target)
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    half, mid = 0.5 * (hi - lo).max() + (0.0 if frame == "tree" else MARGIN), (lo + hi) / 2
    ax.set_xlim(mid[0] - half, mid[0] + half)
    ax.set_ylim(mid[1] - half, mid[1] + half)
    ax.set_aspect("equal")
    ax.set_axis_off()
    fig.savefig(out, facecolor="white")
    plt.close(fig)
    return out


def geometry(pid, artery):
    """Lumen surface, the artery's centerline with arc length and boundaries, and the other branches' points."""
    import tracer_io
    from daughter_ratio import surface
    from split_trunks import graph, split

    tree = tracer_io.tracer_tree(pid)
    pm, md, _, _, Y, s = split(*graph(tree), roots=tracer_io.tracer_ostia(pid))[artery]
    verts, tris = surface(tracer_io.tracer_lumen(pid))
    Yr = np.round(Y, 2)
    others = np.concatenate([P for P, _ in tree])
    others = others[~(np.round(others, 2)[:, None, :] == Yr[None, :, :]).all(axis=2).any(axis=1)]
    return {"verts": verts, "tris": tris, "Y": np.asarray(Y, float), "s": np.asarray(s, float), "pm": pm, "md": md,
            "others": others, "tree": tree}


# ---------------------------------------------------------------- figure

def figure(views, curves, zs, fit, comp, labels, part, artery_label, folder, stem, cbar=None, avg=np.nan):
    """views: two PNG paths; curves: two grid curves (own mean included); zs: their scores (per SD) on the component;
    fit: (mu, V, lam) of the FPCA; avg: the cohort mean of the curves' own means."""
    import matplotlib.pyplot as plt
    from matplotlib.image import imread

    cc.setup_mpl()
    mu, V, lam = fit
    t = np.linspace(0, 1, cc.GRID_N)
    seg = SERIES[part]
    fig = plt.figure(figsize=(6.3, 6.0))
    gs = fig.add_gridspec(2, 2, height_ratios=(3.2, 1.6), hspace=0.3, wspace=0.08, bottom=0.17)
    for c, (png, lab) in enumerate(zip(views, labels)):
        ax = fig.add_subplot(gs[0, c])
        img = imread(png)
        rows, cols = np.where((img[..., :3] < 0.995).any(axis=2))
        if len(rows):
            pad = 20
            img = img[max(rows.min() - pad, 0):rows.max() + pad, max(cols.min() - pad, 0):cols.max() + pad]
        ax.imshow(img)
        ax.set_axis_off()
        ax.set_title(lab, fontsize=9, color=INK)
    step = np.sqrt(lam[comp]) * V[comp]  # one SD of the component, in degrees/mm
    k = comp + 1
    axes = [fig.add_subplot(gs[1, 0])]
    axes.append(fig.add_subplot(gs[1, 1], sharey=axes[0]))
    for c, (ax, x, z) in enumerate(zip(axes, curves, zs)):
        ax.plot(t, mu + 2 * step, color=INK2, lw=0.8, ls=(0, (1, 1.5)), label=rf"mean $+ 2\sqrt{{\lambda_{k}}}\,\phi_{k}$")
        ax.plot(t, mu - 2 * step, color=INK2, lw=0.8, ls=(0, (4, 2)), label=rf"mean $- 2\sqrt{{\lambda_{k}}}\,\phi_{k}$")
        ax.plot(t, mu, color=INK2, lw=0.9, label="cohort mean")
        ax.plot(t, mu + z * step, color=cc.darken(seg, 0.45), lw=1.0, ls=(0, (5, 1.5)),
                label=rf"mean $+$ its component {k}")
        ax.plot(t, x - x.mean(), color=cc.darken(seg, 0.15), lw=1.4, label="this participant")
        d = x - x.mean() - mu
        share = 100 * (d @ V[comp]) ** 2 / max(d @ d, 1e-300)
        ax.set_title(f"score ${z:+.1f}$ SD, {share:.0f}% of its shape\n"
                     f"average curvature {x.mean():.1f} degrees/mm (cohort {avg:.1f})", fontsize=7, color=INK2,
                     loc="left")
        cc.style(ax)
        ax.set_xlabel(f"Position along the {PART_LABEL[part]} {artery_label}, $t$", fontsize=8, color=INK2)
        if c == 0:
            ax.set_ylabel("Curvature minus own mean\n(degrees/mm)", fontsize=8, color=INK2)
        else:
            ax.tick_params(labelleft=False)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, fontsize=6.5, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 0.0))
    if cbar is not None:
        cmap, norm = cbar
        cax = fig.add_axes((0.495, 0.56, 0.012, 0.22))
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="vertical")
        cb.set_label("Curvature\n(degrees/mm)", fontsize=7, color=INK2)
        cb.ax.tick_params(labelsize=6.5, colors=INK2, width=0.5)
        cb.outline.set_linewidth(0.4)
    files = cc.save(fig, folder, stem)
    plt.close(fig)
    return files


PART_LABEL = {v: k for k, v in PARTS.items()}


def quantile_colours(part):
    """Three shades of the segment's colour, light to dark: top quarter, median, bottom quarter."""
    return [cc.tint(SERIES[part], 0.35), SERIES[part], cc.darken(SERIES[part], 0.5)]


def curves_panel(ax, xs, zs, mu, step, cols):
    """Three participants' curves (each minus its own mean) over the cohort mean and mean +- 2 sqrt(lambda) phi."""
    t = np.linspace(0, 1, len(mu))
    ax.plot(t, mu + 2 * step, color=INK2, lw=0.8, ls=(0, (1, 1.5)), label=r"mean $+ 2\sqrt{\lambda_1}\,\phi_1$")
    ax.plot(t, mu - 2 * step, color=INK2, lw=0.8, ls=(0, (4, 2)), label=r"mean $- 2\sqrt{\lambda_1}\,\phi_1$")
    ax.plot(t, mu, color=INK2, lw=0.9, label="cohort mean")
    for x, z, c, q in zip(xs, zs, cols, QUANT_NAMES):
        ax.plot(t, x - x.mean(), color=c, lw=1.5, label=q)  # the score is in the view's title
    cc.style(ax)
    ax.tick_params(labelsize=6.5)


def figure_quantiles(views, curves, zs, fit, groups_lab, part, artery_label, portion, head, folder, stem):
    """Six views (a row of three per group, the plaque group first) and two curve plots, one per group, each with the
    group's three curves in the shades of its views' titles (user, 2026-12-05: "6 arteries and 2 plots")."""
    import matplotlib.pyplot as plt
    import textwrap
    from matplotlib.image import imread

    cc.setup_mpl()
    mu, V, lam = fit
    step = np.sqrt(lam[0]) * V[0]
    cols = quantile_colours(part)
    fig = plt.figure(figsize=(7.2, 11.0))
    gs = fig.add_gridspec(4, 2, height_ratios=(2.0, 2.0, 2.0, 1.9), hspace=0.32, wspace=0.18, bottom=0.08, top=0.93)
    for g in range(2):  # one column per group, its three views on top of each other
        for c in range(3):
            i = 3 * g + c
            ax = fig.add_subplot(gs[c, g])
            img = imread(views[i])
            rows, cs = np.where((img[..., :3] < 0.995).any(axis=2))
            if len(rows):
                img = img[max(rows.min() - 20, 0):rows.max() + 20, max(cs.min() - 20, 0):cs.max() + 20]
            ax.imshow(img)
            ax.set_axis_off()
            ax.set_title((f"{groups_lab[g]}\n" if c == 0 else "\n") + f"{QUANT_NAMES[c]}, score ${zs[i]:+.1f}$ SD",
                         fontsize=7.5, color=cc.darken(cols[c], 0.2), loc="left")
    first = None
    for g in range(2):  # the two curve plots side by side, each under its group's column
        ax = fig.add_subplot(gs[3, g], sharey=first)
        first = first or ax
        curves_panel(ax, curves[3 * g:3 * g + 3], zs[3 * g:3 * g + 3], mu, step, cols)
        ax.set_xlabel(f"$t$ along the {portion} of the {PART_LABEL[part]} {artery_label}", fontsize=7, color=INK2)
        if g == 0:
            ax.set_ylabel("Curvature minus\nown mean (degrees/mm)", fontsize=7, color=INK2)
        else:
            ax.tick_params(labelleft=False)
        ax.set_title(groups_lab[g], fontsize=8, color=INK, loc="left")
    h, lab = ax.get_legend_handles_labels()
    fig.legend(h, lab[:3] + list(QUANT_NAMES), fontsize=6.5, frameon=False, ncol=3, loc="lower center",
               bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("\n".join(textwrap.wrap(head, 120)), fontsize=8, color=INK2, x=0.02, ha="left")
    files = cc.save(fig, folder, stem)
    plt.close(fig)
    return files


def run_quantiles(P, geo_of, args, folder, group_of, D):
    """--quantiles: component 1 of the segment's curves cut to --portion; three participants per group at the
    quantiles QUANTS of their group's scores."""
    import baseline_plaque_geometry as bpg

    part = PARTS[args.segment]
    name = ct.NAMES[args.artery][part]
    a, b = args.portion
    ids, X = segment_grids(P, part, args.smooth, (a, b))
    y = np.array([group_of(pid, name) for pid in ids], float)
    keep = ~np.isnan(y)
    ids, X, y = [i for i, k in zip(ids, keep) if k], X[keep], y[keep]
    mu, V, lam, fve, Z = cc.fpca(X, 1)
    z = Z[:, 0]
    p = bpg.score_test(X, y, D.loc[ids], k=1)["p"]
    picks = []
    for gv in (1, 0):
        rows = np.flatnonzero(y == gv)
        picks += [rows[i] for i in choose_quantiles(z[rows])]
    seg_lab = cc.SEG_SHORT[name]
    portion = "first half" if (a, b) == (0.0, 0.5) else f"part {a:g}-{b:g}"
    groups_lab = (f"{args.word[0].upper() + args.word[1:]} in the {seg_lab}", "Plaque-free")
    head = (f"Component 1 of the {portion} of the {seg_lab} (FVE {100 * fve[0]:.0f}%). Mean score: plaque-free "
            f"{z[y == 0].mean():+.2f}, {args.word} {z[y == 1].mean():+.2f} SD (n {int((y == 0).sum())} / "
            f"{int((y == 1).sum())}); first-score test p = {p:.3g}.")
    print(head)
    for r, q in zip(picks, QUANT_NAMES * 2):
        print(f"{'plaque' if y[r] else 'plaque-free'} {q}: id {ids[r]}, score {z[r]:+.2f} SD")
    folder.mkdir(parents=True, exist_ok=True)
    stem = (f"profile_quantiles_{ct.ARTERY_LABEL[args.artery]}_{args.segment}_{a:g}-{b:g}_pc1"
            + ("_any" if args.word == "plaque" else ""))
    draw = render if getattr(args, "renderer", "matplotlib") == "pyvista" else render_mpl
    extra = {} if draw is render else {"frame": getattr(args, "frame", "segment"), "zoom": part}
    views = [draw(geo_of(ids[r]), folder / f"{stem}_{i}.png", **extra) for i, r in enumerate(picks)]
    return figure_quantiles(views, [X[r] for r in picks], [z[r] for r in picks], (mu, V, lam), groups_lab, part,
                            ct.ARTERY_LABEL[args.artery], portion, head, folder, stem)


def curvature_map(part):
    """Light-to-dark map of the segment's colour (curvature views)."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("seg", [cc.tint(SERIES[part], 0.85), SERIES[part],
                                                     cc.darken(SERIES[part], 0.6)])


def run(P, geo_of, args, folder):
    """P: [(pos, kappa, pm, md, id), ...] of the artery; geo_of(pid) -> geometry dict."""
    from matplotlib.colors import Normalize

    part, comp = PARTS[args.segment], int(args.component) - 1
    ids, X = segment_grids(P, part, args.smooth)
    groups = getattr(args, "group_of", None)
    if groups is not None:  # --groups: only the participants of the segment's comparison
        y = np.array([groups(pid, ct.NAMES[args.artery][part]) for pid in ids], float)
        keep = ~np.isnan(y)
        ids, X, y = [i for i, k in zip(ids, keep) if k], X[keep], y[keep]
    mu, V, lam, fve, Z = cc.fpca(X, max(cc.K, comp + 1))
    if groups is None:
        hi, lo = choose(Z[:, comp], args.pick, args.sd)
        picks = [(ids[hi], Z[hi, comp]), (ids[lo], Z[lo, comp])]
        labels = [f"Component {comp + 1} score ${z:+.1f}$ SD" for _, z in picks]
    else:
        hi, lo, sick_low = choose_groups(Z[:, comp], y, args.sd)
        picks = [(ids[hi], Z[hi, comp]), (ids[lo], Z[lo, comp])]
        names = ("plaque-free", f"{args.word} in the {cc.SEG_SHORT[ct.NAMES[args.artery][part]]}")
        names = (names[0], names[1]) if sick_low else (names[1], names[0])
        labels = [f"{nm[0].upper() + nm[1:]}, score ${z:+.1f}$ SD" for nm, (_, z) in zip(names, picks)]
        print(f"group mean scores: plaque-free {Z[y == 0, comp].mean():+.2f}, {args.word} {Z[y == 1, comp].mean():+.2f} "
              f"(n {int((y == 0).sum())} / {int((y == 1).sum())})")
    for name, (pid, z) in zip(("high", "low"), picks):
        print(f"{name}: id {pid}, component {comp + 1} score {z:+.2f} SD")
    geos = [geo_of(pid) for pid, _ in picks]
    kappas, cbar = [None, None], None
    if args.colour == "curvature":
        prof = {p[4]: p for p in P}
        for i, (pid, _) in enumerate(picks):
            pos, kappa = prof[pid][0], fo.smooth(prof[pid][0], prof[pid][1], args.smooth)
            kappas[i] = (pos, np.degrees(kappa))
        inside = np.concatenate([k for g, (pos, k) in zip(geos, kappas)
                                 for k in [k[segment_of(pos, g["pm"], g["md"]) == part]]])
        cbar = (curvature_map(part), Normalize(*np.percentile(inside, (2, 98))))
    folder.mkdir(parents=True, exist_ok=True)
    stem = f"profile_extremes_{ct.ARTERY_LABEL[args.artery]}_{args.segment}_pc{comp + 1}"
    if groups is not None:
        stem = f"profile_groups_{ct.ARTERY_LABEL[args.artery]}_{args.segment}_pc{comp + 1}" + \
            ("_any" if args.word == "plaque" else "")
    draw = render if getattr(args, "renderer", "matplotlib") == "pyvista" else render_mpl
    extra = {} if draw is render else {"frame": getattr(args, "frame", "segment"), "zoom": part}
    views = [draw(g, folder / f"{stem}_{n}.png", part if cbar else None, k, *(cbar or (None, None)), **extra)
             for g, k, n in zip(geos, kappas, ("high", "low"))]
    curves = [X[hi], X[lo]]
    return figure(views, curves, [Z[hi, comp], Z[lo, comp]], (mu, V, lam), comp, labels, part, ct.ARTERY_LABEL[args.artery], folder, stem, cbar,
                  float(X.mean()))


# ---------------------------------------------------------------- check

def made_up(seed, bend):
    """A made-up LAD (0.5 mm steps) with a bend of the given sharpness near its start, its lumen tube, two side
    branches, and its profile row."""
    import pyvista as pv
    from curvature_feature import curvature_profile

    rng = np.random.default_rng(seed)
    s = np.arange(0, 120, 0.5)
    turn = np.radians(70) / (1 + np.exp(-(s - 12) / bend)) + 0.004 * s + 0.002 * rng.normal(size=len(s)).cumsum()
    Y = np.c_[np.cumsum(np.cos(turn)) * 0.5, np.cumsum(np.sin(turn)) * 0.5, 0.08 * s]
    line = pv.Spline(Y, len(Y))
    line["r"] = np.linspace(1.8, 0.8, line.n_points)
    parts = [line.tube(scalars="r", absolute=True, n_sides=40)]
    branches = []
    for at, ang in ((30, 0.9), (60, -1.0)):
        i = int(at / 0.5)
        d = np.r_[np.cos(turn[i] + ang), np.sin(turn[i] + ang), 0.1]
        B = Y[i] + np.outer(np.arange(0, 25, 0.5), d)
        branches.append(B)
        parts.append(pv.Spline(B, len(B)).tube(radius=0.7, n_sides=24))
    mesh = parts[0].merge(parts[1:]).triangulate()
    faces = mesh.faces.reshape(-1, 4)[:, 1:]
    pm, md = 35.0, 75.0
    pos, kappa = curvature_profile(Y, s=s)
    geo = {"verts": mesh.points, "tris": faces, "Y": Y, "s": s, "pm": pm, "md": md, "others": np.concatenate(branches),
           "tree": [(Y, ["lad"] * len(Y))] + [(B, ["d1"] * len(B)) for B in branches]}
    return geo, (pos, kappa, pm, md, str(seed))


def check(renderer="matplotlib"):
    import tempfile
    assert choose(np.array([0.1, 2.1, -1.9, 3.5, -4.0])) == (1, 2)
    assert choose(np.array([0.1, 2.1, -1.9, 3.5, -4.0]), "extreme") == (3, 4)
    zg, yg = np.array([2.1, 1.0, -0.5, -2.2, -1.9, 2.0]), np.array([0, 0, 1, 1, 1, 1])
    assert choose_groups(zg, yg) == (0, 4, True) or choose_groups(zg, yg) == (0, 3, True)
    hi_, lo_, low_ = choose_groups(-zg, yg)
    assert not low_ and yg[hi_] == 1 and yg[lo_] == 0, "plaque group leaning high: the sick one is shown high"
    s = np.array([0.0, 10.0, 20.0, 30.0])
    assert list(segment_of(s, 10.0, 25.0)) == [0, 1, 1, 2]
    Y = np.c_[np.arange(10.0), np.zeros(10), np.zeros(10)]
    rgb = vertex_colours(np.array([[0.0, 1, 0], [9.0, 1, 0], [5.0, 5, 0]]), Y, np.arange(10.0), 3.0, 6.0,
                         np.array([[5.0, 4.0, 0.0]]))
    assert np.allclose(rgb[0], cc.darken(SERIES[0], 0.05)) and np.allclose(rgb[1], cc.darken(SERIES[2], 0.05))
    assert np.allclose(rgb[2], OTHER), "nearest to another branch: grey"
    Yc = np.c_[np.zeros(5), -np.arange(5.0), 0.1 * np.arange(5.0) ** 2]
    position, focal, up = map(np.asarray, camera(Yc))
    view = (focal - position) / np.linalg.norm(focal - position)
    assert abs(view[0]) > 0.99, "looks along the normal of the plane the artery lies in"
    assert abs(up @ view) < 1e-9 and up @ (Yc[0] - Yc[-1]) > 0, "ostium at the top"

    made = {}
    rng = np.random.default_rng(3)
    for i in range(40):
        geo, row = made_up(i, rng.uniform(1.0, 8.0))
        made[row[4]] = (geo, row)
    P = [row for _, row in made.values()]
    ids, X = segment_grids(P, 0, 0.0)
    Xf, _ = fo.curves([p[:4] for p in P], 0, "ends", 0.0)
    assert np.allclose(X, Xf), "same curves as fpca_options"
    rest = [a for a in sys.argv[1:] if not a.startswith("--") and a not in ("pyvista", "matplotlib")]
    out = Path(rest[0]) if rest else Path(tempfile.mkdtemp())
    files = []
    for colour, segs, comps in (("segment", tuple(PARTS), ("1",)), ("segment", ("proximal",), ("2", "3")),
                                ("curvature", ("proximal",), ("1",))):
        for seg, k in [(a, b) for a in segs for b in comps]:
            args = argparse.Namespace(segment=seg, component=k, smooth=0.0, pick="sd", sd=2.0, colour=colour,
                                      artery="LAD", renderer=renderer, frame="segment")
            files += run(P, lambda pid: made[pid][0], args, out / colour)
    flag = {pid: float(i % 3 == 0) for i, pid in enumerate(made)}  # a made-up group split
    args = argparse.Namespace(segment="proximal", component="1", smooth=0.0, pick="sd", sd=2.0, colour="segment",
                              artery="LAD", renderer=renderer, frame="segment", word="obstructive",
                              group_of=lambda pid, s: flag[pid])
    files += run(P, lambda pid: made[pid][0], args, out / "groups")
    assert any("profile_groups_LAD_proximal_pc1" in f.name for f in files)
    assert choose_quantiles(np.arange(9.0)) == [7, 4, 1]
    ids_h, Xh = segment_grids(P, 0, 0.0, (0.0, 0.5))
    assert len(ids_h) and Xh.shape[1] == cc.GRID_N
    rng = np.random.default_rng(5)
    Dm = pd.DataFrame({"age": rng.normal(57, 9, len(made)), "sbp": rng.normal(135, 18, len(made)),
                       "tc": rng.normal(5.6, 1, len(made)), "hdl": rng.normal(1.6, 0.4, len(made)),
                       "male": rng.integers(0, 2, len(made)).astype(float), "smoking": rng.integers(0, 2, len(made)).astype(float)},
                      index=list(made))
    args = argparse.Namespace(segment="proximal", artery="LAD", smooth=0.0, portion=(0.0, 0.5), word="obstructive",
                              renderer=renderer, frame="segment")
    files += run_quantiles(P, lambda pid: made[pid][0], args, out / "quantiles", lambda pid, s: flag[pid], Dm)
    assert any("profile_quantiles_LAD_proximal_0-0.5_pc1" in f.name for f in files)
    assert all(f.stat().st_size > 0 for f in files)
    print(f"profile_extremes_3d: all checks passed ({out})")


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="made-up arteries; optional output folder after it")
    ap.add_argument("--rows", default=None, help="the fpca_options folder (profiles.csv, boundaries.csv); figures here")
    ap.add_argument("--artery", default=None, choices=("all",) + tuple(ct.ARTERIES),
                    help="default LAD; with --groups default all")
    ap.add_argument("--segment", default="all", choices=("all",) + tuple(PARTS),
                    help="all (default): one FPCA and one figure for each of the three segments")
    ap.add_argument("--component", default="all", choices=("all", "1", "2", "3"),
                    help="all (default): one figure for each of components 1-3")
    ap.add_argument("--smooth", type=float, default=0.0, choices=fo.SMOOTH, help="Gaussian SD in mm, as fpca_options")
    ap.add_argument("--pick", default="sd", choices=("sd", "extreme"))
    ap.add_argument("--sd", type=float, default=2.0, help="--pick sd: the scores closest to +SD and -SD")
    ap.add_argument("--colour", default="segment", choices=("segment", "curvature"))
    ap.add_argument("--frame", default="segment", choices=("segment", "artery", "tree"),
                    help="the view frames the segment of the FPCA (default), the artery, or the whole tree")
    ap.add_argument("--groups", default=None, choices=("obstructive", "any"),
                    help="exaggerated group pair from baseline_plaque_geometry (its rows in --rows)")
    ap.add_argument("--alpha", type=float, default=0.05, help="--groups: draw the segments with score-test p below it")
    ap.add_argument("--quantiles", action="store_true",
                    help="with --groups, --artery and --segment: three participants per group at score quantiles")
    ap.add_argument("--portion", type=float, nargs=2, default=(0.0, 1.0), metavar=("A", "B"),
                    help="--quantiles: the fraction A..B of the segment's arc length (0 0.5: the first half)")
    ap.add_argument("--renderer", default="matplotlib", choices=("matplotlib", "pyvista"),
                    help="matplotlib: the renderer and view of Figure 1.1 (default); pyvista: off-screen OpenGL")
    args, _ = ap.parse_known_args()
    if args.check:
        check(args.renderer if "--renderer" in sys.argv else "matplotlib")
        return
    from cgps_stats import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / ("baseline_plaque_geometry" if args.groups else "fpca_options"))
    prof = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
    meta = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    by_art = fo.by_artery(prof, meta)
    files = []
    cache = {}

    def geo_of_artery(artery):
        def geo_of(pid):  # a participant can be picked for several components
            if (pid, artery) not in cache:
                cache[(pid, artery)] = geometry(pid, artery)
            return cache[(pid, artery)]
        return geo_of

    if not args.groups:
        artery = args.artery if args.artery not in (None, "all") else "LAD"
        for seg in (PARTS if args.segment == "all" else (args.segment,)):
            for k in (("1", "2", "3") if args.component == "all" else (args.component,)):
                print(f"{seg} {ct.ARTERY_LABEL[artery]}, component {k}:")
                files += run(by_art[artery], geo_of_artery(artery),
                             argparse.Namespace(**{**vars(args), "artery": artery, "segment": seg, "component": k}),
                             rows / "profile_extremes")
        print("written:", ", ".join(str(f) for f in files))
        return

    import baseline_plaque_geometry as bpg
    import tracer_io
    kind = bpg.KINDS[args.groups]
    bl, _ = ct.load_sheets()
    _, D = bpg.groups(bl, tracer_io.tracer_ids(), kind["min_rank"], kind["sick"])
    flags = {s: bpg.group_of(D, (s,)) for s in ct.SEGS}
    group_of = lambda pid, s: flags[s].get(str(pid), np.nan)  # noqa: E731
    if args.quantiles:
        if args.artery in (None, "all") or args.segment == "all":
            raise SystemExit("--quantiles needs one --artery and one --segment")
        files = run_quantiles(by_art[args.artery], geo_of_artery(args.artery),
                              argparse.Namespace(**{**vars(args), "word": kind["sick"], "portion": tuple(args.portion)}),
                              rows / "profile_extremes", group_of, D)
        print("written:", ", ".join(str(f) for f in files))
        return
    arteries = ct.ARTERIES if args.artery in (None, "all") else (args.artery,)
    for artery in arteries:
        for seg in (PARTS if args.segment == "all" else (args.segment,)):
            part, name = PARTS[seg], ct.NAMES[artery][PARTS[seg]]
            ids, X = segment_grids(by_art[artery], part, args.smooth)
            y = np.array([group_of(pid, name) for pid in ids], float)
            keep = ~np.isnan(y)
            n = (int((y[keep] == 0).sum()), int((y[keep] == 1).sum()))
            if min(n) < bpg.FPCA_MIN:
                print(f"{cc.SEG_SHORT[name]}: not tested (n {n[0]} / {n[1]})")
                continue
            p = bpg.score_test(X[keep], y[keep], D.loc[[i for i, k in zip(ids, keep) if k]], k=1)["p"]
            print(f"{cc.SEG_SHORT[name]}: first-score test p = {p:.4f} (n {n[0]} / {n[1]})")
            if p >= args.alpha:
                continue
            files += run(by_art[artery], geo_of_artery(artery),
                         argparse.Namespace(**{**vars(args), "artery": artery, "segment": seg, "component": "1",
                                               "group_of": group_of, "word": kind["sick"]}),
                         rows / "profile_extremes")
    print("written:", ", ".join(str(f) for f in files) if files else "nothing: no segment below --alpha")


if __name__ == "__main__":
    main()
