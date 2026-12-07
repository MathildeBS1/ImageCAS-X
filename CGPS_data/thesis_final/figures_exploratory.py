"""Figures that the thesis neither describes in Methods nor includes: illustrations to look at, not results.

    python CGPS_data/thesis_final/figures_exploratory.py <command> [options]   # see <command> --help
    python CGPS_data/thesis_final/figures_exploratory.py --check               # every check of this script, no data

Commands (moved here from the section scripts on 2026-12-06; each docstring is DOC_<COMMAND> below):
  extremes               3D views of two participants at opposite ends of one FPCA component of one segment's curvature profile, with
                         their profiles underneath, exploratory variants (any artery and segment, --groups, --quantiles).
                         The thesis figure is s05_curvature_profile.py extremes (2026-12-07), whose functions this draws with.
  registration_explained A visual walk-through of the registration on made-up arteries (was s05_curvature_profile.py
                         registration_explained).
  split_figure           Is the visual-analysis plaque in a split segment with a Medis contour? Two Medis trees side by
                         side (was s01_extraction.py split_figure).

Shared functions are in helpers.py; the functions of the analyses they draw are imported from their section script.
"""


import argparse
import random
import sys
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))  # figure_colours
from figure_colours import INK, INK2, MUTED, SERIES, PALETTE  # noqa: E402  (the thesis colour scheme)
import helpers  # noqa: E402
from helpers import (ARTERY_OF, contour_files, contour_points, COVERS, graph, NAMES, OFF_TRUNK, OUT_DIR,  # noqa: E402
    split, visual)
from s05_curvature_profile import (BW, COMP_COLOURS, DEGREE, SMOOTH, STEP, best_step, curves_of, diagnose,  # noqa: E402
    fpca_mean, made_curve, reference, register, registered_curvature, registered_domain, save, similarity,
    smooth_derivatives, synthetic_rows, tests, warped, window_table)
from s05_curvature_profile import (camera, choose, figure, geometry, made_up, MARGIN, OTHER, PART_LABEL,  # noqa: E402
    PARTS_EXTREMES, render, render_mpl, scan_like, segment_of, vertex_colours, WINDOW)  # the extremes figure (s05 extremes)

# ====================================================================================================
# extremes: was CGPS_data/thesis_final/profile_extremes_3d.py
# ====================================================================================================

DOC_EXTREMES = """3D views of two participants at opposite ends of one FPCA component of one segment's curvature profile, with
their profiles (server only: the figure shows single participants). Exploratory: the figure of the thesis (the model's
FPCA of the pLAD and mLAD) is s05_curvature_profile.py extremes since 2026-12-07; the shared drawing functions (choose,
render_mpl, geometry, figure, made_up, ...) moved there and are imported here.

    python CGPS_data/thesis_final/figures_exploratory.py extremes [--rows DIR] [--artery LAD] [--segment all]
                                                         [--component 1] [--smooth 0] [--pick sd|extreme] [--sd 2]
    python CGPS_data/thesis_final/figures_exploratory.py extremes --check   # a made-up artery, needs no data

Written 2026-12-04 (user: "a very well 3d figure of the artery with the most of component 1 in the proximal lad and one
with the opposite"; then "do it also for the mid and distal": --segment all, the default, runs one FPCA and one
figure per segment; then "there should be the component underneath in each, so make 3 plots": under each view its
own panel with that participant's curve, and --component all, the default, one figure per component 1-3). No outcome
is read.

Curves: the raw profiles that s05_curvature_profile.py (fpca_options) saved (--rows, profiles.csv and boundaries.csv), cut to the segment and
put on the grid exactly as helpers.curves does for a segment (ends aligned, the --smooth Gaussian SD in mm, each
curve minus its own mean, segments under 10 mm or five points left out); FPCA by helpers.fpca (sign:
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
principal axis); untested, as off-screen OpenGL hangs on the Mac where --check runs. In both: the CoronaryExplorer lumen surface (helpers.tracer_lumen), each vertex
coloured by the nearest centerline point: the chosen artery's proximal, mid and distal segments in the thesis colours
(yellow, pink, purple; helpers.split boundaries, as the cohort), every other branch light grey. --colour curvature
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
s05_curvature_profile.shares; 2026-12-04, user: "how much of that shape the artery contains"). Single participants: check with the data rules before copying it off the server.

--groups obstructive|any (2026-12-05, user: "overstatement promotes understanding: take one in the high group from the
low from the sick"): an exaggerated illustration of the shape-score result of s07_secondary_plaque.py (baseline) (part 3).
The profiles, groups and FPCA are those of that script: its saved rows (--rows, default
<OUT_DIR>/baseline_plaque_geometry), the participants of the segment's comparison (plaque-free against plaque in the
segment, obstructive or any grade, helpers.groups and group_of), and one FPCA over both groups. The
group with plaque leans to one side of the component (the sign of its mean score minus the plaque-free mean); the
figure shows the participant with plaque whose score is closest to that side's --sd, and the plaque-free participant
closest to the opposite side. It shows the direction of the difference at its most visible, not a typical pair: the
two groups overlap, and the mean shift is printed to the terminal. Files profile_groups_<artery>_<segment>_pc<k>
(_any for any plaque). With --groups only component 1 is drawn, for every segment of every artery whose shape-score
test (helpers.score_test, first component, q = 1, same participants) has p below --alpha (0.05);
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
Examples (after s07_secondary_plaque.py (baseline) has saved its rows):
    the first half of the dRCA:  --groups obstructive --quantiles --artery RCA --segment distal --portion 0 0.5
    the first third of the mLAD: --groups obstructive --quantiles --artery LAD --segment mid --portion 0 0.3333
(--groups any for any plaque; the interval scan's fraction column gives --portion).
"""



def choose_groups(z, y, sd=2.0):
    """Row indices (high, low) for --groups: the participant with plaque (y = 1) closest to the side its group leans
    to (+-sd), the plaque-free one (y = 0) closest to the other side; and whether the plaque group leans low."""
    z, y = np.asarray(z, float), np.asarray(y, float)
    low = z[y == 1].mean() < z[y == 0].mean()
    sick, healthy = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    s = sick[np.argmin(np.abs(z[sick] - (-sd if low else sd)))]
    h = healthy[np.argmin(np.abs(z[healthy] - (sd if low else -sd)))]
    return (h, s, True) if low else (s, h, False)


QUANTS = (0.875, 0.5, 0.125)


QUANT_NAMES = ("top quarter", "median", "bottom quarter")


def choose_quantiles(z, qs=QUANTS):
    """Row indices of the scores closest to the quantiles qs of z, all different."""
    z = np.asarray(z, float)
    out = []
    for q in qs:
        order = np.argsort(np.abs(z - np.quantile(z, q)))
        out.append(int(next(i for i in order if i not in out)))
    return out



def quantile_colours(part):
    """Three shades of the segment's colour, light to dark: top quarter, median, bottom quarter."""
    return [helpers.tint(SERIES[part], 0.35), SERIES[part], helpers.darken(SERIES[part], 0.5)]


def curves_panel(ax, xs, zs, mu, step, cols):
    """Three participants' curves (each minus its own mean) over the cohort mean and mean +- 2 sqrt(lambda) phi."""
    t = np.linspace(0, 1, len(mu))
    ax.plot(t, mu + 2 * step, color=INK2, lw=0.8, ls=(0, (1, 1.5)), label=r"mean $+ 2\sqrt{\lambda_1}\,\phi_1$")
    ax.plot(t, mu - 2 * step, color=INK2, lw=0.8, ls=(0, (4, 2)), label=r"mean $- 2\sqrt{\lambda_1}\,\phi_1$")
    ax.plot(t, mu, color=INK2, lw=0.9, label="cohort mean")
    for x, z, c, q in zip(xs, zs, cols, QUANT_NAMES):
        ax.plot(t, x - x.mean(), color=c, lw=1.5, label=q)  # the score is in the view's title
    helpers.style(ax)
    ax.tick_params(labelsize=6.5)


def figure_quantiles(views, curves, zs, fit, groups_lab, part, artery_label, portion, head, folder, stem):
    """Six views (a row of three per group, the plaque group first) and two curve plots, one per group, each with the
    group's three curves in the shades of its views' titles (user, 2026-12-05: "6 arteries and 2 plots")."""
    import matplotlib.pyplot as plt
    import textwrap
    from matplotlib.image import imread

    helpers.setup_mpl()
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
                         fontsize=7.5, color=helpers.darken(cols[c], 0.2), loc="left")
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
    files = save(fig, folder, stem)
    plt.close(fig)
    return files


def run_quantiles(P, geo_of, args, folder, group_of, D):
    """--quantiles: component 1 of the segment's curves cut to --portion; three participants per group at the
    quantiles QUANTS of their group's scores."""

    part = PARTS_EXTREMES[args.segment]
    name = helpers.NAMES[args.artery][part]
    a, b = args.portion
    ids, X = helpers.segment_grids(P, part, args.smooth, (a, b))
    y = np.array([group_of(pid, name) for pid in ids], float)
    keep = ~np.isnan(y)
    ids, X, y = [i for i, k in zip(ids, keep) if k], X[keep], y[keep]
    mu, V, lam, fve, Z = helpers.fpca(X, 1)
    z = Z[:, 0]
    p = helpers.score_test(X, y, D.loc[ids], k=1)["p"]
    picks = []
    for gv in (1, 0):
        rows = np.flatnonzero(y == gv)
        picks += [rows[i] for i in choose_quantiles(z[rows])]
    seg_lab = helpers.SEG_SHORT[name]
    portion = "first half" if (a, b) == (0.0, 0.5) else f"part {a:g}-{b:g}"
    groups_lab = (f"{args.word[0].upper() + args.word[1:]} in the {seg_lab}", "Plaque-free")
    head = (f"Component 1 of the {portion} of the {seg_lab} (FVE {100 * fve[0]:.0f}%). Mean score: plaque-free "
            f"{z[y == 0].mean():+.2f}, {args.word} {z[y == 1].mean():+.2f} SD (n {int((y == 0).sum())} / "
            f"{int((y == 1).sum())}); first-score test p = {p:.3g}.")
    print(head)
    for r, q in zip(picks, QUANT_NAMES * 2):
        print(f"{'plaque' if y[r] else 'plaque-free'} {q}: id {ids[r]}, score {z[r]:+.2f} SD")
    folder.mkdir(parents=True, exist_ok=True)
    stem = (f"profile_quantiles_{helpers.ARTERY_LABEL[args.artery]}_{args.segment}_{a:g}-{b:g}_pc1"
            + ("_any" if args.word == "plaque" else ""))
    draw = render if getattr(args, "renderer", "matplotlib") == "pyvista" else render_mpl
    extra = {} if draw is render else {"frame": getattr(args, "frame", "segment"), "zoom": part}
    views = [draw(geo_of(ids[r]), folder / f"{stem}_{i}.png", **extra) for i, r in enumerate(picks)]
    return figure_quantiles(views, [X[r] for r in picks], [z[r] for r in picks], (mu, V, lam), groups_lab, part,
                            helpers.ARTERY_LABEL[args.artery], portion, head, folder, stem)


def curvature_map(part):
    """Light-to-dark map of the segment's colour (curvature views)."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("seg", [helpers.tint(SERIES[part], 0.85), SERIES[part],
                                                     helpers.darken(SERIES[part], 0.6)])


def run(P, geo_of, args, folder):
    """P: [(pos, kappa, pm, md, id), ...] of the artery; geo_of(pid) -> geometry dict."""
    from matplotlib.colors import Normalize

    part, comp = PARTS_EXTREMES[args.segment], int(args.component) - 1
    ids, X = helpers.segment_grids(P, part, args.smooth)
    groups = getattr(args, "group_of", None)
    if groups is not None:  # --groups: only the participants of the segment's comparison
        y = np.array([groups(pid, helpers.NAMES[args.artery][part]) for pid in ids], float)
        keep = ~np.isnan(y)
        ids, X, y = [i for i, k in zip(ids, keep) if k], X[keep], y[keep]
    mu, V, lam, fve, Z = helpers.fpca(X, max(helpers.K, comp + 1))
    if groups is None:
        hi, lo = choose(Z[:, comp], args.pick, args.sd)
        picks = [(ids[hi], Z[hi, comp]), (ids[lo], Z[lo, comp])]
        labels = [f"Component {comp + 1} score ${z:+.1f}$ SD" for _, z in picks]
    else:
        hi, lo, sick_low = choose_groups(Z[:, comp], y, args.sd)
        picks = [(ids[hi], Z[hi, comp]), (ids[lo], Z[lo, comp])]
        names = ("plaque-free", f"{args.word} in the {helpers.SEG_SHORT[helpers.NAMES[args.artery][part]]}")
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
            pos, kappa = prof[pid][0], helpers.smooth(prof[pid][0], prof[pid][1], args.smooth)
            kappas[i] = (pos, np.degrees(kappa))
        inside = np.concatenate([k for g, (pos, k) in zip(geos, kappas)
                                 for k in [k[segment_of(pos, g["pm"], g["md"]) == part]]])
        cbar = (curvature_map(part), Normalize(*np.percentile(inside, (2, 98))))
    folder.mkdir(parents=True, exist_ok=True)
    stem = f"profile_extremes_{helpers.ARTERY_LABEL[args.artery]}_{args.segment}_pc{comp + 1}"
    if groups is not None:
        stem = f"profile_groups_{helpers.ARTERY_LABEL[args.artery]}_{args.segment}_pc{comp + 1}" + \
            ("_any" if args.word == "plaque" else "")
    draw = render if getattr(args, "renderer", "matplotlib") == "pyvista" else render_mpl
    extra = {} if draw is render else {"frame": getattr(args, "frame", "segment"), "zoom": part}
    views = [draw(g, folder / f"{stem}_{n}.png", part if cbar else None, k, *(cbar or (None, None)), **extra)
             for g, k, n in zip(geos, kappas, ("high", "low"))]
    curves = [X[hi], X[lo]]
    return figure(views, curves, [Z[hi, comp], Z[lo, comp]], (mu, V, lam), comp, labels, part, helpers.ARTERY_LABEL[args.artery], folder, stem, cbar,
                  float(X.mean()))


# ---------------------------------------------------------------- check

def check_extremes(renderer="matplotlib"):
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
    assert np.allclose(rgb[0], helpers.darken(SERIES[0], 0.05)) and np.allclose(rgb[1], helpers.darken(SERIES[2], 0.05))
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
    ids, X = helpers.segment_grids(P, 0, 0.0)
    Xf, _ = helpers.curves([p[:4] for p in P], 0, "ends", 0.0)
    assert np.allclose(X, Xf), "same curves as fpca_options"
    rest = [a for a in sys.argv[1:] if not a.startswith("--") and a not in ("pyvista", "matplotlib")]
    out = Path(rest[0]) if rest else Path(tempfile.mkdtemp())
    files = []
    for colour, segs, comps in (("segment", tuple(PARTS_EXTREMES), ("1",)), ("segment", ("proximal",), ("2", "3")),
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
    ids_h, Xh = helpers.segment_grids(P, 0, 0.0, (0.0, 0.5))
    assert len(ids_h) and Xh.shape[1] == helpers.GRID_N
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

def main_extremes():
    ap = argparse.ArgumentParser(description=DOC_EXTREMES, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="made-up arteries; optional output folder after it")
    ap.add_argument("--rows", default=None, help="the fpca_options folder (profiles.csv, boundaries.csv); figures here")
    ap.add_argument("--artery", default=None, choices=("all",) + tuple(helpers.ARTERIES),
                    help="default LAD; with --groups default all")
    ap.add_argument("--segment", default="all", choices=("all",) + tuple(PARTS_EXTREMES),
                    help="all (default): one FPCA and one figure for each of the three segments")
    ap.add_argument("--component", default="all", choices=("all", "1", "2", "3"),
                    help="all (default): one figure for each of components 1-3")
    ap.add_argument("--smooth", type=float, default=0.0, choices=SMOOTH, help="Gaussian SD in mm, as fpca_options")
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
        check_extremes(args.renderer if "--renderer" in sys.argv else "matplotlib")
        return
    from helpers import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / ("baseline_plaque_geometry" if args.groups else "fpca_options"))
    prof = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
    meta = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    by_art = helpers.by_artery(prof, meta)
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
        for seg in (PARTS_EXTREMES if args.segment == "all" else (args.segment,)):
            for k in (("1", "2", "3") if args.component == "all" else (args.component,)):
                print(f"{seg} {helpers.ARTERY_LABEL[artery]}, component {k}:")
                files += run(by_art[artery], geo_of_artery(artery),
                             argparse.Namespace(**{**vars(args), "artery": artery, "segment": seg, "component": k}),
                             rows / "profile_extremes")
        print("written:", ", ".join(str(f) for f in files))
        return

    kind = helpers.KINDS[args.groups]
    bl, _ = helpers.cohort_sheets()
    _, D = helpers.groups(bl, helpers.tracer_ids(), kind["min_rank"], kind["sick"])
    flags = {s: helpers.group_of(D, (s,)) for s in helpers.SEGS}
    group_of = lambda pid, s: flags[s].get(str(pid), np.nan)  # noqa: E731
    if args.quantiles:
        if args.artery in (None, "all") or args.segment == "all":
            raise SystemExit("--quantiles needs one --artery and one --segment")
        files = run_quantiles(by_art[args.artery], geo_of_artery(args.artery),
                              argparse.Namespace(**{**vars(args), "word": kind["sick"], "portion": tuple(args.portion)}),
                              rows / "profile_extremes", group_of, D)
        print("written:", ", ".join(str(f) for f in files))
        return
    arteries = helpers.ARTERIES if args.artery in (None, "all") else (args.artery,)
    for artery in arteries:
        for seg in (PARTS_EXTREMES if args.segment == "all" else (args.segment,)):
            part, name = PARTS_EXTREMES[seg], helpers.NAMES[artery][PARTS_EXTREMES[seg]]
            ids, X = helpers.segment_grids(by_art[artery], part, args.smooth)
            y = np.array([group_of(pid, name) for pid in ids], float)
            keep = ~np.isnan(y)
            n = (int((y[keep] == 0).sum()), int((y[keep] == 1).sum()))
            if min(n) < helpers.FPCA_MIN:
                print(f"{helpers.SEG_SHORT[name]}: not tested (n {n[0]} / {n[1]})")
                continue
            p = helpers.score_test(X[keep], y[keep], D.loc[[i for i, k in zip(ids, keep) if k]], k=1)["p"]
            print(f"{helpers.SEG_SHORT[name]}: first-score test p = {p:.4f} (n {n[0]} / {n[1]})")
            if p >= args.alpha:
                continue
            files += run(by_art[artery], geo_of_artery(artery),
                         argparse.Namespace(**{**vars(args), "artery": artery, "segment": seg, "component": "1",
                                               "group_of": group_of, "word": kind["sick"]}),
                         rows / "profile_extremes")
    print("written:", ", ".join(str(f) for f in files) if files else "nothing: no segment below --alpha")



# ====================================================================================================
# registration_explained: was CGPS_data/thesis_final/registration_explained.py
# ====================================================================================================

DOC_REGISTRATION_EXPLAINED = """A visual walk-through of s05_curvature_profile.py (registration) on made-up arteries: one page per step, drawn with the script's own
functions, so the pictures show what the code does. Needs no data.

    python CGPS_data/thesis_final/figures_exploratory.py registration_explained     # -> registration_explained.pdf in results/

Written 2026-12-05 (user: "make a pdf explaining visually what the code does"). The arteries are the synthetic LADs of
s05_curvature_profile.check_registration (one template seen through random warps h(s) = m s + p); the groups in the last page are planted.
"""


HERE = Path(__file__).resolve().parent


MUTED_REGISTRATION_EXPLAINED = "#8a8984"


GREY = "#c9c8c3"


XYZ = (SERIES[0], SERIES[1], SERIES[2])


GROUPS = (SERIES[0], SERIES[1])


def page(plt, title, text, rows=1, cols=3, height=7.4, **kw):
    fig = plt.figure(figsize=(10.5, height))
    fig.text(0.04, 0.965, title, fontsize=14, color=INK, va="top", weight="bold")
    fig.text(0.04, 0.915, "\n".join(textwrap.wrap(text, 150)), fontsize=8.8, color=INK2, va="top", linespacing=1.45)
    gs = fig.add_gridspec(rows, cols, left=0.07, right=0.97, bottom=0.08, top=kw.pop("top", 0.74), **kw)
    return fig, gs


def ax_of(fig, spec, title, **kw):
    ax = fig.add_subplot(spec, **kw)
    if kw.get("projection") != "3d":
        helpers.style(ax)
    ax.set_title(title, fontsize=9.5, color=INK, loc="left")
    return ax


def box(ax, x, y, w, h, head, body, colour):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02", fc="white",
                                ec=colour, lw=1.6))
    ax.text(x + 0.015, y + h - 0.03, head, fontsize=10, color=INK, va="top", weight="bold")
    ax.text(x + 0.015, y + h - 0.09, body, fontsize=8.2, color=INK2, va="top", linespacing=1.5)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1.2))


# ---------------------------------------------------------------- pages

def p_overview(plt):
    fig = plt.figure(figsize=(10.5, 7.4))
    fig.text(0.04, 0.965, "registration.py: what it does", fontsize=15, color=INK, va="top", weight="bold")
    fig.text(0.04, 0.915, "\n".join(textwrap.wrap(
        "Sangalli et al. (2009), Section 3, applied to the LAD, LCx and RCA. Bends sit at different distances from "
        "the ostium in different people (phase). Registration lines the arteries up first, so the FPCA afterwards "
        "describes how much the aligned arteries bend (amplitude), and the warps themselves describe where. Three "
        "runs; the choices are made in the middle run, which reads no plaque data. Every picture on the next pages "
        "is drawn with the script's own functions on made-up arteries.", 150)),
        fontsize=9, color=INK2, va="top", linespacing=1.45)
    ax = fig.add_axes([0.03, 0.05, 0.94, 0.72])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    w, h = 0.29, 0.62
    box(ax, 0.01, 0.3, w, h, "1  --collect  (slow, once)",
        "Step 1. For every participant\n(plaque-free or plaque at baseline):\n\n"
        "the tracer tree  $\\rightarrow$  split_trunks.split\n  $\\rightarrow$ each artery's points x, y, z\n  $\\rightarrow$ arc length s from the "
        "ostium\n  $\\rightarrow$ segment boundaries\n  $\\rightarrow$ the cohort's curvature profile\n\nSaved as csv on the server\n"
        "(individual data, stays there).", SERIES[0])
    box(ax, 0.355, 0.3, w, h, "2  --diagnose  (no plaque data)",
        "LAD only, its first 65 mm (pLAD, mLAD)\n"
        "Step 2  position = s, mm from the ostium\n           (no stretch to [0, 1])\n"
        "Step 3  smooth x, y, z $\\rightarrow$ x', y', z'\n           (local polynomial, degree 4, 3 mm)\n"
        "Step 4  register on x', y', z':\n           rotation + warps h(s) = m s + p,\n"
        "           5 rounds (Sangalli)\n"
        "Step 5  report: similarity before/after,\n           m and p, share still gaining\n"
        "Step 7  window table from lengths only\n\n"
        "Pressing play = collect (if needed) +\ndiagnose (with rotation).", SERIES[1])
    box(ax, 0.70, 0.3, w, h, "3  --analyse --window ...",
        "Step 6  registered curvature\n           C(s) = kappa((s - p) / m)\n"
        "Step 8  FPCA inside the window\n           A: around the sample mean (Sangalli)\n"
        "           B: each curve's own mean removed\n"
        "Step 9  pLAD and mLAD part, each: plaque-\n           free vs plaque in that segment,\n           adjusted for the six risk factors:\n"
        "           amplitude: K scores, LR q = K\n           phase: m and p, LR q = 2\n\n"
        "Both definitions: obstructive and any.", SERIES[2])
    arrow(ax, 0.30 + 0.012, 0.61, 0.355 - 0.012, 0.61)
    arrow(ax, 0.645 + 0.012, 0.61, 0.70 - 0.012, 0.61)
    ax.text(0.5, 0.17, "Step 10, between run 2 and run 3: you read registration_diagnostics.md, choose the LAD "
            "window and rotation yes/no,\nand record them (dated, in CLAUDE.md) before any follow-up outcome is "
            "linked.", ha="center", fontsize=9, color=INK, linespacing=1.5,
            bbox=dict(boxstyle="round,pad=0.6", fc="#f4f3ef", ec=GREY))
    return fig


def p_smoothing(plt, rng):
    s, Y = made_curve(1.0, 0.0, 85, rng, noise=0.08)
    grid, G = smooth_derivatives(s, Y)
    fig, gs = page(plt, "Steps 1-3: one artery, its position from the ostium, and its derivatives",
                   "Each artery comes as points x, y, z with s = the distance along the centerline from the ostium "
                   "(mm). Nothing is stretched: a 70 mm artery stays 70 mm long. Each coordinate is then smoothed "
                   "against s with a local polynomial of degree 4: around every grid point (each 0.5 mm) a "
                   "polynomial is fitted by weighted least squares, the weights a Gaussian bell of SD 3 mm, and its "
                   "slope at the point is the derivative. x', y', z' say which way the artery heads at each mm; they "
                   "are what the registration aligns.", wspace=0.32, width_ratios=(1.3, 1, 1))
    ax = ax_of(fig, gs[0, 0], "a  the centerline (made-up LAD)", projection="3d")
    sc = ax.scatter(*Y.T, c=s, cmap="viridis", s=3)
    ax.scatter(*Y[0], color=INK, s=30)
    ax.text(*Y[0], "  ostium, s = 0", fontsize=8, color=INK)
    for b, lab in ((25, "pm"), (50, "md")):
        i = np.searchsorted(s, b)
        ax.scatter(*Y[i], color=PALETTE[6], s=25, marker="D")
        ax.text(*Y[i], f"  {lab} boundary", fontsize=7.5, color=PALETTE[6])
    ax.set_xticklabels([]), ax.set_yticklabels([]), ax.set_zticklabels([])
    cb = fig.colorbar(sc, ax=ax, shrink=0.55, pad=0.02)
    cb.set_label("s (mm from the ostium)", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    ax = ax_of(fig, gs[0, 1], "b  x against s, and the smoothing window at s = 30")
    ax.plot(s, Y[:, 0], ".", ms=2, color=MUTED_REGISTRATION_EXPLAINED, label="points")
    ax.plot(s, Y[:, 0] - Y[0, 0] + Y[0, 0], lw=0)
    s0 = 30
    w = np.exp(-0.5 * ((s - s0) / BW) ** 2)
    near = np.abs(s - s0) <= 4 * BW
    V = (s[near] - s0)[:, None] ** np.arange(DEGREE + 1)
    beta = np.linalg.lstsq(V * np.sqrt(w[near])[:, None], Y[near, 0] * np.sqrt(w[near]), rcond=None)[0]
    xx = np.linspace(s0 - 8, s0 + 8, 60)
    ax.plot(xx, ((xx - s0)[:, None] ** np.arange(DEGREE + 1)) @ beta, color=SERIES[2], lw=1.8,
            label="local polynomial at s = 30")
    ax.plot(xx, beta[0] + beta[1] * (xx - s0), "--", color=INK, lw=1, label=f"its slope = x'(30) = {beta[1]:.2f}")
    lo = ax.get_ylim()[0]
    ax.fill_between(s, lo, lo + w * 4, color=SERIES[1], alpha=0.35, lw=0, label="Gaussian weights, SD 3 mm")
    ax.set_xlabel("s (mm)", fontsize=8.5)
    ax.set_ylabel("x (mm)", fontsize=8.5)
    ax.legend(fontsize=7, frameon=False, loc="upper right")
    ax = ax_of(fig, gs[0, 2], "c  the derivatives x', y', z' on a 0.5 mm grid")
    for c, lab in enumerate("xyz"):
        ax.plot(grid, G[:, c], color=XYZ[c], lw=1.5, label=f"{lab}'")
    ax.axhline(0, color=GREY, lw=0.6)
    ax.set_xlabel("s (mm)", fontsize=8.5)
    ax.set_ylabel("change in mm per mm of artery", fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, ncol=3)
    return fig


def p_similarity(plt, rng):
    s, Y = made_curve(1.0, 0.0, 85, rng)
    s2, Y2 = made_curve(1.07, 4.0, 75, rng)
    A = dict(zip(("grid", "G"), smooth_derivatives(s, Y)))
    B = dict(zip(("grid", "G"), smooth_derivatives(s2, Y2)))
    S = np.arange(-20, 120, STEP)
    GA, okA = warped(A, 1.0, 0.0, S)
    GB, okB = warped(B, 1.0, 0.0, S)
    r0 = similarity(GB, okB, GA, okA)
    a, b, r1 = best_step(B, 1.0, 0.0, S, np.nan_to_num(GA), okA)
    GBw, okBw = warped(B, a, b, S)
    fig, gs = page(plt, "Step 4a: how alike two arteries are (the similarity) and the warp h(s) = m s + p",
                   "The similarity compares two arteries' derivatives on the stretch both cover: per coordinate the "
                   "cosine of the two curves, sum(g1' g0') / sqrt(sum g1'^2 sum g0'^2), then the mean over x, y, z "
                   "(Sangalli's index (2)). 1 = the same shape along s. The warp h(s) = m s + p moves a curve along "
                   "the common axis: p shifts it (mm), m stretches it (m = 1.05 is 5% longer). Here curve B is the "
                   "same artery as A seen 4 mm later and 7% stretched; the best warp within one step (at most "
                   "5 mm and 10%) finds it.", wspace=0.3)
    for j, (title, G, ok, r) in enumerate((("a  before: B as measured", GB, okB, r0),
                                            (f"b  after: B warped, m = {a:.3f}, p = {b:.1f} mm", GBw, okBw, r1))):
        ax = ax_of(fig, gs[0, j], title)
        ov = ok & okA
        ax.axvspan(S[ov][0], S[ov][-1], color="#f4f3ef", lw=0)
        ax.plot(S[okA], GA[okA, 0], color=INK, lw=1.4, label="A, x'")
        ax.plot(S[ok], G[ok, 0], color=SERIES[1], lw=1.6, label="B, x'")
        ax.text(0.03, 0.04, f"similarity = {r:.3f}", transform=ax.transAxes, fontsize=9, color=INK,
                bbox=dict(fc="white", ec=GREY, boxstyle="round"))
        ax.set_xlabel("common axis (mm)", fontsize=8.5)
        ax.legend(fontsize=7.5, frameon=False, loc="upper right")
        if j == 0:
            ax.text(S[ov][0] + 1, ax.get_ylim()[1] * 0.92, "overlap (shaded)", fontsize=7, color=INK2)
    ax = ax_of(fig, gs[0, 2], "c  warps: where s on the artery lands")
    u = np.linspace(0, 80, 50)
    for (m, p, lab, col) in ((1, 0, "identity", MUTED_REGISTRATION_EXPLAINED), (1, 5, "shift p = 5 mm", SERIES[0]),
                             (1.1, 0, "stretch m = 1.10", SERIES[1]), (0.92, -4, "m = 0.92, p = -4", SERIES[2])):
        ax.plot(u, m * u + p, color=col, lw=1.6, label=lab)
    ax.set_xlabel("s on the artery (mm from its ostium)", fontsize=8.5)
    ax.set_ylabel("h(s), position on the common axis", fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False)
    return fig


def p_iteration(plt, cv, reg):
    S = reg["S"]
    n = len(cv)
    ref0 = reference(cv, np.tile([1.0, 0.0], (n, 1)), S)
    fig, gs = page(plt, "Step 4b: the loop that registers all arteries together (Procrustes)",
                   "Start with no warps. Then repeat: (E) the reference = a loess smooth (span 20%) of all curves' "
                   "current x', y', z' together; (M) for each curve, the warp step (at most +-5 mm, +-10%) that makes "
                   "it most similar to the reference, added onto its warp so far, the whole warp kept within m 0.8-1.25 and "
                   "p between -5 and 5 mm and at least 80% of the curve overlapping the reference; (normalise) one common map so the "
                   "mean m = 1 and mean p = 0, so the common axis keeps the cohort's average scale. Five rounds, as "
                   "Sangalli. (On the real data each curve is also turned onto the reference; not drawn here.) "
                   f"Below: {n} made-up LADs, x' only.", rows=1, cols=3, wspace=0.3)
    for j, (title, warps, ref) in enumerate((("a  before: as measured from the ostium", np.tile([1.0, 0.0], (n, 1)),
                                              ref0),
                                             ("b  after registration", reg["warps"], reg["ref"]))):
        ax = ax_of(fig, gs[0, j], title)
        for i, c in enumerate(cv):
            G, ok = warped(c, *warps[i], S)
            ax.plot(S[ok], G[ok, 0], color=GREY, lw=0.6)
        ok = ~np.isnan(ref[:, 0])
        ax.plot(S[ok], ref[ok, 0], color=SERIES[2], lw=2, label="reference (loess)")
        ax.set_xlabel("common axis (mm)", fontsize=8.5)
        ax.set_ylabel("x'", fontsize=8.5)
        ax.set_xlim(-5, 95)
        ax.legend(fontsize=7.5, frameon=False, loc="lower left")
    ax = ax_of(fig, gs[0, 2], "c  similarity per round")
    h = [x[~np.isnan(x)] for x in reg["history"]]
    ax.boxplot(h, showfliers=False, widths=0.55, medianprops=dict(color=SERIES[1]))
    ax.set_xticks(range(1, len(h) + 1), ["before"] + [str(i) for i in range(1, len(h))], fontsize=7.5)
    gain = np.nanmedian(reg["history"][-1] - reg["history"][-2])
    ax.text(0.97, 0.05, f"mean {np.mean(h[0]):.3f} $\\rightarrow$ {np.mean(h[-1]):.3f}\nlast round: median gain "
            f"{gain:.4f}", transform=ax.transAxes, ha="right", fontsize=8, color=INK,
            bbox=dict(fc="white", ec=GREY, boxstyle="round"))
    ax.set_xlabel("round", fontsize=8.5)
    ax.set_ylabel("similarity to the reference", fontsize=8.5)
    return fig


def p_window(plt, cv, reg, win):
    W = reg["warps"]
    dom = np.array([registered_domain(c["prof"], *w) for c, w in zip(cv, W)])
    fig, gs = page(plt, "Steps 5 and 7: the warps and the window",
                   "The warps are reported as they are: m (stretch) and p (shift, mm) per artery. The window is the "
                   "stretch of the common axis that the analysis uses. Every artery covers a different stretch after "
                   "warping (its start m*0 + p, its end m*L + p), and the FPCA needs one shared grid, so the window "
                   "table lists the stretch covered completely by 100%, 95% and 90% of the arteries, and how many "
                   "that keeps. It uses lengths only. Arteries that do not cover the chosen window are left out of "
                   "the FPCA.", cols=3, wspace=0.32, width_ratios=(1, 1, 1.6))
    for j, (k, lab, unit) in enumerate(((0, "a  stretch m", ""), (1, "b  shift p", " (mm)"))):
        ax = ax_of(fig, gs[0, j], lab)
        ax.hist(W[:, k], bins=12, color=SERIES[j], ec="white")
        ax.axvline(W[:, k].mean(), color=INK, lw=1, ls="--")
        ax.set_xlabel(("m" if k == 0 else "p") + unit, fontsize=8.5)
        ax.set_ylabel("arteries", fontsize=8.5)
    ax = ax_of(fig, gs[0, 2], "c  the stretch each artery covers after warping, and the windows")
    o = np.argsort(dom[:, 1])
    for r, i in enumerate(o):
        ax.plot(dom[i], [r, r], color=GREY, lw=1.2)
    cols = (SERIES[2], SERIES[1], SERIES[0])
    for (cov, a, b, n), col, y in zip(win, cols, (1.08, 1.03, 0.98)):
        ax.axvspan(a, b, color=col, alpha=0.12, lw=0)
        ax.plot([a, b], [len(o) * y] * 2, color=col, lw=3, solid_capstyle="butt",
                label=f"{100 * cov:.0f}% cover it: {a:.1f} to {b:.1f} mm, {n} arteries kept")
    ax.set_ylim(-1, len(o) * 1.13)
    ax.set_xlim(dom[:, 0].min() - 5, dom[:, 1].max() + 5)
    ax.legend(fontsize=7.5, frameon=True, framealpha=0.95, edgecolor=GREY, loc="lower left")
    ax.set_yticks([])
    ax.set_xlabel("common axis (mm)", fontsize=8.5)
    ax.set_ylabel("arteries, by where they end", fontsize=8.5)
    return fig


def p_curvature(plt, cv, reg, window):
    W = reg["warps"]
    keep, X, grid = registered_curvature([c["prof"] for c in cv], W, window)
    fig, gs = page(plt, "Step 6: the curvature profile, before and after registration",
                   "The warps were found on the derivatives; they are then applied to the cohort's curvature profile "
                   "(Methods 02c), unchanged in value: C(s) = kappa((s - p) / m), the curvature the artery had at the "
                   "spot that h moves to s. Before, each bend sits at a different distance from the ostium and the "
                   "mean smears it out; after, the bends line up and the mean keeps them. The FPCA is run on the "
                   "right panel, inside the window.", cols=2, wspace=0.22)
    for j, (title, warp) in enumerate((("a  before: curvature against s from the ostium", False),
                                       (f"b  after: registered, window {window[0]:.0f} to {window[1]:.0f} mm",
                                        True))):
        ax = ax_of(fig, gs[0, j], title)
        if warp:
            for x in X:
                ax.plot(grid, x, color=GREY, lw=0.6)
            ax.plot(grid, X.mean(0), color=SERIES[1], lw=2.2, label="mean")
        else:
            G = np.arange(window[0], window[1] + 1e-9, STEP)
            Xr = np.array([np.degrees(np.interp(G, *c["prof"])) for c in cv])
            for x in Xr:
                ax.plot(G, x, color=GREY, lw=0.6)
            ax.plot(G, Xr.mean(0), color=SERIES[1], lw=2.2, label="mean")
        ax.set_xlabel("mm" + (" on the common axis" if warp else " from the ostium"), fontsize=8.5)
        ax.set_ylabel("curvature (degrees/mm)", fontsize=8.5)
        ax.legend(fontsize=8, frameon=False)
    return fig, X, grid, keep


def p_fpca(plt, X, grid):
    fig, gs = page(plt, "Step 8: FPCA of the registered curvature, two variants",
                   "Both variants find the main ways the registered profiles differ from each other. A (Sangalli): "
                   "around the sample mean, so component 1 often says 'more or less curvature overall'. B (as in the "
                   "rest of the thesis): each profile's own mean is removed first, so the components describe where "
                   "along the window it bends more, and the average curvature enters the test model as its own term. "
                   "Each panel: the mean (black) and the mean +- 2 SD of that component's score (coloured).",
                   rows=2, cols=3, wspace=0.3, hspace=0.55)
    for r, (v, fit) in enumerate((("A", fpca_mean(X, 3)), ("B", helpers.fpca(X, 3)))):
        mu, V, lam, fve = fit[:4]
        for k in range(3):
            ax = ax_of(fig, gs[r, k], f"{v}  component {k + 1}  ({100 * fve[k]:.0f}% of the variation)")
            d = 2 * np.sqrt(lam[k]) * V[k]
            ax.plot(grid, mu, color=INK, lw=1.4)
            ax.plot(grid, mu + d, color=COMP_COLOURS[k], lw=1.6, label="+2 SD")
            ax.plot(grid, mu - d, color=COMP_COLOURS[k], lw=1.6, ls="--", label="-2 SD")
            ax.set_xlabel("common axis (mm)", fontsize=8)
            if k == 0:
                ax.set_ylabel("degrees/mm" + (" (own mean removed)" if v == "B" else ""), fontsize=8)
                ax.legend(fontsize=7, frameon=False)
    return fig


def p_tests(plt):
    fig, gs = page(plt, "Step 9: plaque-free against plaque, adjusted for the six risk factors",
                   "Two questions per artery, each a logistic regression of plaque (1) against plaque-free (0) with the "
                   "six risk factors in both models. Amplitude: do the aligned arteries bend differently? The K "
                   "scores (per SD) are added, LR test with q = K. Phase: do the bends sit at different places? m and "
                   "p (per SD) are added, LR test with q = 2. Below, made-up cohorts with one difference planted "
                   "each: on the left the plaque group's bend sits 4 mm later (phase), on the right it is sharper "
                   "(amplitude). Each test finds its own and leaves the other.", cols=2, wspace=0.25)
    for j, (kw, title) in enumerate((({"shift_group": 4.0}, "a  planted: the bend sits 4 mm later (phase)"),
                                     ({"bend_group": 1.0}, "b  planted: the bend is sharper (amplitude)"))):
        cl, pr, bd, D, _ = synthetic_rows(n=160, seed=5, **kw)
        res = diagnose(cl, pr, bd, False, 20, verbose=False)
        r = res["LAD"]
        win = r["windows"][0]
        cv, W = r["curves"], r["reg"]["warps"]
        keep, X, grid = registered_curvature([c["prof"] for c in cv], W, (win[1], win[2]))
        y = helpers.group_of(D, helpers.NAMES["LAD"]).reindex([cv[i]["id"] for i in keep]).to_numpy(float)
        amp, ph = tests(X, y, D.loc[[cv[i]["id"] for i in keep]], W[keep], 3, "A")
        Z = amp["fit"][4] / amp["fit"][4].std(axis=0, ddof=1)
        Wz = (W[keep] - W[keep].mean(0)) / W[keep].std(0, ddof=1)
        ax = ax_of(fig, gs[0, j], title)
        cols = [("p (shift)", Wz[:, 1]), ("m (stretch)", Wz[:, 0]),
                ("score 1", Z[:, 0]), ("score 2", Z[:, 1]), ("score 3", Z[:, 2])]
        for x, (lab, v) in enumerate(cols):
            for g in (0, 1):
                vv = v[y == g]
                xs = x + (g - 0.5) * 0.36 + rng_j.uniform(-0.07, 0.07, len(vv))
                ax.scatter(xs, vv, s=5, color=GROUPS[g], alpha=0.5, lw=0,
                           label=(("plaque-free", "plaque")[g] if x == 0 else None))
                ax.plot([x + (g - 0.5) * 0.36 - 0.13, x + (g - 0.5) * 0.36 + 0.13], [vv.mean()] * 2, color=INK, lw=1.6)
        ax.axvline(1.5, color=GREY, lw=0.8)
        ax.set_xticks(range(len(cols)), [c[0] for c in cols], fontsize=8)
        ax.set_ylabel("per SD", fontsize=8.5)
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi + 1.2)
        ax.text(0.5, hi + 0.6, f"phase test (m, p), q = 2:\n$p$ {helpers.fmt_p_tex(ph['p'])}", ha="center", fontsize=8,
                color=INK)
        ax.text(3, hi + 0.6, f"amplitude test (3 scores), q = 3:\n$p$ {helpers.fmt_p_tex(amp['p'])}", ha="center", fontsize=8,
                color=INK)
        ax.legend(fontsize=7.5, frameon=False, loc="lower left", markerscale=2)
    return fig


rng_j = np.random.default_rng(7)


def main_registration_explained():
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    helpers.setup_mpl()
    rng = np.random.default_rng(3)
    cl, pr, bd, _, _ = synthetic_rows(n=60, seed=2)
    cv = curves_of(cl, pr, bd, "LAD")
    reg = register(cv, max_iter=30)
    win = window_table([c["prof"] for c in cv], reg["warps"])
    window = (np.ceil(win[1][1]), np.floor(win[1][2]))
    out = HERE / "results" / "registration_explained.pdf"
    with PdfPages(out) as pdf:
        figs = [p_overview(plt), p_smoothing(plt, rng), p_similarity(plt, rng), p_iteration(plt, cv, reg),
                p_window(plt, cv, reg, win)]
        f, X, grid, _ = p_curvature(plt, cv, reg, window)
        figs += [f, p_fpca(plt, X, grid), p_tests(plt)]
        for f in figs:
            pdf.savefig(f)
            plt.close(f)
    print(out)



# ====================================================================================================
# split_figure: was CGPS_data/split_example_figure.py
# ====================================================================================================

DOC_SPLIT_FIGURE = """Is the visual-analysis plaque in a split segment with a Medis contour? Two Medis trees side by
side, one where every segment with visual plaque holds a contour and one where one does not
(the figure for data_chapter.py (contour_coverage)).

    python CGPS_data/thesis_final/figures_exploratory.py split_figure [--artery LAD] [--seed 0]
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


SURF_SPLIT, INK_SPLIT, INK2_SPLIT, MUTED_SPLIT, GRID_SPLIT = "#fcfcfb", "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"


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
            ax.plot(*X[[i, j]].T, color=GRID_SPLIT, lw=1.2)
    for con in e["cons"]:  # sleeve where a Medis contour lies
        lo, hi = con["extent"]
        m = (s >= lo) & (s <= hi)
        ax.plot(*Y[m].T, color=INK2_SPLIT, lw=11, alpha=0.25, solid_capstyle="round")
    for seg in e["missed"]:  # visual plaque, no contour
        lo, hi = e["bounds"][seg]
        m = (s >= lo) & (s <= hi)
        ax.plot(*Y[m].T, color=MISMATCH, lw=11, alpha=0.35, solid_capstyle="round")
    for seg, (lo, hi) in e["bounds"].items():
        m = (s >= lo) & (s <= hi)
        ax.plot(*Y[m].T, color=color[seg], lw=3.5, solid_capstyle="round")
        k = np.argmin(abs(s - (lo + hi) / 2))
        ax.text(*(Y[k] + [0, 0, 6]), pretty(seg), color=INK_SPLIT, fontweight="bold", fontsize=9, ha="center")
    ax.set_box_aspect(np.ptp(Y, axis=0) + 1e-6, zoom=1.35)
    ax.view_init(elev=20, azim=-60)
    ax.set_axis_off()


def draw_straight(ax, e, artery):
    bounds, s = e["bounds"], e["s"]
    end = s[-1] if len(s) else 1
    color = dict(zip(NAMES[artery], COLORS))
    gap = 0.004 * end  # surface gap between neighbouring boxes
    for label, yy in (("split\nsegments", 3), ("Medis\ncontours", 2), ("visual\nanalysis", 1)):
        ax.text(-0.03 * end, yy, label, ha="right", va="center", color=INK2_SPLIT, fontsize=8)
    for seg, (lo, hi) in bounds.items():
        ax.add_patch(FancyBboxPatch((lo + gap, 2.75), max(hi - lo - 2 * gap, 0.1), 0.5,
                                    boxstyle="round,pad=0,rounding_size=0.15", fc=color[seg], ec="none"))
        ax.text((lo + hi) / 2, 3, pretty(seg), ha="center", va="center", color="white", fontweight="bold", fontsize=8)
        g, missed = e["grades"][seg], seg in e["missed"]
        ax.add_patch(FancyBboxPatch((lo + gap, 0.75), max(hi - lo - 2 * gap, 0.1), 0.5,
                                    boxstyle="round,pad=0,rounding_size=0.15",
                                    fc=MISMATCH if missed else INK2_SPLIT if g == "plaque" else SURF_SPLIT,
                                    ec=MISMATCH if missed else INK2_SPLIT, lw=1))
        ax.text((lo + hi) / 2, 1, "plaque,\nno contour" if missed else g, ha="center", va="center",
                color="white" if g == "plaque" else INK2_SPLIT, fontsize=7.5 if missed else 8)
    for k, con in enumerate(sorted(e["cons"], key=lambda c: c["extent"][0])):
        lo, hi = con["extent"]
        seg = COVERS[con["name"]][0]
        yy = 2 + (0.13 if k % 2 else -0.13)
        ax.plot([lo, hi], [yy, yy], color=color.get(seg, MUTED_SPLIT), lw=6, solid_capstyle="butt")
        ax.text((lo + hi) / 2, yy + 0.17, pretty(con["name"]), ha="center", va="bottom", color=INK_SPLIT, fontsize=7.5)
    for lo, _ in list(bounds.values())[1:]:
        ax.axvline(lo, color=GRID_SPLIT, lw=1, zorder=0)
    cuts = [0] + [lo for lo, _ in list(bounds.values())[1:]] + [end]
    ax.set_xticks(cuts); ax.set_xticklabels([f"{v:.0f}" for v in cuts[:-1]] + [f"{end:.0f} mm"], color=INK2_SPLIT, fontsize=7.5)
    ax.set_xlim(-0.3 * end, 1.03 * end); ax.set_ylim(0.4, 3.6)
    ax.tick_params(length=0); [sp.set_visible(False) for sp in ax.spines.values()]; ax.set_yticks([])


def figure_split(good, bad, artery, out):
    fig = plt.figure(figsize=(12, 8), facecolor=SURF_SPLIT)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.2, 1], hspace=0.0, wspace=0.08)
    titles = {"good": "Good overlap: every segment with visual plaque\nholds a Medis contour",
              "bad": "Poor overlap: a segment with visual plaque\nholds no Medis contour"}
    for col, (kind, e) in enumerate((("good", good), ("bad", bad))):
        ax = fig.add_subplot(gs[0, col], projection="3d"); ax.set_facecolor(SURF_SPLIT)
        draw_3d(ax, e, artery)
        ax.set_title(f"{'AB'[col]}  {titles[kind]}", loc="left", fontsize=10, fontweight="bold", color=INK_SPLIT)
        ax = fig.add_subplot(gs[1, col]); ax.set_facecolor(SURF_SPLIT)
        draw_straight(ax, e, artery)
    handles = [Line2D([], [], color=INK2_SPLIT, lw=8, alpha=0.25, label="Medis contour"),
               Line2D([], [], color=MISMATCH, lw=8, alpha=0.35, label="visual plaque, no Medis contour")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURF_SPLIT)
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
    figure_split(found["good"], found["bad"], args.artery, out)
    print(f"good: tree {found['good']['pid']}, poor: tree {found['bad']['pid']} (keep on the server) -> {out}")



# ====================================================================================================
# command line
# ====================================================================================================

COMMANDS = {
    "extremes": main_extremes,
    "registration_explained": main_registration_explained,
    "split_figure": main_split_figure,
}
CHECKS = ("extremes",)  # the commands with a --check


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
