"""Figure for Appendix sec:app-split (fig:app-segments): the landmark rule that divides each artery into segments.

    python Thesis_coronary/content/appendix/figures/segment_landmarks_figure.py

2026-12-07 (user: "keep the rules simple to explain. add some figures in the style that visualises each common
rule"; plan virtual-noodling-fog): the main rule of each artery, one panel per artery, on made-up planar arteries.
2026-12-16 (user: "changes the figure of the landmark location to look like a real artery like the rest of the
thesis"; plan scalable-weaving-kazoo): drawn on the real tree of fig:intro-design and fig:method-models, ImageCAS-X
scan 195 (the public data set in ~/Desktop/Speciale/ImageCAS-X_dataset), read and rendered by Scan and render of
content/introduction/figures/intro_question_figures.py. No CGPS data. The made-up version is in git history.
Real: the centerlines, the lumen surface, the side-branch labels of the scan and the boundaries, placed by the thesis
code (helpers.split, landmark rule). In this scan, D1 and D2 set the LAD boundaries; OM1 sets the LCx proximal-mid
boundary, and with no second OM the mid-distal boundary lies half way from OM1 to the distal end; the PDA origin ends
the RCA and the acute margin lies at 0.67 of the distance to it.
Panels, left to right: LAD, LCx, RCA, each seen face-on (the plane of its own centerline) and zoomed on it; its
segments in the proximal, mid and distal colours, everything else grey; a tick across the artery at each boundary;
the landmark named beside it. Writes segment_landmarks_figure.{pdf,png} next to this file.
"""
import sys
from collections import Counter
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "content" / "introduction" / "figures"))
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "setup"))
from figure_colours import INK, INK2  # noqa: E402
from intro_question_figures import PMD, SCAN_ID, W, Scan, basis, panel_box, project, render, view  # noqa: E402

H = 2.6


def face_on(Y):
    """A view basis looking at the plane that fits the centerline Y best, from the front (LPS: +y is posterior), with
    the head (+z) up as far as the plane allows."""
    c = Y - Y.mean(0)
    f = np.linalg.svd(c, full_matrices=False)[2][2]
    if f[1] < 0:
        f = -f
    up = np.array([0.0, 0, 1]) - f[2] * f
    return basis(f, up / np.linalg.norm(up))


def branch_starts(sc):
    """{label: (first point, a point 8 mm along)} of each labelled side branch of the scan."""
    out = {}
    for P, lab in sc.tree:
        name = Counter(l for l in lab if l).most_common(1)[0][0] if any(lab) else ""
        if name in ("d1", "d2", "om1", "om2", "pda"):
            d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
            out[name] = (P[0], P[min(np.searchsorted(d, 8.0), len(P) - 1)])
    return out


def tick(ax, B, Y, s, at, half=3.2):
    """A short line across the projected artery at arc length at; returns the point and the unit normal."""
    i = int(np.clip(np.searchsorted(s, at), 1, len(s) - 2))
    q, _ = project(B, Y[max(i - 3, 0):i + 4])
    d = q[-1] - q[0]
    nn = np.r_[-d[1], d[0]] / np.linalg.norm(d)
    c = project(B, Y[i])[0][0]
    ax.plot(*np.array([c - half * nn, c + half * nn]).T, color=INK, lw=0.9, solid_capstyle="round", zorder=6)
    return c, nn


def note(ax, xy, off, text, ha="center", colour=INK2, size=8):
    ax.annotate(text, xy, xytext=off, textcoords="offset points", ha=ha, va="center", fontsize=size, color=colour,
                zorder=9, path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])  # legible over a branch


def panel(fig, box, sc, artery, starts):
    pm, md, end, _, Y, s = sc.art[artery]
    B = face_on(Y[s <= end])
    vcol = sc.colours({(artery, j): PMD[j] for j in range(3)})
    q, _ = project(B, Y[s <= end])
    c = (q.min(0) + q.max(0)) / 2
    ax = view(fig, box, H, c, (q.max(0) - q.min(0)).max() / 2 * 1.18, bottom=0.02, top=0.02)
    render(ax, sc, vcol, B, lw=0.35)
    lim = (ax.get_xlim(), ax.get_ylim())

    def away(p, nn):  # the side of the tick that points away from the middle of the panel
        return nn if (p - c) @ nn >= 0 else -nn

    start = project(B, Y[0])[0][0]
    ax.plot(*start, "o", ms=3.2, color=INK, mec="white", mew=0.5, zorder=7)
    if artery == "RCA":
        note(ax, start, (0, 8), "ostium")
    else:
        note(ax, start, (-7, 4), r"$O$", colour=INK, size=10)
    for at, name in zip((pm, md), {"LAD": ("D1", "D2"), "CX": ("OM1", None), "RCA": (None, None)}[artery]):
        p, nn = tick(ax, B, Y, s, at)
        if name and name.lower() in starts:  # the branch named 8 mm along it, where it is clear of the artery
            b = project(B, starts[name.lower()][1])[0][0]
            note(ax, b, tuple(13 * (b - p) / np.linalg.norm(b - p)), name)
    if artery == "CX":
        p, nn = tick(ax, B, Y, s, md)
        note(ax, p, tuple(14 * away(p, nn)), "half way\nto the end", ha="center", size=7.5)
    if artery == "RCA":
        for at, txt in ((pm, "half way to the\nacute margin"), (md, "acute margin")):
            p, nn = tick(ax, B, Y, s, at)
            note(ax, p, tuple(24 * away(p, nn)), txt, size=7.5)
        p, nn = tick(ax, B, Y, s, end)
        b = project(B, starts["pda"][1])[0][0]
        note(ax, b, tuple(8 * (b - p) / np.linalg.norm(b - p)), "PDA")
    tip = project(B, Y[np.searchsorted(s, end) - 1])[0][0]
    off = (-16, -11) if artery == "RCA" else tuple(11 * (tip - c) / np.linalg.norm(tip - c))  # RCA: clear of the PDA
    note(ax, tip, off, {"LAD": "LAD", "CX": "LCx", "RCA": "RCA"}[artery], colour=INK, size=9)
    ax.set_xlim(*lim[0]); ax.set_ylim(*lim[1])
    return ax


def main():
    sc = Scan(SCAN_ID)
    starts = branch_starts(sc)
    fig = plt.figure(figsize=(W, H))
    y0, h = 0.11, 0.87
    widths = (0.317, 0.317, 0.317)
    x = 0.012
    for a, w in zip(("LAD", "CX", "RCA"), widths):
        panel_box(fig, (x, w, y0, h), H)
        panel(fig, (x, w, y0, h), sc, a, starts)
        x += w + 0.0055
    lg = fig.add_axes([0, 0, 1, 0.09])
    lg.set_axis_off(); lg.set_xlim(0, 1); lg.set_ylim(0, 1)
    for j, lab in enumerate(("proximal", "mid", "distal")):
        x0 = 0.33 + 0.13 * j
        lg.plot([x0, x0 + 0.035], [0.5, 0.5], color=PMD[j], lw=3.0, solid_capstyle="butt")
        lg.text(x0 + 0.045, 0.5, lab, ha="left", va="center", fontsize=7.5, color=INK2)
    out = HERE / "segment_landmarks_figure"
    fig.savefig(f"{out}.pdf", dpi=300)
    fig.savefig(f"{out}.png", dpi=200)
    plt.close(fig)
    print(f"wrote {out.name}.{{pdf,png}}")


if __name__ == "__main__":
    main()
