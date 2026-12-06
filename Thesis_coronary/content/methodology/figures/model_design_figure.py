"""Figure for Section sec:method-models (fig:method-models, 2026-11-23): the two association models on the tree.

    python Thesis_coronary/content/methodology/figures/model_design_figure.py

2026-12-06 (user: "make the statistical figure 6.5 using the image cas tree, so it looks more life like"): drawn on a
real tree instead of the made-up planar one (that version is in git). The tree is ImageCAS-X scan 195 (the public data
set in ~/Desktop/Speciale/ImageCAS-X_dataset), the tree of fig:intro-design and fig:method-overview, read and rendered
by Scan, render and draw_bifurcation of content/introduction/figures/intro_question_figures.py. No CGPS data.
Real: the centerlines and lumen surface, the segment boundaries (helpers.split), O, theta and the two diameters (thesis
code, through draw_bifurcation). Made up: the two plaques (surface vertices on one side of the artery painted in the
plaque colour), the grey band that marks the outcome, b_i and its lines.
Panels, left to right (no letters, as the feature figures):
- Bifurcation model: close-up of the LM bifurcation. The proximal LAD and proximal LCx in the proximal colour on a grey
  band that marks the one outcome per participant, the rest grey; theta at O, the two daughter diameters behind a as
  see-through cylinders, and a plaque on the outer wall of the proximal LAD beyond the diameters.
- Curvature model: the whole tree from 20 degrees RAO and 10 degrees caudal (VIEW), the LAD, LCx and RCA divided into
  proximal, mid and distal segments (series colours), the LM and side branches grey; a tick across each artery at the
  segment boundaries; thin lines join the middle of each of the nine segments to one participant intercept b_i, placed
  in the emptiest spot near the middle; a plaque all around the mid LAD (8 mm, thin in this view).
Writes model_design_figure.{pdf,png} next to this file.
"""
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "content" / "introduction" / "figures"))
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "setup"))
from figure_colours import INK, INK2, SERIES  # noqa: E402
from intro_question_figures import (NAMES, PMD, SCAN_ID, W, Scan, artery_direction, basis, draw_bifurcation,  # noqa: E402
                                    panel_box, project, render, view)


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


def darken(hex_, a=0.3):
    c = np.array(to_rgb(hex_))
    return tuple((1 - a) * c + a * np.array(to_rgb(INK)))


H = 2.75
PLAQUE = np.array(darken(SERIES[2], 0.5))  # the plaque edge colour of the other figures: the lit render lightens it
BAND = tint(INK2, 0.12)
# the whole tree from 20 degrees RAO, 10 degrees caudal (LPS), where scan 195 shows all three arteries at about 82% of
# their length; the 40-degree LAO view of fig:intro-design foreshortens its LAD to 54%
RAO, CAUD = np.radians(20), np.radians(10)
VIEW = basis(np.array([np.sin(RAO) * np.cos(CAUD), np.cos(RAO) * np.cos(CAUD), np.sin(CAUD)]), np.array([0.0, 0, 1]))


def plaque_colours(sc, vcol, artery, s0, s1, away):
    """vcol with the surface of artery between arc lengths s0 and s1 painted as plaque on the side that faces away
    (all around when away is None)."""
    *_, Y, s = sc.art[artery]
    _, i = cKDTree(Y).query(sc.V)
    t = np.gradient(Y, axis=0)[i]
    t /= np.linalg.norm(t, axis=1, keepdims=True)
    d = sc.V - Y[i]
    d -= (d * t).sum(1, keepdims=True) * t  # radial part
    on = np.array([p is not None and p[0] == artery for p in sc.vpart]) & (s[i] >= s0) & (s[i] <= s1)
    if away is not None:
        on &= d @ away > 0.25 * np.linalg.norm(d, axis=1)
    out = vcol.copy()
    out[on] = PLAQUE
    return out


def bifurcation_panel(fig, box, sc):
    (pm_l, *_, Yl, sl), (pm_c, *_, Yc, sx) = sc.art["LAD"], sc.art["CX"]
    ul, uc = artery_direction(Yl, sl), artery_direction(Yc, sx)
    away = -(uc - (uc @ ul) * ul)  # the outer wall of the LAD, away from the LCx
    vcol = sc.colours({("LAD", 0): PMD[0], ("CX", 0): PMD[0]})
    vcol = plaque_colours(sc, vcol, "LAD", 11.0, min(15.5, pm_l), away / np.linalg.norm(away))
    ax, B, O = draw_bifurcation(fig, box, H, sc, vcol=vcol)
    for Y, s, pm in ((Yl, sl, pm_l), (Yc, sx, pm_c)):  # the grey band under the two proximal segments: the outcome
        q, _ = project(B, Y[(s <= min(pm, 16.0))])
        ax.plot(q[:, 0], q[:, 1], color=BAND, lw=22, solid_capstyle="round", zorder=0.5)
    q, _ = project(B, Yl[np.searchsorted(sl, min(pm_l, 16.0)) - 1])
    ax.annotate("outcome", q[0], xytext=(4, -22), textcoords="offset points", ha="left", va="center", fontsize=8,
                color=INK2, zorder=9)
    for Y, s, other, lab in ((Yl, sl, Yc, r"$D_{\mathrm{LAD}}$"), (Yc, sx, Yl, r"$D_{\mathrm{LCx}}$")):
        p = Y[np.searchsorted(s, 7.5)]
        q, _ = project(B, np.r_[[p], [Y[np.searchsorted(s, 7.5) + 2]]])
        d = q[1] - q[0]
        nn = np.r_[-d[1], d[0]] / np.linalg.norm(d)
        if (project(B, other[np.searchsorted(s, 7.5)])[0][0] - q[0]) @ nn > 0:  # inside the angle: other side
            nn = -nn
        ax.annotate(lab, q[0], xytext=tuple(17 * nn), textcoords="offset points", ha="center", va="center",
                    fontsize=8, color=darken(SERIES[0], 0.5), zorder=9)


def curvature_panel(fig, box, sc):
    vcol = sc.colours({(a, j): PMD[j] for a in ("LAD", "CX", "RCA") for j in range(3)})
    pm, md, end, _, Y, s = sc.art["LAD"]
    B = VIEW
    vcol = plaque_colours(sc, vcol, "LAD", (pm + md) / 2 - 4, (pm + md) / 2 + 4, None)  # all around: the mid LAD is thin here
    xy, _ = project(B, sc.V)
    c = (xy.min(0) + xy.max(0)) / 2
    ax = view(fig, box, H, c, (xy.max(0) - xy.min(0)).max() / 2 * 1.04, bottom=0.02, top=0.02)
    render(ax, sc, vcol, B, lw=0.35)
    for a, txt in NAMES.items():  # each artery named beyond its end, as in fig:intro-design
        p = project(B, sc.art[a][4][-1])[0][0]
        d = (p - c) / np.linalg.norm(p - c)
        ax.annotate(txt, p, xytext=tuple(9 * d), textcoords="offset points", ha="center", va="center", color=INK2,
                    fontsize=8.5, zorder=9)
    mids = []
    for a in ("LAD", "CX", "RCA"):
        pm, md, end, _, Y, s = sc.art[a]
        for lo, hi in ((0, pm), (pm, md), (md, s[-1])):
            mids.append(Y[np.searchsorted(s, (lo + hi) / 2)])
        for b in (pm, md):  # a tick across the artery at each segment boundary
            i = int(np.searchsorted(s, b))
            q, _ = project(B, Y[max(i - 3, 0):i + 4])
            d = q[-1] - q[0]
            nn = np.r_[-d[1], d[0]] / np.linalg.norm(d)
            c = project(B, Y[i])[0][0]
            ax.plot(*np.array([c - 4.0 * nn, c + 4.0 * nn]).T, color=INK, lw=0.7, zorder=6)
    q, _ = project(B, np.array(mids))
    # b_i in the emptiest spot near the middle of the nine segments, away from every vessel
    g = np.stack(np.meshgrid(*[np.linspace(lo, hi, 60) for lo, hi in zip(q.min(0), q.max(0))]), -1).reshape(-1, 2)
    free = cKDTree(xy).query(g)[0] - 0.3 * np.linalg.norm(g - q.mean(0), axis=1)
    bi = g[np.argmax(free)]
    for m in q:
        ax.plot([bi[0], m[0]], [bi[1], m[1]], color=tint(INK2, 0.40), lw=0.5, zorder=0.5)
        ax.plot(*m, "o", ms=1.8, color=INK2, zorder=6)
    ax.plot(*bi, "o", ms=4.5, color=INK, mec="white", mew=0.6, zorder=7)
    ax.annotate(r"$b_i$", bi, xytext=(0, -9), textcoords="offset points", ha="center", va="center", fontsize=10,
                zorder=9)
    return ax


def main():
    sc = Scan(SCAN_ID)
    fig = plt.figure(figsize=(W, H))
    row = (0.02, 0.96)
    b1, b2 = (0.012, 0.43), (0.46, 0.528)
    for b in (b1, b2):
        panel_box(fig, (*b, *row), H)
    bifurcation_panel(fig, (*b1, *row), sc)
    ax = curvature_panel(fig, (*b2, *row), sc)
    lx, ly = ax.get_xlim(), ax.get_ylim()
    for j, lab in enumerate(("proximal", "mid", "distal")):
        x = lx[0] + 0.04 * (lx[1] - lx[0])
        y = ly[1] - (0.08 + 0.065 * j) * (ly[1] - ly[0])  # top left, the free corner
        ax.plot([x, x + 0.05 * (lx[1] - lx[0])], [y, y], color=PMD[j], lw=2.0, solid_capstyle="butt")
        ax.text(x + 0.065 * (lx[1] - lx[0]), y, lab, ha="left", va="center", fontsize=7.5, color=INK2)
    out = HERE / "model_design_figure"
    fig.savefig(f"{out}.pdf", dpi=300)
    fig.savefig(f"{out}.png", dpi=200)
    plt.close(fig)
    print(f"wrote {out.name}.{{pdf,png}}")


if __name__ == "__main__":
    main()
