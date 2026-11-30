"""Figure for Section sec:method-added-value (fig:method-evaluation; first 2026-11-23, redrawn 2026-11-30 as a
cross-validation diagram after Fig. S4 of the user's bachelor article, then in the style of the other Methods
figures on 2026-11-30).

    python Thesis_coronary/content/methodology/figures/model_evaluation_figure.py

Schematic, no data. 10-fold cross-validation divided by participant: one row per fold, the participants divided
into ten groups (columns), the held-out group of each fold coloured. Arrows gather the held-out risks of the ten
folds into one column, which a bracket points to the outcome. Few words on purpose (user, 2026-11-30): the measures,
the 50 repeats and the colours are in the caption only, no legend. One rounded panel at the scale of the earlier
6.3 in version (so narrower now), included at its natural size; fonts and colours as model_design_figure.py
(colours from figure_colours.py). Writes
model_evaluation_figure.{pdf,png} next to this file.
"""
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch, Rectangle

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "setup"))
from figure_colours import INK, INK2, MUTED, PALETTE  # noqa: E402

HELD = PALETTE[3]  # purple, as angle_steps_figure.py

mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False, "axes.formatter.use_mathtext": True,
    "font.size": 10, "text.color": INK, "pdf.fonttype": 42,
})


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


FIT = tint(MUTED, 0.28)
LINE = dict(color=INK2, lw=0.6)
ARROW = dict(arrowstyle="-|>,head_length=0.35,head_width=0.18", color=INK2, lw=0.6, shrinkA=0, shrinkB=0)
K = 10
BW, BH, GX, GY = 1.0, 0.52, 0.08, 0.20  # block width and height, gaps between blocks and between rows
ROW = BH + GY
GRID_W = K * BW + (K - 1) * GX
COL_X = GRID_W + 1.5  # the column of held-out risks


def yrow(r):  # bottom of row r (fold r + 1 at the top)
    return (K - 1 - r) * ROW


TOP = yrow(0) + BH
YLO = yrow(K - 1)
XB = COL_X + BW + 0.3  # the bracket around the held-out column
XM = XB + 1.05  # the "outcome" label
X0, X1, Y0, Y1 = -1.4, XM + 2.3, -0.35, TOP + 1.25

# ---------------------------------------------------------------- layout
SCALE = 6.3 / 25.72  # inches per unit, as when the figure was 6.3 in wide, so blocks and fonts keep their size
W = SCALE * (X1 - X0)
H = W * (Y1 - Y0) / (X1 - X0) + 0.12
fig = plt.figure(figsize=(W, H))
bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)
L, R, PB, PT = 0.015, 0.985, 0.02, 0.98
bg.add_patch(FancyBboxPatch((L, PB), R - L, PT - PB, transform=fig.transFigure,
             boxstyle="round,pad=0,rounding_size=0.02", fc=tint(MUTED, 0.08),
             ec=tint(MUTED, 0.30), lw=0.8, mutation_aspect=W / H))
ax = fig.add_axes([L + 0.01, PB + 0.02, R - L - 0.02, PT - PB - 0.04])
ax.set_axis_off()
ax.set_xlim(X0, X1)
ax.set_ylim(Y0, Y1)
ax.set_aspect("equal")

# ---------------------------------------------------------------- the grid: fold r holds out group r
for r in range(K):
    for k in range(K):
        ax.add_patch(Rectangle((k * (BW + GX), yrow(r)), BW, BH, fc=HELD if k == r else FIT, ec="none"))
    ax.text(-0.3, yrow(r) + BH / 2, f"{r + 1}", ha="right", va="center", fontsize=8, color=INK2)
for k in range(K):
    ax.text(k * (BW + GX) + BW / 2, TOP + 0.15, f"{k + 1}", ha="center", va="bottom", fontsize=8, color=INK2)
ax.text(-0.3, TOP + 0.15, "fold", ha="right", va="bottom", fontsize=8, color=MUTED)
ax.text(GRID_W / 2, TOP + 0.75, "group", ha="center", va="bottom", fontsize=9, color=INK2)

# ---------------------------------------------------------------- held-out risks of each fold, gathered
for r in range(K):
    yc = yrow(r) + BH / 2
    ax.annotate("", xy=(COL_X - 0.15, yc), xytext=(GRID_W + 0.2, yc), arrowprops=ARROW)
    ax.add_patch(Rectangle((COL_X, yrow(r)), BW, BH, fc=HELD, ec="none"))
ax.text(COL_X + BW / 2, TOP + 0.75, "held out", ha="center", va="bottom", fontsize=9, color=INK2)

# ---------------------------------------------------------------- bracket to the outcome
ax.plot([XB - 0.15, XB, XB, XB - 0.15], [YLO, YLO, TOP, TOP], **LINE)
ym = (YLO + TOP) / 2
ax.annotate("", xy=(XM - 0.25, ym), xytext=(XB, ym), arrowprops=ARROW)
ax.text(XM, ym, "outcome", ha="left", va="center", fontsize=8, color=INK2)

out = Path(__file__).with_suffix("")
fig.savefig(f"{out}.pdf")
fig.savefig(f"{out}.png", dpi=200)
