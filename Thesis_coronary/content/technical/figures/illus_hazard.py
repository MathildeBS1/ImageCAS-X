"""Illustration: proportional hazards and the area under the hazard (replaces
illus_proportional_hazard.py and illus_hazard_area.py, user 2026-11-25).
Three baseline hazards h_0(t) with different shapes but the same area A on [0, T]. In each,
h_A = h_0 exp(beta x_A) and h_B = h_0 exp(beta x_B) follow the shape of h_0 (top), and their ratio
is constant in time (middle). Made-up curves.
2026-11-26: the bottom row (H_0 rising at a different pace to the same A at T, with a level line across
the columns) dropped for a smaller figure (user); the previous version is in git history.
2026-11-26: height 3.05 -> 2.65 in so the figure fits under eq:tech-cumhaz (user); the h_A, h_B, h_0 labels
moved from the middle peak (too close at this height) to where the curves start in the first column.
2026-11-26: the shaded area A dropped (user); the area under the hazard now has its own figure,
illus_cumulative_risk.py.
Colours from figure_colours.py (the active scheme): h_A deep purple, h_B pink, h_0 grey dashed, the
ratio line yellow (user 2026-11-26)."""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[2] / "setup"))
from figure_colours import ROLES as C, SERIES, PALETTE  # noqa: E402

mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False,
    "font.size": 10, "text.color": C["text"], "pdf.fonttype": 42,
})


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


W, H = 6.3, 2.65
fig = plt.figure(figsize=(W, H))
L, R, GAP = 0.015, 0.985, 0.02
pw = (R - L - 2 * GAP) / 3
PB, PT = 0.012, 0.988
bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)

AX = dict(arrowstyle="-|>,head_length=0.55,head_width=0.16", lw=0.6,
          color=C["text"], shrinkA=0, shrinkB=0)
DASH = (0, (3, 2.5))


def bare(ax):
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])
    ax.patch.set_alpha(0)
    ax.annotate("", xy=(1, 0), xytext=(0, 0), xycoords="axes fraction", arrowprops=AX)
    ax.annotate("", xy=(0, 1), xytext=(0, 0), xycoords="axes fraction", arrowprops=AX)
    ax.text(1.0, -0.05, r"$t$", transform=ax.transAxes, ha="center", va="top")


T, A0 = 1.0, 0.30                                  # horizon and common baseline area
t = np.linspace(0, T, 400)
shapes = [
    0.12 + 1.6 * np.exp(-4.0 * t),                                                 # decreasing
    0.05 + np.exp(-((t - 0.40) / 0.22) ** 2),                                      # single peak
    0.20 + 0.55 * np.exp(-((t - 0.15) / 0.08) ** 2)
         + 0.80 * np.exp(-((t - 0.52) / 0.10) ** 2)
         + 0.45 * np.exp(-((t - 0.85) / 0.06) ** 2),                               # several peaks
]


def cumint(y):
    return np.concatenate([[0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(t))])


h0s = [s * A0 / cumint(s)[-1] for s in shapes]     # rescale: area on [0, T] equals A0
rA, rB = 2.0, 1.45                                 # exp(beta x_A), exp(beta x_B): same in every column
hA_col, hB_col, h0_col = PALETTE[5], SERIES[1], C["neutral"]
ratio_col = SERIES[0]                              # yellow
XMAX = 1.22 * T
HMAX = 1.10 * rA * max(h.max() for h in h0s)

TOP = (0.395, 0.540)                               # axes bottom, height (figure fraction)
MID = (0.115, 0.160)

for k, h0 in enumerate(h0s):
    x0 = L + k * (pw + GAP)
    bg.add_patch(FancyBboxPatch((x0, PB), pw, PT - PB, transform=fig.transFigure,
                 boxstyle="round,pad=0,rounding_size=0.02", fc=tint(C["neutral"], 0.08),
                 ec=tint(C["neutral"], 0.30), lw=0.8, mutation_aspect=W / H))
    axl, axw = x0 + 0.045, pw - 0.045 - 0.04
    curves = [(h0, h0_col, 1.1, DASH, r"$h_0$"), (rB * h0, hB_col, 1.5, "-", r"$h_B$"),
              (rA * h0, hA_col, 1.5, "-", r"$h_A$")]

    # top: hazards; same shape
    ax = fig.add_axes([axl, TOP[0], axw, TOP[1]])
    bare(ax); ax.set_xlim(0, XMAX); ax.set_ylim(0, HMAX)
    ax.text(T, -0.05 * HMAX, r"$T$", ha="center", va="top")
    for y, c, lw, ls, _ in curves:
        ax.plot(t, y, color=c, lw=lw, ls=ls, zorder=3)
    if k == 0:                                     # labels where the curves start, left of the axis
        for y, c, _, _, s in curves:
            ax.text(-0.02 * XMAX, y[0], s, color=c if c != h0_col else C["text2"],
                    ha="right", va="center")
    if k == 0:
        ax.text(0.04, 1.0, r"$h(t)$", transform=ax.transAxes, ha="left", va="center")

    # middle: the ratio, constant in time
    ax = fig.add_axes([axl, MID[0], axw, MID[1]])
    bare(ax); ax.set_xlim(0, XMAX); ax.set_ylim(0, 1.0)
    ax.plot([0, T], [0.5, 0.5], color=ratio_col, lw=1.5)
    if k == 0:
        ax.text(0.04, 1.05, r"$h_A/h_B$", transform=ax.transAxes, ha="left", va="center")

fig.savefig(OUT / "03_illus_hazard.pdf")
