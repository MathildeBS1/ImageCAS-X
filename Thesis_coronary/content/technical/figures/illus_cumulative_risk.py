"""Illustration: from the hazard to the risk for one unit i (user 2026-11-26).
The hazard h_i(t) with the area up to T shaded (left) is integrated to the cumulative hazard
H_i(t) (middle), which gives the risk 1 - exp(-H_i(t)) (right), reaching p_i at T.
Made-up curve. Colours: the three thesis series colours of figure_colours.py, one per quantity: h_i
purple, H_i pink, the risk yellow; the area under h_i up to T grey (user 2026-11-26)."""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[2] / "setup"))
from figure_colours import ROLES as C, SERIES, GRID  # noqa: E402

mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False,
    "font.size": 10, "text.color": C["text"], "pdf.fonttype": 42,
})


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


W, H = 6.3, 1.9
fig = plt.figure(figsize=(W, H))
L, R, GAP = 0.015, 0.985, 0.11                     # wide gaps hold the arrows
pw = (R - L - 2 * GAP) / 3
PB, PT = 0.02, 0.98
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


def guide(ax, xs, ys):
    ax.plot(xs, ys, ls=DASH, lw=0.6, color=C["text2"], zorder=1)


T, HT = 1.0, 0.9                                   # horizon and H_i(T), so p_i = 1 - exp(-0.9) = 0.59
XMAX = 1.22 * T
t = np.linspace(0, 1.12 * T, 450)
shape = 0.15 + np.exp(-((t - 0.35) / 0.25) ** 2)


def cumint(y):
    return np.concatenate([[0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(t))])


iT = np.searchsorted(t, T)
h = shape * HT / cumint(shape)[iT]                 # rescale: area on [0, T] equals HT
Hc = cumint(h)
p = 1 - np.exp(-Hc)
pT = 1 - np.exp(-HT)
haz_col, cum_col, risk_col = SERIES[2], SERIES[1], SERIES[0]   # the thesis series: purple, pink, yellow

AXB, AXH = 0.13, 0.74                              # axes bottom, height (figure fraction)
panels = [
    (h, 1.15 * h.max(), r"$h_i(t)$"),
    (Hc, 1.25 * Hc.max(), r"$H_i(t)$"),
    (p, 1.15, r"$p$"),
]
for k, (y, ymax, lab) in enumerate(panels):
    x0 = L + k * (pw + GAP)
    bg.add_patch(FancyBboxPatch((x0, PB), pw, PT - PB, transform=fig.transFigure,
                 boxstyle="round,pad=0,rounding_size=0.02", fc=tint(C["neutral"], 0.08),
                 ec=tint(C["neutral"], 0.30), lw=0.8, mutation_aspect=W / H))
    ax = fig.add_axes([x0 + 0.045, AXB, pw - 0.045 - 0.03, AXH])
    bare(ax); ax.set_xlim(0, XMAX); ax.set_ylim(0, ymax)
    ax.text(0.04, 1.0, lab, transform=ax.transAxes, ha="left", va="center")
    ax.text(T, -0.05 * ymax, r"$T$", ha="center", va="top")
    if k == 0:                                     # the area up to T
        ax.fill_between(t[:iT + 1], 0, h[:iT + 1], color=GRID, lw=0, zorder=0)
        ax.plot(t, h, color=haz_col, lw=1.5, zorder=3)
        guide(ax, [T, T], [0, h[iT]])
    elif k == 1:                                   # H_i(T) is that area
        ax.plot(t, Hc, color=cum_col, lw=1.5, zorder=3)
        guide(ax, [T, T], [0, HT])
        ax.plot([0, T], [HT, HT], ls=DASH, lw=0.8, color=cum_col, zorder=1)
        ax.plot([T], [HT], "o", ms=3.2, color=cum_col, zorder=4)
        ax.text(T - 0.03 * XMAX, HT + 0.05 * ymax, r"$H_i(T)$", ha="right", va="bottom")
    else:                                          # the risk, reaching p_i at T
        guide(ax, [0, XMAX], [1, 1])
        ax.text(-0.02 * XMAX, 1, r"$1$", ha="right", va="center")
        ax.plot(t, p, color=risk_col, lw=1.5, zorder=3)
        guide(ax, [T, T], [0, pT]); guide(ax, [0, T], [pT, pT])
        ax.plot([T], [pT], "o", ms=3.2, color=risk_col, zorder=4)
        ax.text(-0.02 * XMAX, pT, r"$p_i$", ha="right", va="center")

# arrows between the panels: integrate, then 1 - exp(-H)
ya = AXB + AXH / 2
for k, s in enumerate([r"$\int_0^t h_i$", r"$1 - \exp(-H)$"]):
    xa0 = L + (k + 1) * pw + k * GAP + 0.008
    xa1 = xa0 + GAP - 0.016
    bg.annotate("", xy=(xa1, ya), xytext=(xa0, ya), xycoords="figure fraction",
                arrowprops=dict(AX, lw=0.8))
    fig.text((xa0 + xa1) / 2, ya + 0.04, s, ha="center", va="bottom", fontsize=8.5)

fig.savefig(OUT / "04_illus_cumulative_risk.pdf")
