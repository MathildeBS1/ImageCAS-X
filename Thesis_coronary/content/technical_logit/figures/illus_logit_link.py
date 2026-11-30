"""Logit version (technical_logit/, 2026-11-28), copied from technical/figures/illus_link_function.py. Illustration: linear predictor eta (unbounded) -> mean mu = g^{-1}(eta) in (0, 1),
with the logit inverse link p = 1 / (1 + exp(-eta)) (symmetric about eta = 0). Made-up observations in both panels: continuous
values scattered around the line (left, as in linear regression) and 0/1 outcomes (right).
Colours from figure_colours.py (the active scheme)."""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[2] / "setup"))
from figure_colours import ROLES as C  # noqa: E402

mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False,
    "font.size": 10, "text.color": C["text"], "pdf.fonttype": 42,
})


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


def darken(hex_, a=0.3):
    c = np.array(to_rgb(hex_))
    return tuple((1 - a) * c + a * np.array(to_rgb(C["text"])))


rng = np.random.default_rng(7)
W, H = 6.3, 1.45
fig = plt.figure(figsize=(W, H))
L, R, GAP = 0.015, 0.985, 0.13             # wide gap holds the g^{-1} arrow
pw = (R - L - GAP) / 2
PB, PT = 0.015, 0.985
bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)


def panel_box(x0, col):
    bg.add_patch(FancyBboxPatch((x0, PB), pw, PT - PB, transform=fig.transFigure,
                 boxstyle="round,pad=0,rounding_size=0.02", fc=tint(col, 0.10),
                 ec=tint(col, 0.30), lw=0.8, mutation_aspect=W / H))


AX = dict(arrowstyle="-|>,head_length=0.55,head_width=0.16", lw=0.6,
          color=C["text"], shrinkA=0, shrinkB=0)
AX2 = dict(AX, arrowstyle="<|-|>,head_length=0.55,head_width=0.16")


def bare(ax):
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])
    ax.patch.set_alpha(0)


def arrow(ax, p0, p1, both=False):
    ax.annotate("", xy=p1, xytext=p0, xycoords="axes fraction",
                arrowprops=AX2 if both else AX)


def guide(ax, xs, ys):
    ax.plot(xs, ys, ls=(0, (3, 2.5)), lw=0.6, color=C["text2"], zorder=1)


AXB, AXH = PB + 0.09, PT - PB - 0.17      # axes bottom/height (room for the axis labels)


def put(ax, x, y, s, **kw):
    ax.text(x, y, s, transform=ax.transAxes, **kw)


# ---------- left: linear predictor, unbounded ----------
col = C["main"]
panel_box(L, col)
ax = fig.add_axes([L + 0.05, AXB, pw - 0.075, AXH])
bare(ax); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
arrow(ax, (0, 0), (0, 1), both=True)                 # eta axis: unbounded
arrow(ax, (0, 0.5), (1, 0.5))                        # covariate axis at eta = 0
line = lambda x: 0.5 + 0.95 * (x - 0.45)
xx = np.array([0.03, 0.92])
ax.plot(xx, line(xx), color=col, lw=1.5, zorder=3)
xo = rng.uniform(0.20, xx[1], 40)                       # observations scattered around the line
yo = np.clip(line(xo) + rng.normal(0, 0.08, xo.size), 0.10, 0.92)
ax.scatter(xo, yo, s=10, color=col, alpha=0.6, lw=0, zorder=2)
xi = 0.66; ei = line(xi)
guide(ax, [xi, xi], [0.5, ei]); guide(ax, [0, xi], [ei, ei])
ax.plot([xi], [ei], "o", ms=3.2, color=col, zorder=4)
put(ax, -0.04, 1.0, r"$\eta$", ha="right", va="center")
put(ax, 0.035, 0.95, r"$\infty$", ha="left", va="center")
put(ax, 0.035, 0.05, r"$-\infty$", ha="left", va="center")
put(ax, -0.04, ei, r"$\eta_i$", ha="right", va="center")
put(ax, xi, 0.47, r"$x_{ik}$", ha="center", va="top")

# ---------- centre: inverse link ----------
xa0, xa1 = L + pw + 0.015, L + pw + GAP - 0.015
ya = AXB + AXH / 2
bg.annotate("", xy=(xa1, ya), xytext=(xa0, ya), xycoords="figure fraction",
            arrowprops=dict(AX, lw=0.8))
fig.text((xa0 + xa1) / 2, ya + 0.03, r"$g^{-1}$", ha="center", va="bottom", fontsize=11)

# ---------- right: mean, bounded in (0, 1) ----------
col = C["second"]; dcol = darken(col)
x0r = L + pw + GAP
panel_box(x0r, col)
ax = fig.add_axes([x0r + 0.05, AXB, pw - 0.075, AXH])
bare(ax)
e0, e1 = -4.4, 4.4
ax.set_xlim(e0, e1); ax.set_ylim(-0.08, 1.20)
arrow(ax, (0, 0), (0, 1))
arrow(ax, (0, 0), (1, 0))
for yv in (0, 1):
    guide(ax, [e0, e1], [yv, yv])
cl = lambda e: 1 / (1 + np.exp(-e))
eta = np.linspace(e0 + 0.08, e1 - 0.05, 400)
ax.plot(eta, cl(eta), color=dcol, lw=1.5, zorder=3)
eo = rng.uniform(e0 + 0.15, e1 - 0.1, 70)            # observations: y = 1 with risk g^{-1}(eta)
yo = (rng.uniform(size=eo.size) < cl(eo)).astype(float)
ax.scatter(eo, yo, s=10, color=dcol, alpha=0.6, lw=0, zorder=2, clip_on=False)
eti = 0.9; mi = cl(eti)                              # the same eta_i, carried across
guide(ax, [eti, eti], [-0.08, mi]); guide(ax, [e0, eti], [mi, mi])
ax.plot([eti], [mi], "o", ms=3.2, color=dcol, zorder=4)
fx = lambda e: (e - e0) / (e1 - e0)
fy = lambda m: (m + 0.08) / 1.28
put(ax, -0.04, 1.0, r"$p$", ha="right", va="center")
put(ax, -0.04, fy(0), r"$0$", ha="right", va="center")
put(ax, -0.04, fy(1), r"$1$", ha="right", va="center")
put(ax, -0.04, fy(mi), r"$p_i$", ha="right", va="center")
put(ax, 0.015, -0.04, r"$-\infty$", ha="left", va="top")
put(ax, 0.985, -0.04, r"$\infty$", ha="right", va="top")
put(ax, fx(eti), -0.04, r"$\eta_i$", ha="center", va="top")
put(ax, 0.35, -0.04, r"$\eta$", ha="center", va="top")

fig.savefig(OUT / "01_logit_link.pdf")
