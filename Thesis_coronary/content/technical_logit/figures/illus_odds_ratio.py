"""Logit version (technical_logit/, 2026-11-28). Illustration of the odds ratio: two units that differ by one in
x_k (others fixed) have log odds a constant beta_k apart along any other covariate x (left). On the risk scale the
same odds ratio exp(beta_k) = 1.5 raises a low risk almost in proportion (0.05 -> 0.073, risk ratio 1.46) and a
common risk much less (0.40 -> 0.50, risk ratio 1.25) (right). Made-up numbers. Style and helpers as
technical/figures/illus_link_function.py; colours from figure_colours.py (the active scheme)."""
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


W, H = 6.3, 2.2
fig = plt.figure(figsize=(W, H))
L, R, GAP = 0.015, 0.985, 0.03
pw = (R - L - GAP) / 2
PB, PT = 0.015, 0.985
bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)

AX = dict(arrowstyle="-|>,head_length=0.55,head_width=0.16", lw=0.6,
          color=C["text"], shrinkA=0, shrinkB=0)
DASH = (0, (3, 2.5))


def panel(k):
    x0 = L + k * (pw + GAP)
    bg.add_patch(FancyBboxPatch((x0, PB), pw, PT - PB, transform=fig.transFigure,
                 boxstyle="round,pad=0,rounding_size=0.025", fc=tint(C["neutral"], 0.08),
                 ec=tint(C["neutral"], 0.30), lw=0.8, mutation_aspect=W / H))
    h = PT - PB
    return fig.add_axes([x0 + 0.06, PB + 0.13 * h, pw - 0.06 - 0.03, 0.70 * h])


def bare(ax):
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])
    ax.patch.set_alpha(0)
    ax.annotate("", xy=(1, 0), xytext=(0, 0), xycoords="axes fraction", arrowprops=AX)
    ax.annotate("", xy=(0, 1), xytext=(0, 0), xycoords="axes fraction", arrowprops=AX)


def guide(ax, xs, ys):
    ax.plot(xs, ys, ls=DASH, lw=0.6, color=C["text2"], zorder=1)


expit = lambda e: 1 / (1 + np.exp(-e))
logit = lambda p: np.log(p / (1 - p))
OR = 1.5
beta = np.log(OR)
lo, hi = 0.05, 0.40                         # the two baseline risks marked on the right
A, B = C["neutral"], C["main"]              # x_k = 0 (reference), x_k = 1
x0_, x1_ = 0.0, 10.0                        # the other covariate x, arbitrary units
e_lo, e_hi = logit(lo), logit(hi)
slope = (e_hi - e_lo) / 6.0                 # the reference line passes logit 0.05 at x = 2 and logit 0.40 at x = 8
ref = lambda x: e_lo + slope * (x - 2.0)
xs = np.linspace(x0_, x1_, 300)

# ---------- left: log odds, two parallel lines beta_k apart ----------
ax = panel(0)
bare(ax)
ax.set_xlim(x0_, x1_ + 0.4); ax.set_ylim(ref(x0_) - 0.2, ref(x1_) + beta + 0.5)
ax.plot(xs, ref(xs), color=A, lw=1.5)
ax.plot(xs, ref(xs) + beta, color=B, lw=1.5)
for xm in (2.0, 8.0):
    ax.annotate("", xy=(xm, ref(xm) + beta), xytext=(xm, ref(xm)),
                arrowprops=dict(AX, arrowstyle="<|-|>,head_length=0.4,head_width=0.12", color=B, lw=0.8))
    ax.text(xm - 0.25, ref(xm) + beta / 2, r"$\beta_k$", ha="right", va="center", fontsize=9)
ax.text(0.035, 1.0, "log odds", transform=ax.transAxes, ha="left", va="center", fontsize=9)
ax.text(1.0, -0.05, r"$x$", transform=ax.transAxes, ha="center", va="top")
ax.text(4.6, ref(4.6) + beta + 0.15, r"$x_k = 1$", ha="right", va="bottom", fontsize=8.5, color=darken(B))
ax.text(5.4, ref(5.4) - 0.15, r"$x_k = 0$", ha="left", va="top", fontsize=8.5, color=darken(A))

# ---------- right: risk, the same odds ratio gives different risk ratios ----------
ax = panel(1)
bare(ax)
ax.set_xlim(x0_, x1_ + 0.4); ax.set_ylim(0, 0.75)
ax.plot(xs, expit(ref(xs)), color=A, lw=1.5)
ax.plot(xs, expit(ref(xs) + beta), color=B, lw=1.5)
for xm, p0 in ((2.0, lo), (8.0, hi)):
    p1 = expit(logit(p0) + beta)
    guide(ax, [xm, xm], [0, p1])
    ax.plot([xm], [p0], "o", ms=4.5, color=A, mec="white", mew=0.8, zorder=5)
    ax.plot([xm], [p1], "o", ms=4.5, color=B, mec="white", mew=0.8, zorder=5)
    lab = f"{p1:.3f}" if p1 < 0.1 else f"{p1:.2f}"
    ax.text(xm - 0.4, p1 + 0.10, f"{p0:.2f}" + r"$\,\to\,$" + lab, ha="right", va="bottom", fontsize=8.5)
    ax.text(xm - 0.4, p1 + 0.04, f"risk ratio {p1 / p0:.2f}", ha="right", va="bottom", fontsize=8,
            color=C["text2"])
ax.text(0.035, 1.0, r"$p$", transform=ax.transAxes, ha="left", va="center")
ax.text(1.0, -0.05, r"$x$", transform=ax.transAxes, ha="center", va="top")

FY = PT - 0.06
fig.text(L + pw / 2, FY, r"log odds $= \eta$", ha="center", va="center", fontsize=9.5)
fig.text(L + pw + GAP + pw / 2, FY, rf"odds ratio $e^{{\beta_k}} = {OR}$ at every $x$",
         ha="center", va="center", fontsize=9.5)

fig.savefig(OUT / "02_odds_ratio.pdf")
