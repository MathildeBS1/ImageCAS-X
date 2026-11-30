"""Logit version (technical_logit/, 2026-11-28). Illustration of exposure in a logistic model: the risk of an event
by the end of follow-up rises with the follow-up time E and is higher for a unit with more at risk, here a long
against a short segment (left). The two exposures enter as log E and log L with estimated coefficients, so on the
log-odds scale against log E the two units are parallel lines (right): the odds ratio between them is the same
whatever the follow-up, which is the assumption of the model. Made-up coefficients:
    logit p = b0 + gE log E + gL log L,  b0 = -5.6, gE = 1.4, gL = 0.8, L = 10 and 30 (mm), E = 1 to 12.
Style and helpers as technical/figures/illus_link_function.py; colours from figure_colours.py."""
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
b0, gE, gL = -5.6, 1.4, 0.8
units = [(10.0, C["neutral"], "short segment"), (30.0, C["main"], "long segment")]
E = np.linspace(1.0, 12.0, 300)
eta = lambda e, l: b0 + gE * np.log(e) + gL * np.log(l)

# ---------- left: risk by the end of follow-up against the follow-up time ----------
ax = panel(0)
bare(ax)
ax.set_xlim(0, 12.8); ax.set_ylim(0, 1.0)
for l, col, name in units:
    ax.plot(E, expit(eta(E, l)), color=col, lw=1.5)
    ax.text(12.2, expit(eta(12.0, l)), name, ha="right", va="bottom", fontsize=8.5, color=darken(col))
for e in (6.0, 12.0):
    guide(ax, [e, e], [0, expit(eta(e, 30.0))])
ax.text(0.035, 1.0, r"$p$", transform=ax.transAxes, ha="left", va="center")
ax.text(1.0, -0.05, r"$E$", transform=ax.transAxes, ha="center", va="top")

# ---------- right: log odds against log E, parallel lines ----------
ax = panel(1)
bare(ax)
lE = np.log(E)
ax.set_xlim(0, lE[-1] + 0.15)
lo, hi = eta(1.0, 10.0), eta(12.0, 30.0)
ax.set_ylim(lo - 0.3, hi + 0.6)
for l, col, name in units:
    ax.plot(lE, eta(E, l), color=col, lw=1.5)
gap = gL * np.log(30.0 / 10.0)
for e in (6.0, 12.0):
    x = np.log(e)
    ax.annotate("", xy=(x, eta(e, 30.0)), xytext=(x, eta(e, 10.0)),
                arrowprops=dict(AX, arrowstyle="<|-|>,head_length=0.4,head_width=0.12", color=C["main"], lw=0.8))
x = np.log(6.0)
ax.text(x + 0.06, eta(6.0, 10.0) + gap / 2, r"$\gamma_L \log(L_2/L_1)$", ha="left", va="center", fontsize=8.5)
ax.text(np.log(2.0), eta(2.0, 10.0) - 0.25, r"slope $\gamma_E$", ha="left", va="top", fontsize=8.5,
        color=C["text2"])
ax.text(0.035, 1.0, "log odds", transform=ax.transAxes, ha="left", va="center", fontsize=9)
ax.text(1.0, -0.05, r"$\log E$", transform=ax.transAxes, ha="center", va="top")

FY = PT - 0.06
fig.text(L + pw / 2, FY, "more time and more wall at risk", ha="center", va="center", fontsize=9.5)
fig.text(L + pw + GAP + pw / 2, FY, r"$\eta = \beta_0 + \gamma_E \log E + \gamma_L \log L + \dots$",
         ha="center", va="center", fontsize=9.5)

fig.savefig(OUT / "03_exposure.pdf")
