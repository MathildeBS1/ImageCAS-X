"""Illustration: the likelihood of one cluster averaged over its unobserved random intercept.
Left the normal density phi(b), middle the probability of the cluster's observed outcomes for each
value b (4 events among 9 units), right their product, whose area is the averaged likelihood.
Made-up numbers. Colours from figure_colours.py (the active scheme); panel style as
illus_random_intercept_integration.py."""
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
L, R, GAP = 0.015, 0.985, 0.02
pw = (R - L - 2 * GAP) / 3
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
    ax = fig.add_axes([x0 + 0.03, 0.13, pw - 0.03 - 0.035, 0.74])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])
    ax.patch.set_alpha(0)
    ax.annotate("", xy=(1, 0), xytext=(0, 0), xycoords="axes fraction", arrowprops=AX)
    ax.set_xlim(-2.8, 2.8); ax.set_ylim(0, 1.25)
    ax.text(2.8, -0.06, r"$b$", ha="center", va="top")
    ax.text(0, -0.06, r"$0$", ha="center", va="top")
    return ax


sb = 0.9                                         # sigma_b (made up)
bb = np.linspace(-2.7, 2.7, 400)
phi = np.exp(-bb ** 2 / (2 * sb ** 2))           # scaled to height 1 for display

c = np.log(-np.log(1 - 0.15))                    # unit risk 0.15 at b = 0 (made up)
p = 1 - np.exp(-np.exp(c + bb))
lik = p ** 4 * (1 - p) ** 5                       # 4 events among 9 units
lik = lik / lik.max()

prod = lik * phi                                 # true product, never above either curve

# ---------- 1: the weights phi(b) ----------
ax = panel(0)
ax.fill_between(bb, 0, phi, color=tint(C["neutral"], 0.22), lw=0)
ax.plot(bb, phi, color=C["neutral"], lw=1.2)
ax.text(1.05, 0.62, r"$\phi(b)$", ha="left", va="bottom")

# ---------- 2: probability of the observed outcomes given b ----------
ax = panel(1)
ax.plot(bb, lik, color=darken(C["second"]), lw=1.5)
k = np.argmax(lik)
ax.text(bb[k] + 0.3, 0.95, r"$P(\mathbf{y}_i \mid b)$", ha="left", va="top",
        color=darken(C["second"]))

# ---------- 3: product; its area is the averaged likelihood ----------
ax = panel(2)
ax.plot(bb, phi, color=C["neutral"], lw=0.8, ls=DASH)
ax.plot(bb, lik, color=tint(darken(C["second"]), 0.45), lw=0.8, ls=DASH)
ax.fill_between(bb, 0, prod, color=tint(C["main"], 0.45), lw=0)
ax.plot(bb, prod, color=C["main"], lw=1.5)
m = np.argmax(prod)
ax.text(bb[m], prod[m] * 0.35, r"$L_i$", ha="center", va="center")

fig.savefig(OUT / "07_illus_likelihood_averaging.pdf")
