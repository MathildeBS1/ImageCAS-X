"""Logit version (technical_logit/, 2026-11-28), adapted from technical/figures/illus_random_intercept.py.
Three clusters with the same covariates differ only in their random intercept b_i ~ N(0, sigma_b^2). The intercept
shifts eta (left), so exp(b_i) multiplies the odds of every unit of the cluster: the odds against a covariate x,
each curve exp(b_i) times the one at b = 0 (middle; redrawn 2026-11-28 from a risk curve, to match the text). Right: the risk at b = 0 is 0.12; the risk as a curve
over b, with the fitted bell behind it; when b is unknown, as for a new cluster, their product (shaded) integrates
to the predicted risk. Made-up curves. Colours from figure_colours.py (the active scheme)."""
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


trapezoid = getattr(np, "trapezoid", None) or np.trapz   # numpy < 2 has only trapz
W, H = 6.3, 2.6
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
    h = PT - PB
    return fig.add_axes([x0 + 0.04, PB + 0.12 * h, pw - 0.04 - 0.045, 0.64 * h])


def bare(ax, yaxis=True):
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])
    ax.patch.set_alpha(0)
    ax.annotate("", xy=(1, 0), xytext=(0, 0), xycoords="axes fraction", arrowprops=AX)
    if yaxis:
        ax.annotate("", xy=(0, 1), xytext=(0, 0), xycoords="axes fraction", arrowprops=AX)


def guide(ax, xs, ys):
    ax.plot(xs, ys, ls=DASH, lw=0.6, color=C["text2"], zorder=1)


# three people, same covariates, different random intercept
sb = 0.6                                       # sd of b_i
bd = 0.95                                      # |b_i| of the low and high person
people = [  # (b_i, colour)
    (-bd, darken(C["second"])),
    (0.0, C["neutral"]),
    (+bd, C["main"]),
]

# ---------- 1: linear predictor and the distribution of b_i ----------
ax = panel(0)
bare(ax, yaxis=False)
ax.set_xlim(-2.6, 2.6); ax.set_ylim(0, 1.25)
e = np.linspace(-2.4, 2.4, 300)
d = np.exp(-e ** 2 / (2 * sb ** 2))
ax.fill_between(e, 0, d, color=tint(C["neutral"], 0.22), lw=0)
ax.plot(e, d, color=C["neutral"], lw=1.1)
for b, col in people:
    yb = np.exp(-b ** 2 / (2 * sb ** 2))
    guide(ax, [b, b], [0, yb]); guide(ax, [b, b], [yb, 1.1]) if b == bd else None
    ax.plot([b], [0], "o", ms=5, color=col, mec="white", mew=0.9, zorder=5, clip_on=False)
# b_i as the shift away from the fixed part
ax.annotate("", xy=(bd, 1.1), xytext=(0, 1.1),
            arrowprops=dict(AX, color=C["main"], lw=0.8))
ax.text(bd / 2, 1.14, r"$b_i$", ha="center", va="bottom")
ax.text(0, -0.06, r"$\beta_0 + \sum_k \beta_k x_{ik}$".replace(r"\sum", r"{\sum}"),
        ha="center", va="top", fontsize=9)
ax.text(2.6, -0.06, r"$\eta$", ha="center", va="top")

# ---------- 2: odds against a covariate, each curve e^{b_i} times the one at b = 0 ----------
ax = panel(1)
bare(ax)
x = np.linspace(-3.0, 3.0, 400)
ax.set_xlim(-3.2, 3.4); ax.set_ylim(0, 4.6)
odds = lambda xx, b: np.exp(-1.0 + 0.5 * xx + b)
for b, col in people:
    ax.plot(x, odds(x, b), color=col, lw=1.5, zorder=3)
# at one x, both other clusters' odds are e^{b_i} times the odds at b = 0 (grey): up for b_i > 0, down for b_i < 0
xm = 2.0
guide(ax, [xm, xm], [0, odds(xm, -bd)])
for b, col in (people[2], people[0]):
    ax.annotate("", xy=(xm, odds(xm, b)), xytext=(xm, odds(xm, 0.0)),
                arrowprops=dict(AX, color=col, lw=0.8))
    up = b > 0                                 # up label left of its arrow, down label right of it
    ax.text(xm - 0.12 if up else xm + 0.12, odds(xm, 0.0) + (0.5 if up else 0.35) * (odds(xm, b) - odds(xm, 0.0)),
            r"$\times e^{b_i}$", ha="right" if up else "left", va="center",
            fontsize=9)
ax.text(3.05, odds(3.0, 0.0), r"$b_i = 0$", ha="left", va="center", fontsize=8, color=C["neutral"])
ax.text(0.035, 1.0, "odds", transform=ax.transAxes, ha="left", va="center")
ax.text(1.0, -0.05, r"$x$", transform=ax.transAxes, ha="center", va="top")

# ---------- 3: the risk by T over b, and its average over the fitted bell ----------
ax = panel(2)
bare(ax)
ax.set_xlim(-2.6, 2.6); ax.set_ylim(0, 1.18)
E0 = np.log(0.12 / 0.88)                       # log odds at b = 0: risk 0.12 (made up)
bb = np.linspace(-2.4, 2.4, 400)
risk_b = 1 / (1 + np.exp(-(E0 + bb)))          # risk for each b
bell = np.exp(-bb ** 2 / (2 * sb ** 2))        # the fitted bell N(0, sigma_b_hat^2), drawn to height 1
w = bell / trapezoid(bell, bb)
pred = float(trapezoid(risk_b * w, bb))
ax.fill_between(bb, 0, bell * 0.6, color=tint(C["neutral"], 0.45), lw=0)
ax.plot(bb, bell * 0.6, color=darken(C["neutral"], 0.3), lw=1.0)
prod = bell * risk_b
ax.fill_between(bb, 0, prod / prod.max() * 0.35, color=tint(C["main"], 0.55), lw=0)  # bell x risk, rescaled
ax.plot(bb, risk_b, color=C["text"], lw=1.4, zorder=3)
for b, col in people:                          # the three people of the first two panels, marked as on the left
    yb = 1 / (1 + np.exp(-(E0 + b)))
    guide(ax, [b, b], [0, yb])
    ax.plot([b], [yb], "o", ms=5, color=col, mec="white", mew=0.9, zorder=5)
guide(ax, [-2.6, 2.5], [1, 1])
ax.text(-2.75, 1, r"$1$", ha="right", va="center")
ax.text(2.6, -0.06, r"$b$", ha="center", va="top")
ax.text(0, -0.10, r"$0$", ha="center", va="top")
ax.text(-2.5, 0.66, r"fitted $\mathcal{N}(0, \hat\sigma_b^2)$", ha="left", va="bottom", fontsize=8,
        color=darken(C["neutral"], 0.3))
ax.text(1.0, 0.86, rf"predicted risk: {pred:.2f}", ha="center", va="center", fontsize=8.5,
        color=darken(C["main"], 0.4))

# formulas in a band above the axes
FY = PT - 0.085
forms = [r"$\eta_i = \beta_0 + {\sum}_k\, \beta_k x_{ik} + b_i$",
         r"odds$_i = e^{b_i} \times$ odds at $b = 0$",
         r"$p_i(b) = 1/\{1 + e^{-(\eta_i + b)}\}$"]
for k, f in enumerate(forms):
    fig.text(L + k * (pw + GAP) + pw / 2, FY, f, ha="center", va="center",
             fontsize=9.5, linespacing=1.5)

fig.savefig(OUT / "04_random_intercept.pdf")
