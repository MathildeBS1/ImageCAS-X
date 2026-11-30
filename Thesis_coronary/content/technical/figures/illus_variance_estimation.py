"""Illustration: how the variance of the random intercept is estimated from how strongly the events
group within clusters. Two made-up data sets with the same 20 clusters of 9 units and the same 18
events: spread over the clusters (left) and grouped in a few clusters (middle). Right: the
log-likelihood of each data set as a function of sigma_b, with the intercept refitted at every
sigma_b and the random intercept averaged out by Gauss-Hermite quadrature (30 nodes), as in the
GLMM fit. Each curve is shown relative to its own maximum; the dashed lines mark the estimates.
Colours from figure_colours.py (the active scheme); panel style as illus_random_intercept_integration.py."""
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
    "axes.formatter.use_mathtext": True,
    "font.size": 10, "text.color": C["text"], "pdf.fonttype": 42,
})


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


def darken(hex_, a=0.3):
    c = np.array(to_rgb(hex_))
    return tuple((1 - a) * c + a * np.array(to_rgb(C["text"])))


SPREAD, GROUPED = darken(C["second"]), C["main"]

W, H = 6.3, 2.5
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
    ax = fig.add_axes([x0 + 0.04, 0.12, pw - 0.04 - 0.03, 0.70])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])
    ax.patch.set_alpha(0)
    ax.annotate("", xy=(1, 0), xytext=(0, 0), xycoords="axes fraction", arrowprops=AX)
    ax.annotate("", xy=(0, 1), xytext=(0, 0), xycoords="axes fraction", arrowprops=AX)
    return ax, x0


N_UNITS = 9
spread = np.array([1] * 12 + [2] * 3 + [0] * 5)          # events per cluster, 18 in all
grouped = np.array([4, 3, 3, 3, 2, 2, 1] + [0] * 13)  # the same 18 events, in seven clusters
rng = np.random.default_rng(4)


def grid(ax, counts, colour):
    n = len(counts)
    ax.set_xlim(0, n + 1); ax.set_ylim(0, N_UNITS + 1)
    for i, k in enumerate(rng.permutation(counts), start=1):
        ev = np.zeros(N_UNITS, bool)
        ev[rng.choice(N_UNITS, k, replace=False)] = True
        js = np.arange(1, N_UNITS + 1)
        ax.scatter(np.full((~ev).sum(), i), js[~ev], s=9, facecolor="white",
                   edgecolor=tint(C["neutral"], 0.7), lw=0.5)
        ax.scatter(np.full(ev.sum(), i), js[ev], s=9, color=colour, lw=0)
    ax.text(1.0, -0.05, r"cluster $i$", transform=ax.transAxes, ha="right", va="top", fontsize=9)
    ax.text(-0.04, 1.0, r"$j$", transform=ax.transAxes, ha="right", va="center")


# Profile log-likelihood over sigma_b: cloglog risk 1 - exp(-exp(c + b)), b ~ N(0, sigma_b^2).
x_gh, w_gh = np.polynomial.hermite.hermgauss(30)
w_gh = w_gh / np.sqrt(np.pi)


C_GRID = np.linspace(-10, 1, 2201)                         # intercept refitted by grid search


def profile(counts, sig):
    """Maximum over the intercept of the log-likelihood, for each sigma_b in sig."""
    out = []
    for s in sig:
        b = np.sqrt(2) * s * x_gh                          # quadrature nodes for N(0, s^2)
        p = 1 - np.exp(-np.exp(C_GRID[:, None] + b[None, :]))
        p = np.clip(p, 1e-12, 1 - 1e-12)
        lp = (counts[:, None, None] * np.log(p)[None]
              + (N_UNITS - counts[:, None, None]) * np.log(1 - p)[None])
        out.append(np.log(np.exp(lp) @ w_gh).sum(axis=0).max())
    return np.array(out)


sig = np.linspace(0, 2.6, 105)                       # plain 30-node quadrature degrades beyond this
prof = {name: profile(cnt, sig) for name, cnt in (("spread", spread), ("grouped", grouped))}

# ---------- 1 and 2: the two data sets ----------
for k, (counts, colour, label) in enumerate(((spread, SPREAD, "spread"), (grouped, GROUPED, "grouped"))):
    ax, x0 = panel(k)
    grid(ax, counts, colour)
    fig.text(x0 + pw / 2, PT - 0.075, f"events {label}", ha="center", va="center",
             fontsize=9.5, color=colour)

# ---------- 3: log-likelihood against sigma_b ----------
ax, x0 = panel(2)
lo = -6
ax.set_xlim(0, 2.75); ax.set_ylim(lo, 1.2)
for name, colour in (("spread", SPREAD), ("grouped", GROUPED)):
    rel = prof[name] - prof[name].max()
    keep = rel >= lo                                      # drawn only inside the axes
    ax.plot(sig[keep], rel[keep], color=colour, lw=1.5)
    s_hat = sig[np.argmax(prof[name])]
    ax.plot([s_hat, s_hat], [lo, 0], ls=DASH, lw=0.7, color=colour)
    ax.text(s_hat + (0.08 if s_hat < 0.1 else 0), lo - 0.2, r"$\hat\sigma_b$", ha="left" if s_hat < 0.1 else "center",
            va="top", color=colour, fontsize=9)
ax.text(2.75, lo - 0.2, r"$\sigma_b$", ha="center", va="top")
ax.text(-0.04, 1.0, r"$\ell$", transform=ax.transAxes, ha="right", va="center")
fig.text(x0 + pw / 2, PT - 0.075, "log-likelihood", ha="center", va="center", fontsize=9.5)

fig.savefig(OUT / "08_illus_variance_estimation.pdf")
for name in prof:
    print(name, "sigma_b hat =", round(float(sig[np.argmax(prof[name])]), 2))
