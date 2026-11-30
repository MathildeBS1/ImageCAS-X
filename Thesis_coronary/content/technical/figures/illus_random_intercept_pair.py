"""Illustrations of the random intercept in three steps (made-up numbers; unit risk 0.15 at b = 0, nine units
per cluster, intercept held fixed; in the real fit it is estimated together with sigma_b).
11_illus_fits.pdf: four clusters in the fitted data with 0, 1, 3 and 6 of 9 events. The probability of the
    observed outcomes given b (the fit) of each cluster peaks where its b probably lies.
12_illus_spread.pdf: the same fits under a narrow bell, the fitted bell and a wide bell N(0, sigma_b^2)
    (drawn as densities, so a wide bell is low). The overlap of bell and fit is the likelihood L of the
    cluster; the bar beside each row is L relative to its best value over sigma_b. The product over the
    clusters is largest at sigma_b_hat (strip at the bottom).
13_illus_new_cluster.pdf: a new cluster, outcomes unknown: the cluster risk given b (nine units sharing b,
    eq:tech-agg-marginal) averaged over the fitted bell N(0, sigma_b_hat^2) gives the predicted risk.
Replaces 06_illus_random_intercept_integration.pdf and the two-figure version of 2026-11-26.
Colours from figure_colours.py (the active scheme); setup as illus_likelihood_averaging.py."""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch, Rectangle
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[2] / "setup"))
from figure_colours import ROLES as C, PALETTE  # noqa: E402

mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False, "axes.formatter.use_mathtext": True,
    "font.size": 9, "text.color": C["text"], "pdf.fonttype": 42,
})


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


def darken(hex_, a=0.3):
    c = np.array(to_rgb(hex_))
    return tuple((1 - a) * c + a * np.array(to_rgb(C["text"])))


BB = np.linspace(-3, 3, 400)                      # b
KS = (0, 1, 6)                                    # events among nine units in the three fitted clusters
KCOL = (PALETTE[0], PALETTE[1], PALETTE[3])       # yellow, pink, purple; the same in all figures
GH_X, GH_W = np.polynomial.hermite.hermgauss(80)


def fit(b, k):
    p = 1 / (1 + np.exp(-(np.log(0.15 / 0.85) + b)))  # logit link (since 2026-11-30; was cloglog)
    return p ** k * (1 - p) ** (9 - k)


def risk(b):                                      # risk 0.12 at b = 0, logit link
    return 1 / (1 + np.exp(-(np.log(0.12 / 0.88) + b)))


def density(b, s):
    return np.exp(-b ** 2 / (2 * s ** 2)) / (s * np.sqrt(2 * np.pi))


def average(f, s):                                # integral of f(b) over N(0, s^2)
    return float(f(np.sqrt(2) * s * GH_X) @ GH_W / np.sqrt(np.pi))


SIG = np.linspace(0.05, 3, 300)
L = np.array([[average(lambda b: fit(b, k), s) for s in SIG] for k in KS])   # L[cluster, sigma]
SCORE = L.prod(axis=0)
S_HAT = float(SIG[np.argmax(SCORE)])
COLUMNS = ((0.3, "Too narrow"), (S_HAT, "Fitted"), (3.0, "Too wide"))


def background(fig, W, H):
    bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
    bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)
    bg.add_patch(FancyBboxPatch((0.005, 0.01), 0.99, 0.98, boxstyle="round,pad=0,rounding_size=0.02",
                 fc=tint(C["neutral"], 0.08), ec=tint(C["neutral"], 0.30), lw=0.8, mutation_aspect=W / H))
    return bg


def units(bg, x, y, k, W, H, size=0.022, unknown=False):
    for j in range(9):
        bg.add_patch(FancyBboxPatch((x + j * size * 1.18, y), size, size * W / H,
                     boxstyle="round,pad=0,rounding_size=0.004", mutation_aspect=W / H,
                     fc=darken(C["second"]) if j < k else "white", ec=C["neutral"], lw=0.5))
        if unknown:
            bg.text(x + j * size * 1.18 + size / 2, y + size * W / H / 2, "?", ha="center", va="center",
                    fontsize=6.5, color=C["text2"])


def strip(ax, xlim=(-3, 3)):
    ax.set_xlim(*xlim); ax.set_ylim(0, 1.08)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(C["neutral"]); ax.spines["bottom"].set_linewidth(0.6)
    ax.set_yticks([]); ax.patch.set_alpha(0)
    ax.tick_params(axis="x", length=2, labelsize=7, colors=C["text2"])


# ---------- Figure 1: the weight and the fit of each cluster ----------
# One column per cluster: its outcomes on top, then the weight of each b, the normal distribution
# N(0, sigma_b^2) (grey, the same for every cluster), then the probability of its observed outcomes given b
# (the fit), scaled to its peak and filled in the cluster's colour.
top_density = density(0, S_HAT) / 0.75           # one scale for all bells: the fitted bell reaches 3/4 of a panel
W, H = 6.3, 2.9
fig = plt.figure(figsize=(W, H))
bg = background(fig, W, H)
PX = [0.19 + i * 0.27 for i in range(3)]
PW, PH = 0.235, 0.24
RW, RF = 0.49, 0.12                               # bottom of the weight row and of the fit row
bg.text(0.03, 0.885, "Outcomes", ha="left", va="center")
bg.text(0.03, 0.805, r"$\mathbf{y}_i$", ha="left", va="center", fontsize=8, color=C["text2"])
bg.text(0.03, RW + 0.15, "Weight", ha="left", va="center")
bg.text(0.03, RW + 0.07, r"$\mathcal{N}(0, \sigma_b^2)$", ha="left", va="center", fontsize=8, color=C["text2"])
bg.text(0.03, RF + 0.15, "Fit", ha="left", va="center")
bg.text(0.03, RF + 0.07, r"$P(\mathbf{y}_i \mid b)$", ha="left", va="center", fontsize=8, color=C["text2"])
for k, kc, x0 in zip(KS, KCOL, PX):
    units(bg, x0, 0.86, k, W, H, size=0.0195)
    ax = fig.add_axes([x0, RW, PW, PH])
    strip(ax)
    ax.set_xticks([-2, 0, 2])
    cand = density(BB, 1.0) / density(0, 1.0) * 0.75   # a candidate sigma_b = 1, not yet the fitted one
    ax.fill_between(BB, 0, cand, color=tint(C["neutral"], 0.45), lw=0)
    ax.plot(BB, cand, color=darken(C["neutral"], 0.2), lw=1.0)
    ax = fig.add_axes([x0, RF, PW, PH])
    strip(ax)
    ax.set_xticks([-2, 0, 2])
    f = fit(BB, k) / fit(BB, k).max()
    ax.fill_between(BB, 0, f, color=tint(kc, 0.3), lw=0)
    ax.plot(BB, f, color=darken(kc, 0.1), lw=1.3)
for y in (RW, RF):
    bg.text(PX[2] + PW + 0.008, y + 0.005, r"$b$", ha="left", va="center", fontsize=8, color=C["text2"])
fig.savefig(OUT / "11_illus_fits.pdf")
plt.close(fig)


# ---------- Figure 2: the four fits overlaid under three bells ----------
# The grey bell is a density, so its area is one for every sigma_b: a wide bell is low, a narrow one tall
# (cut at the top). Bottom: how well a bell covers all clusters, the product of their likelihoods.
W, H = 6.3, 2.7
fig = plt.figure(figsize=(W, H))
bg = background(fig, W, H)
QX = [0.035 + i * 0.322 for i in range(3)]
QW = 0.28
for (s_, name), x0, title in zip(COLUMNS, QX, ("Narrow bell", "Fitted bell", "Wide bell")):
    fitted = s_ == S_HAT
    hat = r"\hat\sigma_b" if fitted else r"\sigma_b"
    bg.text(x0, 0.93, rf"{title}, ${hat} = {s_:.1f}$", ha="left", va="center",
            color=darken(C["main"], 0.3) if fitted else C["text"])
    ax = fig.add_axes([x0, 0.47, QW, 0.38])
    strip(ax)
    ax.set_xticks([-2, 0, 2])
    ax.fill_between(BB, 0, density(BB, s_) / top_density, color=tint(C["neutral"], 0.45), lw=0)
    for k, kc in zip(KS, KCOL):
        f = fit(BB, k) / fit(BB, k).max()
        ax.fill_between(BB, 0, f, color=kc, alpha=0.18, lw=0)
    for k, kc in zip(KS, KCOL):
        ax.plot(BB, fit(BB, k) / fit(BB, k).max(), color=darken(kc, 0.1), lw=1.1)
    ax.plot(BB, density(BB, s_) / top_density, color=darken(C["neutral"], 0.2), lw=1.0)  # the bell's outline
bg.text(QX[2] + QW + 0.006, 0.475, r"$b$", ha="left", va="center", fontsize=8, color=C["text2"])
# how well each bell covers all clusters
ax = fig.add_axes([QX[0], 0.11, QX[2] + QW - QX[0], 0.20])
strip(ax, (0, 3))
ax.set_xticks([0, 1, 2, 3])
ax.plot(SIG, SCORE / SCORE.max(), color=C["text"], lw=1.2)
for s_, name in COLUMNS:
    j = int(np.argmin(abs(SIG - s_)))
    ax.plot([s_], [SCORE[j] / SCORE.max()], "o", ms=4.5, color=darken(C["main"], 0.3) if s_ == S_HAT
            else C["neutral"])
bg.text((QX[0] + QX[2] + QW) / 2, 0.035, r"Spread $\sigma_b$", ha="center", va="center", fontsize=8, color=C["text2"])
fig.savefig(OUT / "12_illus_spread.pdf")
plt.close(fig)


# ---------- Figure 3: new clusters, averaged over the fitted bell ----------
# Outcomes unknown. Read as an equation: the weight of each b from the fitted bell (as in Figure 2) times the
# risk given b, p_i(b) = expit(eta_i + b) (logit since 2026-11-30); the area of the product is the predicted risk. Three new clusters
# whose covariates give risks 0.04, 0.12 and 0.30 at b = 0: the covariates shift the risk curve along b, the
# bell is the same for all.
R0 = (0.04, 0.12, 0.30)
NEWC = (PALETTE[4], PALETTE[5], PALETTE[6])       # colours not used by the three fitted clusters
NEWN = ("few risk factors", "average", "many risk factors")


def risk_at(b, r0):
    return 1 / (1 + np.exp(-(np.log(r0 / (1 - r0)) + b)))


W, H = 6.3, 2.4
fig = plt.figure(figsize=(W, H))
bg = background(fig, W, H)
bg.text(0.03, 0.885, "Outcomes", ha="left", va="center")
bg.text(0.03, 0.81, r"$\mathbf{y}_i$ unknown", ha="left", va="center", fontsize=8, color=C["text2"])
units(bg, 0.19, 0.855, 0, W, H, size=0.0195, unknown=True)
QX = [0.035 + i * 0.27 for i in range(3)]
QW, QY, QH = 0.215, 0.14, 0.40
bell = density(BB, S_HAT) / top_density
panels = [("Weight, fitted", r"$\mathcal{N}(0, \hat\sigma_b^2)$"), ("Risk", r"$p_i(b) = \mathrm{logit}^{-1}(\eta_i + b)$"),
          (r"Weight $\times$ risk", "area = predicted risk")]
for i, ((head, sub), x0) in enumerate(zip(panels, QX)):
    bg.text(x0, QY + QH + 0.125, head, ha="left", va="center")
    bg.text(x0, QY + QH + 0.055, sub, ha="left", va="center", fontsize=8, color=C["text2"])
    ax = fig.add_axes([x0, QY, QW, QH])
    strip(ax)
    ax.set_xticks([-2, 0, 2])
    if i == 0:                                    # the fitted bell, darker than the candidate bells of Figure 1
        ax.fill_between(BB, 0, bell, color=tint(C["neutral"], 0.8), lw=0)
        ax.plot(BB, bell, color=darken(C["neutral"], 0.45), lw=1.4)
        ax.text(-2.9, 0.98, rf"$\hat\sigma_b = {S_HAT:.1f}$", ha="left", va="top", fontsize=8,
                color=darken(C["neutral"], 0.45))
    for r0, col in zip(R0, NEWC):
        if i == 1:
            ax.plot(BB, risk_at(BB, r0), color=darken(col, 0.15), lw=1.3)
        elif i == 2:
            pr = bell * risk_at(BB, r0)
            ax.fill_between(BB, 0, pr, color=col, alpha=0.18, lw=0)
            ax.plot(BB, pr, color=darken(col, 0.15), lw=1.3)
for x, sym in ((QX[0] + QW + 0.027, r"$\times$"), (QX[1] + QW + 0.027, r"$=$")):
    bg.text(x, QY + QH / 2, sym, ha="center", va="center", fontsize=14, color=C["text2"])
bg.text(QX[2] + QW + 0.006, QY + 0.005, r"$b$", ha="left", va="center", fontsize=8, color=C["text2"])
# the new clusters and their predicted risks
bg.text(0.82, 0.62, "Predicted risk", ha="left", va="center", fontsize=8.5)
for j, (r0, col, name) in enumerate(zip(R0, NEWC, NEWN)):
    y = 0.50 - j * 0.14
    bg.plot([0.82, 0.85], [y, y], color=darken(col, 0.15), lw=1.8)
    bg.text(0.858, y, f"{average(lambda b: risk_at(b, r0), S_HAT):.2f}", ha="left", va="center", fontsize=9)
    bg.text(0.82, y - 0.055, name, ha="left", va="center", fontsize=7, color=C["text2"])
fig.savefig(OUT / "13_illus_new_cluster.pdf")
plt.close(fig)
pred = average(lambda b: risk_at(b, R0[1]), S_HAT)

print(f"sigma_b_hat {S_HAT:.2f}, predicted risk {pred:.3f}")
