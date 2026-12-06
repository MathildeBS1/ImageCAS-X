"""Figures for sec:tech-fpca (content/technical/04_fpca.tex). Made-up curves only, no cohort data.

    python3 Thesis_coronary/content/technical/figures/fpca_figures.py

Adapted from outdated/thesis_retired/week10/fpca_explained_figures.py. The FPCA is the grid version (derivation in the
Methods 07 notes, sec:method-fpca): G = 50 midpoint positions t_g = (g - 0.5)/G, spacing w = 1/G, eigenvectors of the
sample covariance, then lambda = w * eigenvalue, phi = w^(-1/2) * v, xi = w^(1/2) * v'd.

All five figures in the style of the Technical Background illustrations (illus_hazard_area.py; user, 2026-11-25):
serif font, one rounded panel per plot tinted in its colour, bare arrow axes, labels as text. Components 1-3 are
purple, pink and green (as curvature_steps_figure.py); grey panels hold what belongs to no single component.
The blocks fpca_curves and fpca_covariance were removed on 2026-11-25 (unused; the PDFs stay on disk).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parents[2] / "setup"))
from figure_colours import INK, INK2, MUTED, PALETTE  # noqa: E402

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                     "axes.unicode_minus": False, "font.size": 10, "text.color": INK, "pdf.fonttype": 42})
rng = np.random.default_rng(7)
G = 50
t = (np.arange(G) + 0.5) / G
w = 1 / G

STEP = (PALETTE[3], PALETTE[1], PALETTE[2])  # purple, pink, green
GREY = MUTED
AX = dict(arrowstyle="-|>,head_length=0.55,head_width=0.16", lw=0.6, color=INK, shrinkA=0, shrinkB=0)
DASH = (0, (3, 2.5))
XMAX = 1.08


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


def darken(hex_, a=0.3):
    c = np.array(to_rgb(hex_))
    return tuple((1 - a) * c + a * np.array(to_rgb(INK)))


def line(k):
    """Line colour of component k; the pink is light, so its lines are darkened."""
    return darken(STEP[k]) if k == 1 else STEP[k]


def canvas(W, H):
    fig = plt.figure(figsize=(W, H))
    bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
    bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)
    return fig, bg


def panel(fig, bg, x0, y0, pw, ph, col, W, H):
    """A rounded panel tinted in col, and the axes inside it (margins in inches)."""
    bg.add_patch(FancyBboxPatch((x0, y0), pw, ph, transform=fig.transFigure,
                 boxstyle="round,pad=0,rounding_size=0.02", fc=tint(col, 0.08),
                 ec=tint(col, 0.30), lw=0.8, mutation_aspect=W / H))
    return fig.add_axes([x0 + 0.18 / W, y0 + 0.24 / H, pw - 0.30 / W, ph - 0.36 / H])


def bare(ax, lo, hi, label=None, at=None):
    """Arrow axes without ticks; the position axis runs through `at` (default: the bottom)."""
    at = lo if at is None else at
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([]); ax.patch.set_alpha(0)
    ax.set_xlim(-0.02, XMAX); ax.set_ylim(lo, hi)
    ax.annotate("", xy=(XMAX - 0.01, at), xytext=(-0.02, at), arrowprops=AX)
    ax.annotate("", xy=(-0.02, hi), xytext=(-0.02, lo), arrowprops=AX)
    ax.text(XMAX - 0.01, at - 0.05 * (hi - lo), r"$t$", ha="center", va="top")
    if label:
        ax.text(0.02, hi, label, ha="left", va="center", fontsize=9)


def row(fig, bg, cols, W, H, widths=None, y0=0.015, y1=0.985, L=0.015, R=0.985, gap=0.02):
    """A row of panels; returns their axes."""
    widths = np.ones(len(cols)) if widths is None else np.asarray(widths, float)
    pws = (R - L - gap * (len(cols) - 1)) * widths / widths.sum()
    axes, x0 = [], L
    for col, pw in zip(cols, pws):
        axes.append(panel(fig, bg, x0, y0, pw, y1 - y0, col, W, H))
        x0 += pw + gap
    return axes


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf")
    fig.savefig(OUT / f"{name}.png", dpi=200)
    plt.close(fig)


def bump(c, h=1.0, s=0.09):
    return h * np.exp(-0.5 * ((t - c) / s) ** 2)


# ------------------------------------------------------------ made-up sample
# Broad patterns, as in the turning-angle profiles (user, 2026-11-09): a curve that lies above
# the mean at the start tends to lie above it at the end too. Variation: an overall level along the
# whole domain, a start-versus-end tilt, and the middle versus both ends (about 80%, 16% and 4% of
# the variance; widened from 63/28/8% on 2026-11-27, user: bigger differences in variance), plus smooth noise. Mean: higher near the start, gently falling. No central peak;
# the phase figure keeps its own peaked curves.
N = 200
mu_true = 0.9 - 0.35 * t + 0.08 * np.sin(2 * np.pi * t)
f = np.array([np.ones(G), np.cos(np.pi * t), np.cos(2 * np.pi * t)])
z = rng.normal(size=(N, 3)) * np.array([0.36, 0.24, 0.12])
noise = np.array([np.convolve(rng.normal(0, 0.12, G + 8), np.ones(9) / 9, "valid") for _ in range(N)])
X = mu_true + z @ f + noise

mu = X.mean(0)
D = X - mu
ev, V = np.linalg.eigh(D.T @ D / N)
ev, V = ev[::-1], V[:, ::-1]
V *= np.sign(V[0])  # sign convention as in sec:method-fpca: each eigenfunction is positive at the start
lam = w * ev
phi = V / np.sqrt(w)
xi = np.sqrt(w) * D @ V
fve = np.cumsum(lam) / lam.sum()
steps = rng.choice(N, 30, replace=False)
lo = min(D[steps].min(), -2.2 * np.sqrt(lam[0])) * 1.1  # one y-scale for every panel of deviations
hi = max(D[steps].max(), 2.2 * np.sqrt(lam[0])) * 1.25

# ------------------------------------------------------------ 1. the curves and their mean, then the deviations
W, H = 6.3, 2.3
fig, bg = canvas(W, H)
a0, a1 = row(fig, bg, (GREY, GREY), W, H)
clo, chi = X[steps].min() - 0.1, X[steps].max() + 0.35
bare(a0, clo, chi, r"Curves $x_i(t)$ and their mean $\mu(t)$")
for r in steps:
    a0.plot(t, X[r], color=tint(GREY, 0.6), lw=0.6, zorder=1)
a0.plot(t, mu, color=INK, lw=1.8, zorder=3)
a0.text(1.02, mu[-1], r"$\mu(t)$", ha="left", va="center", fontsize=9)
bare(a1, lo, hi, r"Deviations $x_i(t) - \mu(t)$", at=0)
for r in steps:
    a1.plot(t, D[r], color=tint(GREY, 0.6), lw=0.6, zorder=1)
save(fig, "fpca_mean")

# ------------------------------------------------------------ 2. the components found one at a time
# Per step k, left: what is still unexplained, with +/- 2 sqrt(lambda_k) phi_k; right: the same curves after
# each curve's part along phi_k (xi_ik phi_k) is removed. After the idea of
# outdated/thesis_retired/week10/week_figure/fpca/f6_steps.png, on the simulated sample.
W, H = 6.3, 6.0
fig, bg = canvas(W, H)
ph = (0.97 - 2 * 0.02) / 3
Rk = D.copy()
for k in range(3):
    y0 = 0.985 - (k + 1) * ph - k * 0.02
    left, right = row(fig, bg, (STEP[k], STEP[k]), W, H, y0=y0, y1=y0 + ph)
    unexplained = 1.0 if k == 0 else 1 - fve[k - 1]
    bare(left, lo, hi, rf"Step {k + 1}: {unexplained:.0%} of the variance unexplained", at=0)
    for r in steps:
        left.plot(t, Rk[r], color=tint(GREY, 0.6), lw=0.6, zorder=1)
    d = 2 * np.sqrt(lam[k]) * phi[:, k]
    left.plot(t, d, color=line(k), lw=1.6, zorder=3)
    left.plot(t, -d, color=line(k), lw=1.6, ls=DASH, zorder=3)
    left.text(1.0, 0.72 * hi, rf"Shape {k + 1}, $\pm$2 SD", ha="right", va="center",
              fontsize=9, color=line(k))
    Rk = Rk - np.outer(xi[:, k], phi[:, k])
    bare(right, lo, hi, rf"After removing shape {k + 1}: {1 - fve[k]:.0%} left", at=0)
    for r in steps:
        right.plot(t, Rk[r], color=tint(line(k), 0.7), lw=0.6, zorder=1)
save(fig, "fpca_steps")

# ------------------------------------------------------------ 2b. the three shapes as modes on the scale of the curves
# mu +/- 2 sqrt(lambda_k) phi_k for the shapes of fpca_steps, one panel per shape on one y-scale (user, 2026-11-27),
# so the pairs lie closer to the mean the less variance their shape explains. The band between them is tinted.
W, H = 6.3, 2.3
fig, bg = canvas(W, H)
axes = row(fig, bg, STEP, W, H)
d_all = [2 * np.sqrt(lam[k]) * phi[:, k] for k in range(3)]
mlo = min((mu - np.abs(d)).min() for d in d_all) - 0.1
mhi = max((mu + np.abs(d)).max() for d in d_all) + 0.35
grid = np.linspace(mlo + 0.1, mhi - 0.35, 5)
for k, (ax, d) in enumerate(zip(axes, d_all)):
    # share explained = difference of the rounded shares left in fpca_steps, so the two figures agree
    left_pct = [100] + [round(100 * (1 - v)) for v in fve]
    bare(ax, mlo, mhi, rf"Shape {k + 1}: {left_pct[k] - left_pct[k + 1]}% of the variance")
    for y in grid:  # the same reference levels in every panel show that they share one y-scale
        ax.plot([0, 1], [y, y], color=tint(GREY, 0.45), lw=0.5, ls=(0, (1, 2)), zorder=0)
    ax.fill_between(t, mu - d, mu + d, color=tint(STEP[k], 0.25), lw=0, zorder=1)
    ax.plot(t, mu, color=INK, lw=1.6, zorder=3)
    ax.plot(t, mu + d, color=line(k), lw=1.4, zorder=2)
    ax.plot(t, mu - d, color=line(k), lw=1.4, ls=DASH, zorder=2)
    ax.text(1.02, (mu + d)[-1], r"$+$", ha="left", va="center", fontsize=9, color=line(k))
    ax.text(1.02, (mu - d)[-1], r"$-$", ha="left", va="center", fontsize=9, color=line(k))
    ax.text(1.02, mu[-1], r"$\mu$", ha="left", va="center", fontsize=9)
save(fig, "fpca_steps_modes")

# ------------------------------------------------------------ 3. one curve rebuilt from the mean and the shapes
sd = xi.std(0)
i = int(np.argmax(np.minimum(np.abs(xi[:, 0]) / sd[0], np.abs(xi[:, 1]) / sd[1])))
W, H = 6.3, 4.4
fig, bg = canvas(W, H)
top = row(fig, bg, (GREY,) + STEP, W, H, y0=0.555, y1=0.985)
mlo, mhi = mu.min() - 0.08, mu.max() + 0.12
bare(top[0], mlo, mhi, r"$\mu(t)$")
top[0].plot(t, mu, color=INK, lw=1.6)
plo, phi_hi = 1.15 * phi[:, :3].min(), 1.45 * phi[:, :3].max()
for k in range(3):
    ax = top[k + 1]
    bare(ax, plo, phi_hi, rf"$\phi_{k + 1}(t)$", at=0)
    ax.plot(t, phi[:, k], color=line(k), lw=1.6)
    ax.text(1.0, 0.8 * phi_hi, rf"$\xi_{{i{k + 1}}} = {xi[i, k]:+.2f}$", ha="right", va="center", fontsize=9,
            color=line(k))
(bot,) = row(fig, bg, (GREY,), W, H, y0=0.015, y1=0.535)
blo, bhi = min(X[i].min(), mu.min()) - 0.1, X[i].max() + 0.3
bare(bot, blo, bhi, r"Curve $x_i(t)$ rebuilt from the mean and the first $K$ shapes")
bot.plot(t, X[i], "o", color=INK, ms=2.6, zorder=4)
bot.plot(t, mu, color=GREY, lw=1.2, ls=DASH, zorder=2)
bot.text(0.0, mu[0] - 0.04 * (bhi - blo), r"$K = 0$", ha="left", va="top", fontsize=9, color=INK2)
for K in range(1, 4):
    rebuilt = mu + phi[:, :K] @ xi[i, :K]
    bot.plot(t, rebuilt, color=line(K - 1), lw=1.5, zorder=3)
    bot.text(0.93 - 0.13 * (3 - K), bhi - 0.12 * (bhi - blo), rf"$K = {K}$", ha="left", va="center", fontsize=9,
             color=line(K - 1))
save(fig, "fpca_reconstruction")

# ------------------------------------------------------------ 4. modes of variation and FVE
W, H = 6.3, 2.4
fig, bg = canvas(W, H)
axes = row(fig, bg, (STEP[0], STEP[1], GREY), W, H, widths=[1, 1, 0.85])
d_all = [2 * np.sqrt(lam[k]) * phi[:, k] for k in range(2)]
vlo = min((mu - d).min() for d in d_all + [-d for d in d_all]) - 0.1
vhi = max((mu + d).max() for d in d_all + [-d for d in d_all]) + 0.3
for k in range(2):
    ax, d = axes[k], d_all[k]
    bare(ax, vlo, vhi, f"Component {k + 1}")
    ax.plot(t, mu, color=INK, lw=1.6, zorder=3)
    ax.plot(t, mu + d, color=line(k), lw=1.5, zorder=3)
    ax.plot(t, mu - d, color=line(k), lw=1.5, ls=DASH, zorder=3)
    ax.text(1.02, (mu + d)[-1], r"$+$", ha="left", va="center", fontsize=9, color=line(k))
    ax.text(1.02, (mu - d)[-1], r"$-$", ha="left", va="center", fontsize=9, color=line(k))
    ax.text(1.02, mu[-1], r"$\mu$", ha="left", va="center", fontsize=9)
ax = axes[2]
for sp in ax.spines.values():
    sp.set_visible(False)
ax.set_xticks([]); ax.set_yticks([]); ax.patch.set_alpha(0)
ax.set_xlim(0.2, 6.9); ax.set_ylim(-0.02, 1.25)
ax.annotate("", xy=(6.85, 0), xytext=(0.2, 0), arrowprops=AX)
ax.annotate("", xy=(0.2, 1.25), xytext=(0.2, 0), arrowprops=AX)
ks = np.arange(1, 7)
share = lam[:6] / lam.sum()
ax.bar(ks, share, width=0.6, color=[tint(c, 0.75) for c in STEP] + [tint(GREY, 0.5)] * 3, lw=0)
ax.plot(ks, fve[:6], "o-", color=INK, ms=3, lw=1.0, zorder=3)
ax.plot([0.2, 6.85], [1, 1], ls=DASH, lw=0.6, color=INK2, zorder=1)
ax.text(0.12, 1, "1", ha="right", va="center", fontsize=9)
for k in ks:
    ax.text(k, -0.04, f"{k}", ha="center", va="top", fontsize=9)
ax.text(6.85, -0.04, r"$k$", ha="center", va="top")
ax.text(0.35, 1.25, "Share of variance and FVE", ha="left", va="center", fontsize=9)
save(fig, "fpca_modes")

# ------------------------------------------------------------ 5. phase: the same bump at different positions
centres = np.linspace(0.3, 0.7, 7)
P = np.array([0.2 + bump(c, 1.0, 0.06) for c in centres])
A = np.array([0.2 + bump(0.5, h, 0.06) for h in np.linspace(0.75, 1.25, 7)])
W, H = 6.3, 2.3
fig, bg = canvas(W, H)
axes = row(fig, bg, (STEP[0], STEP[1]), W, H)
for k, (ax, Y, label) in enumerate(((axes[0], P, "Same height, different positions"),
                                    (axes[1], A, "Same position, different heights"))):
    bare(ax, 0.1, 1.65, label)
    for y in Y:
        ax.plot(t, y, color=tint(line(k), 0.6), lw=0.8, zorder=1)
    ax.plot(t, Y.mean(0), color=INK, lw=1.8, zorder=3)
    ax.text(0.98, 0.26, r"$\mu(t)$", ha="right", va="bottom", fontsize=9)
save(fig, "fpca_phase")

print("FVE:", np.round(fve[:4], 3), "curve", i, "scores", np.round(xi[i, :3], 2))
