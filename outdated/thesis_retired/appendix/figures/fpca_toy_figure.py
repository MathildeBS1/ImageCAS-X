"""Figures for Appendix app:fpca-toy (fig:app-fpca-toy-shapes, fig:app-fpca-toy-beta): the FPCA of the curvature profile
model and the coefficient function beta(t), worked on five made-up curves at five positions.

    python Thesis_coronary/content/appendix/figures/fpca_toy_figure.py

2026-12-16 (user: "expand the fpca analysis with the best figures from beta deep dive prioritize what my external censor
will find interesting"; plan scalable-weaving-kazoo): the toy example of the study note research_notes/FPCA toy example
deep dive/ (fpca_toy_deep_dive.tex, steps 2, 11, 13, 17, 17b and 18). The toy data, the FPCA and beta(t) are taken from
that note's script (fpca_toy_figures.py, the part before its figures), which asserts that every number equals what
helpers.fpca, helpers.fpca_score and s06_association_prediction.profile_beta return. Made up: the five curves (in
0.01 mm^-1), the coefficients psi = (0.45, -0.20, 0.10) and their SE 0.15 each (independent). No participant data.
Components in the series colours (1 yellow, 2 pink, 3 purple) as in the Results FPCA figures; participants in muted
greys, participant 1 (the one rebuilt) in ink.
fpca_toy_shapes, left to right: the five curves shifted by their own mean, with the mean curve mu; the three
eigenfunctions phi_k with their FVE; participant 1 rebuilt from mu and the first K components, K = 1, 2, 3.
fpca_toy_beta, left to right: the coefficients psi_k; the weighted shapes psi_k phi_k / sqrt(lambda_k) and their sum
beta(t); beta(t) with its simultaneous 95% band.
Writes fpca_toy_shapes.{pdf,png} and fpca_toy_beta.{pdf,png} next to this file.
"""
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
TOY = ROOT / "research_notes" / "FPCA toy example deep dive" / "fpca_toy_figures.py"
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "setup"))
from figure_colours import INK, INK2, MUTED, SERIES  # noqa: E402

# the toy data and every FPCA step, with the note's asserts against the thesis code; its figures are not drawn
_src = TOY.read_text().split("# ------------------------------------------------------------------------------------------------ figures")[0]
T = {"__file__": str(TOY), "__name__": "fpca_toy"}
exec(compile(_src, str(TOY), "exec"), T)  # noqa: S102 - the repository's own script

mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False, "axes.formatter.use_mathtext": True,
    "font.size": 10, "text.color": INK, "pdf.fonttype": 42,
})


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


def darken(hex_, a=0.3):
    c = np.array(to_rgb(hex_))
    return tuple((1 - a) * c + a * np.array(to_rgb(INK)))


W, H = 6.3, 1.85
t, K, N = T["t"], T["K"], T["N"]
COMP = [darken(c, 0.15) for c in SERIES]  # the yellow needs a little ink to show as a thin line
PEOPLE = [INK] + [tint(MUTED, a) for a in (0.75, 0.6, 0.5, 0.4)]


def row(n):
    """A figure with n rounded panel boxes and an axes inside each."""
    fig = plt.figure(figsize=(W, H))
    bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
    bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)
    L, R, gap = 0.008, 0.992, 0.012
    w = (R - L - gap * (n - 1)) / n
    axs = []
    for k in range(n):
        x0 = L + k * (w + gap)
        bg.add_patch(FancyBboxPatch((x0, 0.02), w, 0.96, transform=fig.transFigure,
                     boxstyle="round,pad=0,rounding_size=0.02", fc=tint(MUTED, 0.08), ec=tint(MUTED, 0.30), lw=0.8,
                     mutation_aspect=W / H))
        ax = fig.add_axes([x0 + 0.062, 0.21, w - 0.08, 0.62])
        ax.patch.set_alpha(0)
        axs.append(ax)
    return fig, axs


def style(ax, ylabel, xlabel=r"$t$", grid=True):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2); ax.spines[s].set_linewidth(0.6)
    ax.tick_params(length=2, width=0.6, labelsize=7, colors=INK2)
    if grid:
        ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"])
    ax.set_xlabel(xlabel, fontsize=8.5, labelpad=1)
    ax.set_ylabel(ylabel, fontsize=8.5, labelpad=2)
    ax.axhline(0, color=INK2, lw=0.5, zorder=0)


def title(ax, text):
    ax.text(0.5, 1.07, text, transform=ax.transAxes, ha="center", va="bottom", fontsize=8.5, color=INK)


def save(fig, name):
    fig.savefig(HERE / f"{name}.pdf")
    fig.savefig(HERE / f"{name}.png", dpi=200)
    plt.close(fig)
    print(f"wrote {name}.{{pdf,png}}")


def shapes():
    fig, (a1, a2, a3) = row(3)
    Xs, mu = T["Xs"], T["mu"]
    for i in range(N)[::-1]:
        a1.plot(t, Xs[i], color=PEOPLE[i], lw=1.0 if i else 1.3, marker="o", ms=2.2, zorder=3 if i == 0 else 2)
    a1.plot(t, mu, color=INK2, lw=1.0, ls=(0, (3, 2)), zorder=4)
    a1.annotate(r"$\mu$", (t[-1], mu[-1]), xytext=(3, -6), textcoords="offset points", fontsize=8.5, color=INK2)
    style(a1, r"$x_i(t)$")
    title(a1, "curves shifted by their own mean")
    for k in range(K):
        a2.plot(t, T["phi"][k], color=COMP[k], lw=1.4, marker="o", ms=2.2,
                label=rf"$\phi_{k + 1}$, {100 * T['fve'][k]:.0f}%")
    style(a2, r"$\phi_k(t)$")
    a2.legend(fontsize=6.8, frameon=False, loc="lower left", handlelength=1.4, borderaxespad=0.1)
    title(a2, "eigenfunctions and FVE")
    P = T["P"]
    a3.plot(t, Xs[P], color=INK, lw=0, marker="o", ms=4.5, zorder=5, label=r"$x_1$")
    for k in range(1, K + 1):
        a3.plot(t, T["rebuild"][k][P], color=COMP[k - 1], lw=1.3, label=rf"$K = {k}$")
    style(a3, r"$x_1(t)$")
    a3.legend(fontsize=6.8, frameon=False, loc="upper right", handlelength=1.4, borderaxespad=0.1)
    title(a3, r"participant 1 rebuilt")
    save(fig, "fpca_toy_shapes")


def beta():
    fig, (a1, a2, a3) = row(3)
    psi = T["PSI"]
    a1.bar(range(1, K + 1), psi, width=0.6, color=[tint(c, 0.55) for c in SERIES], edgecolor=COMP, lw=0.8)
    for k in range(K):
        a1.text(k + 1, psi[k] + (0.03 if psi[k] >= 0 else -0.04), f"{psi[k]:.2f}", ha="center",
                va="bottom" if psi[k] >= 0 else "top", fontsize=7, color=INK2)
    style(a1, r"$\psi_k$", xlabel="component", grid=False)
    a1.set_xticks(range(1, K + 1)); a1.set_xlim(0.4, K + 0.6); a1.set_ylim(-0.32, 0.58)
    title(a1, "coefficient per SD of the score")
    for k in range(K):
        a2.plot(t, T["beta_parts"][k], color=COMP[k], lw=1.1, marker="o", ms=2.0,
                label=rf"$\psi_{k + 1}\phi_{k + 1}/\sqrt{{\lambda_{k + 1}}}$")
    a2.plot(t, T["beta"], color=INK, lw=1.8, label=r"$\beta(t)$")
    style(a2, "")
    a2.set_ylim(-0.25, 0.5)  # room above the curves for the legend
    a2.legend(fontsize=6.3, frameon=False, loc="upper center", ncol=2, handlelength=1.2, borderaxespad=0.0,
              labelspacing=0.25, columnspacing=0.8)
    title(a2, r"weighted shapes summed into $\beta(t)$")
    a3.fill_between(t, T["lo"], T["hi"], color=tint(MUTED, 0.35), lw=0)
    a3.plot(t, T["beta"], color=INK, lw=1.8)
    style(a3, r"$\beta(t)$")
    title(a3, "simultaneous 95% band")
    save(fig, "fpca_toy_beta")


if __name__ == "__main__":
    shapes()
    beta()
    print("beta:", np.round(T["beta"], 3), "psi z_1 = int d_1 beta:", round(float(T["Z"][T["P"]] @ T["PSI"]), 3),
          "FVE:", np.round(T["fve"][:K], 3))
