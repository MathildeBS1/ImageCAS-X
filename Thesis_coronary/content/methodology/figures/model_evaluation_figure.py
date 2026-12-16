"""Figure for Section sec:method-added-value (fig:method-evaluation; first 2026-11-23, redrawn 2026-11-30 as a
cross-validation diagram after Fig. S4 of the user's bachelor article, then in the style of the other Methods
figures on 2026-11-30).

    python Thesis_coronary/content/methodology/figures/model_evaluation_figure.py

Schematic, no data. Three numbered cards in the style of fig:method-overview (method_overview_figure.py: white cards
with a DTU red line, DTU red head bars with white bold text), read left to right, no arrows between them:
  1 Cross-validation  the participants divided into ten groups (columns), one row per fold, the held-out group of
                      each fold in DTU red, the training groups grey; 'repeated 50 times' under the grid
  2 Held-out risks    the binary outcome as in card 4 of fig:method-overview (a real LAD piece of ImageCAS-X scan 195
                      with plaque, 1, above a plaque-free one, 0), each followed by its held-out risks as
                      red dots on a risk axis from 0 to 1, higher for those who developed plaque
  3 Added value       the three measures as miniatures, base model grey and extended black as in fig:method-overview:
                      ROC curves (C-statistic), a calibration plot (observed against predicted risk near the
                      diagonal) and two bars (Brier score, lower for the extended model)
Made-up: the risks (fixed seed), the ROC curves, the calibration points and the bar heights. The arteries come
from method_overview_figure.plaque_artery (its docstring says how they are drawn). Drawn at the text width,
5.12 in. Writes model_evaluation_figure.{pdf,png} next to this file.

2026-12-06 (user): "less generic, fit the style of the other figures and use DTU red": the cards and head bars of
fig:method-overview; held out in DTU red instead of purple (DTU red is otherwise a frame colour only, figure_colours);
the plain 'outcome' label replaced by the outcome arteries and the held-out risks, and the three measures drawn.
2026-12-16 (user, plan graceful-mapping-avalanche): the "1" artery with any plaque (method_overview_figure.ANY),
as card 4 of fig:method-overview, instead of obstructive plaque.
"""
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "setup"))
sys.path.insert(0, str(HERE))
from figure_colours import DTU_RED, INK, INK2, MUTED  # noqa: E402
import method_overview_figure as mo  # noqa: E402

mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"],
    "mathtext.fontset": "cm", "axes.unicode_minus": False, "axes.formatter.use_mathtext": True,
    "font.size": 10, "text.color": INK, "pdf.fonttype": 42,
})


def tint(hex_, a):
    c = np.array(to_rgb(hex_))
    return tuple(1 - a * (1 - c))


W, H = 5.12, 1.40  # inches; W is the text width
CH = 1.18  # card height
Y0 = 0.04
CW = (1.95, 1.45, 1.56)
GAP = 0.08
HEAD_GAP, HEAD_H, HEAD = mo.HEAD_GAP, mo.HEAD_H, mo.HEAD
SMALL = 7.5
HELD = DTU_RED
FIT = tint(MUTED, 0.28)
BASE, EXT = MUTED, INK
STAGES = ("1. Cross-Validation", "2. Held-Out Risks", "3. Added Value")


class Card(mo.Card):
    """The card of method_overview_figure.py at this figure's height."""

    def corners(self):
        return np.array([self.pt(0, 0), self.pt(self.w, 0), self.pt(self.w, CH), self.pt(0, CH)])

    def draw(self, head):
        ax = self.ax
        ax.add_patch(Polygon(self.corners(), closed=True, fc="white", ec=DTU_RED, lw=1.1, zorder=1))
        top = self.y0 + CH + HEAD_GAP
        ax.add_patch(FancyBboxPatch((self.x0, top), self.w, HEAD_H, boxstyle="round,pad=0,rounding_size=0.01",
                                    fc=DTU_RED, ec=DTU_RED, lw=0.6, zorder=2))
        ax.text(self.x0 + self.w / 2, top + HEAD_H / 2, head, ha="center", va="center", fontsize=HEAD,
                color="white", fontname="cmb10", zorder=3)


def card_folds(card):
    """Ten folds by ten groups, the held-out group of each fold red; group numbers above, fold numbers left."""
    K, bw, bh, gx, gy = 10, 0.122, 0.060, 0.016, 0.020
    a0, btop = 0.30, CH - 0.17
    for r in range(K):
        b = btop - (r + 1) * bh - r * gy
        for k in range(K):
            card.ax.add_patch(Rectangle(card.pt(a0 + k * (bw + gx), b), bw, bh, fc=HELD if k == r else FIT,
                                        ec="none", zorder=4))
        card.text(a0 - 0.06, b + bh / 2, f"{r + 1}", ha="right", fontsize=5.5)
    for k in range(K):
        card.text(a0 + k * (bw + gx) + bw / 2, btop + 0.06, f"{k + 1}", fontsize=5.5)
    card.text(a0 - 0.06, btop + 0.06, "fold", ha="right", fontsize=5.5, color=MUTED)
    # the repeats, under the grid
    card.text(a0 + (K * (bw + gx) - gx) / 2, 0.09, r"repeated $50$ times", fontsize=6)


def card_risks(card, sc, rng):
    """The binary outcome (1 above 0), each with its held-out risks as red dots on a 0-1 axis."""
    a_art, a_ax0, a_ax1 = (0.04, 0.56), 0.74, card.w - 0.08
    rows = ((0.60, mo.ANY, "1", rng.beta(4, 5, 14)), (0.12, 0.0, "0", rng.beta(2, 7, 24)))
    for b0, amount, lab, risks in rows:
        b1 = b0 + 0.40
        mo.plaque_artery(card, (a_art[0], b0, a_art[1], b1), sc, 8.0, 18.0, amount=amount)
        card.text(a_art[1] + 0.06, (b0 + b1) / 2, lab, color=INK)
        bm = (b0 + b1) / 2 - 0.06
        x = a_ax0 + risks * (a_ax1 - a_ax0)
        y = bm + 0.05 + rng.uniform(-0.035, 0.035, len(risks))
        card.ax.scatter(*card.M.transform(np.c_[x, y]).T, s=4, color=HELD, lw=0, alpha=0.85, zorder=6)
        card.ax.plot(*np.array([card.pt(a_ax0, bm), card.pt(a_ax1, bm)]).T, color=INK2, lw=0.5, zorder=5)
        for v, s in ((0, "0"), (1, "1")):
            a = a_ax0 + v * (a_ax1 - a_ax0)
            card.ax.plot(*np.array([card.pt(a, bm), card.pt(a, bm - 0.025)]).T, color=INK2, lw=0.5, zorder=5)
            card.text(a, bm - 0.08, s, fontsize=5.5)
    card.text((a_ax0 + a_ax1) / 2, 0.06, "risk", fontsize=6)


def card_measures(card):
    """C-statistic (ROC), calibration and Brier score; base grey, extended black."""
    ax, pw, b0 = card.ax, 0.40, 0.30
    xs = (0.08, 0.08 + pw + 0.10, 0.08 + 2 * (pw + 0.10))
    t = np.linspace(0, 1, 60)
    # ROC
    T = card.region((xs[0], b0, xs[0] + pw, b0 + pw), (0, 0), (1, 1))
    ax.plot(t, t, color=MUTED, lw=0.5, ls=(0, (2, 1.5)), zorder=6, transform=T)
    ax.plot(t, t ** 0.55, color=BASE, lw=0.9, zorder=6, transform=T)
    ax.plot(t, t ** 0.42, color=EXT, lw=0.9, zorder=6, transform=T)
    mo.axes_lines(ax, T, 0, 1, 0, 1)
    # calibration
    T = card.region((xs[1], b0, xs[1] + pw, b0 + pw), (0, 0), (1, 1))
    ax.plot(t, t, color=MUTED, lw=0.5, ls=(0, (2, 1.5)), zorder=6, transform=T)
    p = np.linspace(0.1, 0.9, 6)
    ax.plot(p, 0.08 + 0.55 * p + 0.25 * p ** 2, "o-", ms=2.0, lw=0.6, color=BASE, zorder=6, transform=T)
    ax.plot(p, p + 0.03 * np.sin(6 * p), "o-", ms=2.0, lw=0.6, color=EXT, zorder=7, transform=T)
    mo.axes_lines(ax, T, 0, 1, 0, 1)
    # Brier score
    T = card.region((xs[2], b0, xs[2] + pw, b0 + pw), (0, 0), (1, 1))
    for x, h, c in ((0.3, 0.75, BASE), (0.7, 0.55, EXT)):
        ax.add_patch(Rectangle((x - 0.13, 0), 0.26, h, fc=c, ec="none", zorder=6, transform=T))
    mo.axes_lines(ax, T, 0, 1, 0, 1)
    for x, s in zip(xs, ("C-statistic", "calibration", "Brier score")):
        card.text(x + pw / 2, b0 - 0.10, s, fontsize=6)
    # the key: base grey, extended black
    for k, (c, s) in enumerate(((BASE, "base"), (EXT, "extended"))):
        a = 0.40 + k * 0.52
        ax.plot(*np.array([card.pt(a, CH - 0.17), card.pt(a + 0.12, CH - 0.17)]).T, color=c, lw=1.0, zorder=6)
        card.text(a + 0.16, CH - 0.17, s, ha="left", fontsize=6)


def main():
    sc = mo.Scan(mo.SCAN_ID)
    rng = np.random.default_rng(5)
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off(); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal")
    x = (W - sum(CW) - GAP * (len(CW) - 1)) / 2
    cards = []
    for w, head in zip(CW, STAGES):
        c = Card(ax, x, Y0, w)
        c.draw(head)
        cards.append(c)
        x += w + GAP
    card_folds(cards[0])
    card_risks(cards[1], sc, rng)
    card_measures(cards[2])
    out = Path(__file__).with_suffix("")
    fig.savefig(f"{out}.pdf", dpi=400)
    fig.savefig(f"{out}.png", dpi=250)
    plt.close(fig)
    print(f"wrote {out.name}.{{pdf,png}}")


if __name__ == "__main__":
    main()
