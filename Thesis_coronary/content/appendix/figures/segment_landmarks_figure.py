"""Figure for Appendix sec:app-split (fig:app-segments): the landmark rule that divides each artery into segments.

    python Thesis_coronary/content/appendix/figures/segment_landmarks_figure.py

2026-12-07 (user: "keep the rules simple to explain. add some figures in the style that visualises each common
rule"; plan virtual-noodling-fog): the main rule of each artery, one panel per artery, no fallbacks.
Made-up planar arteries (no patient data); the boundaries come from the thesis code, helpers.landmark_cuts, given
each artery's centerline, arc length and its side branches as (position, length, label), the form helpers.branches
returns. Panels, left to right:
- LAD from the bifurcation point O (LM stub in grey), D1 and D2 leaving to one side: proximal O to D1, mid D1 to D2,
  distal D2 to the end.
- LCx from O along the AV groove, OM1 and OM2 leaving towards the apex: proximal O to OM1, mid OM1 to OM2, distal
  OM2 to the end.
- RCA from the ostium, bending in its proximal and distal parts and straight in the mid, the PDA leaving at the crux:
  the acute margin at 0.67 of the distance from the ostium to the PDA origin; proximal to half way to the acute
  margin, mid to the acute margin, distal to the PDA origin. The RCA beyond the PDA origin is grey.
Segments in the proximal, mid and distal colours, side branches grey, a short tick across the artery at each
boundary. Writes segment_landmarks_figure.{pdf,png} next to this file.
"""

import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch, Polygon

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "CGPS_data" / "thesis_final"))
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "setup"))
from helpers import RCA_ACUTE_FRAC, landmark_cuts  # noqa: E402
from figure_colours import INK, INK2, MUTED, SERIES  # noqa: E402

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


STEP = 0.5  # mm, as the CoronaryExplorer centerlines
GREY = tint(MUTED, 0.55)


# ---------------------------------------------------------------- made-up arteries
def vessel(start, heading, length):
    """Planar centerline from start in STEP mm steps; heading(s) in degrees at arc length s."""
    s = np.arange(0, length + STEP / 2, STEP)
    h = np.radians(heading(s[:-1]))
    Y = np.vstack([start, start + np.cumsum(np.c_[np.cos(h), np.sin(h)] * STEP, axis=0)])
    return Y, s


def smooth_turn(s, s0, s1, a0, a1):
    """Heading turning smoothly from a0 to a1 between arc lengths s0 and s1."""
    u = np.clip((s - s0) / (s1 - s0), 0, 1)
    return a0 + (a1 - a0) * (3 * u ** 2 - 2 * u ** 3)


def side_branch(Y, s, at, turn, length, bend=0.0):
    """A side branch leaving the centerline Y at arc length `at`, `turn` degrees from its heading."""
    i = int(np.searchsorted(s, at))
    d = Y[i + 1] - Y[i]
    h0 = np.degrees(np.arctan2(d[1], d[0])) + turn
    return vessel(Y[i], lambda u: h0 + bend * u, length)[0]


def cuts(artery, Y, s, br):
    """(pm, md, end) of the thesis code for the centerline Y with side branches br = [(position, length, label)]."""
    pm, md, end, rule = landmark_cuts(artery, np.arange(len(Y)), np.c_[Y, np.zeros(len(Y))], br, s)
    return pm, md, end, rule


O = np.zeros(2)
LAD, s_lad = vessel(O, lambda s: -100 + 12 * np.sin(s / 30), 95)
D = {"D1": (24.0, 30.0, -48), "D2": (52.0, 24.0, -45)}
br_lad = [(at, ln, name.lower()) for name, (at, ln, _) in D.items()]
LM = vessel(O, lambda s: 60 + 0 * s, 9)[0]
STUB = {"LAD": vessel(O, lambda s: 195 + 0 * s, 10)[0], "CX": vessel(O, lambda s: -100 + 0 * s, 10)[0]}  # other daughter

CX, s_cx = vessel(O, lambda s: smooth_turn(s, 0, 55, 195, 265), 68)
OM = {"OM1": (20.0, 26.0, 55), "OM2": (42.0, 22.0, 50)}
br_cx = [(at, ln, name.lower()) for name, (at, ln, _) in OM.items()]

CRUX = 104.0
RCA, s_rca = vessel(O, lambda s: smooth_turn(s, 6, 32, -15, -88) + smooth_turn(s, 78, 102, 0, -80), CRUX + 16)
br_rca = [(CRUX, 30.0, "pda")]

panels = [
    ("LAD", LAD, s_lad, br_lad, {k: side_branch(LAD, s_lad, at, t, ln) for k, (at, ln, t) in D.items()}),
    ("CX", CX, s_cx, br_cx, {k: side_branch(CX, s_cx, at, t, ln, 0.5) for k, (at, ln, t) in OM.items()}),
    ("RCA", RCA, s_rca, br_rca, {"PDA": side_branch(RCA, s_rca, CRUX, 70, 30, -0.4)}),
]
CUTS = {a: cuts(a, Y, s, br) for a, Y, s, br, _ in panels}

# the figure must show what the code does: boundaries at the landmarks
assert np.allclose(CUTS["LAD"][:2], (D["D1"][0], D["D2"][0])), CUTS["LAD"]
assert np.allclose(CUTS["CX"][:2], (OM["OM1"][0], OM["OM2"][0])), CUTS["CX"]
assert np.isclose(CUTS["RCA"][2], CRUX) and np.isclose(CUTS["RCA"][1], RCA_ACUTE_FRAC * CRUX), CUTS["RCA"]
assert np.isclose(CUTS["RCA"][0], RCA_ACUTE_FRAC * CRUX / 2), CUTS["RCA"]


# ---------------------------------------------------------------- drawing
def band(Y, r):
    """Outline of a lumen of radius r around the planar centerline Y."""
    t = np.gradient(Y, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    n = np.c_[-t[:, 1], t[:, 0]]
    return np.vstack([Y + r * n, (Y - r * n)[::-1]])


def tube(ax, Y, r, col, z=1):
    ax.add_patch(Polygon(band(Y, r), closed=True, fc=tint(col, 0.55), ec=darken(col, 0.25), lw=0.6, zorder=z,
                         joinstyle="round"))


def tick(ax, Y, s, at, r):
    i = min(int(np.searchsorted(s, at)), len(Y) - 2)
    d = (Y[i + 1] - Y[i]) / np.linalg.norm(Y[i + 1] - Y[i])
    n = np.r_[-d[1], d[0]]
    ax.plot(*np.c_[Y[i] - 1.9 * r * n, Y[i] + 1.9 * r * n], color=INK, lw=0.9, solid_capstyle="round", zorder=6)


def point_at(Y, s, at):
    return Y[min(int(np.searchsorted(s, at)), len(Y) - 1)]


W, H = 6.3, 2.75
fig = plt.figure(figsize=(W, H))
L, R, GAP, PB, PT = 0.015, 0.985, 0.02, 0.13, 0.98
widths = (0.33, 0.33, 0.34)
avail = R - L - 2 * GAP
x0s = L + np.r_[0, np.cumsum(np.array(widths[:-1]) * avail + GAP)]
bg = fig.add_axes([0, 0, 1, 1], zorder=-5)
bg.set_axis_off()
bg.set_xlim(0, 1)
bg.set_ylim(0, 1)
for x0, w in zip(x0s, widths):
    bg.add_patch(FancyBboxPatch((x0, PB), w * avail, PT - PB, transform=fig.transFigure,
                                boxstyle="round,pad=0,rounding_size=0.02", fc=tint(MUTED, 0.08),
                                ec=tint(MUTED, 0.30), lw=0.8, mutation_aspect=W / H))

RADIUS = {"LAD": 1.7, "CX": 1.5, "RCA": 1.9}
NAME = {"LAD": "LAD", "CX": "LCx", "RCA": "RCA"}
for k, (a, Y, s, br, sides) in enumerate(panels):
    ax = fig.add_axes([x0s[k] + 0.01, PB + 0.02, widths[k] * avail - 0.02, PT - PB - 0.04])
    ax.set_axis_off()
    ax.set_aspect("equal", adjustable="datalim")
    r = RADIUS[a]
    pm, md, end, _ = CUTS[a]
    for name, B in sides.items():
        tube(ax, B, 0.75 * r, GREY, z=0)
        tip = B[-1] + 2.5 * (B[-1] - B[-4]) / np.linalg.norm(B[-1] - B[-4])
        ax.text(*tip, name, ha="center", va="center", fontsize=8, color=INK2)
    if a in ("LAD", "CX"):
        tube(ax, LM, 2.0, GREY, z=0)
        tube(ax, STUB[a], 0.85 * RADIUS["CX" if a == "LAD" else "LAD"], GREY, z=0)
    for p, (lo, hi) in enumerate(((0, pm), (pm, md), (md, end))):
        m = (s >= lo - STEP / 2) & (s <= hi + STEP / 2)
        tube(ax, Y[m], r, SERIES[p], z=2)
    if end < s[-1]:  # the RCA beyond the PDA origin
        tube(ax, Y[s >= end - STEP / 2], 0.85 * r, GREY, z=1)
    for at in (pm, md) + ((end,) if a == "RCA" else ()):
        tick(ax, Y, s, at, r)
    ax.plot(*Y[s <= (end if a == "RCA" else s[-1])].T, color=darken(MUTED, 0.2), lw=0.5, zorder=3)
    ax.plot(*Y[0], "o", ms=3.2, color=INK, mec="white", mew=0.6, zorder=7)
    if a == "RCA":  # beside its straight mid part, clear of the grey part beyond the crux
        ax.text(*(point_at(Y, s, 52) + [-3.5, 0]), NAME[a], ha="right", va="center", fontsize=9, color=INK)
    else:
        ax.text(*(Y[-1] + 2.5 * (Y[-1] - Y[-4]) / np.linalg.norm(Y[-1] - Y[-4])), NAME[a], ha="center",
                va="center", fontsize=9, color=INK)
    if a == "RCA":
        ax.text(*(Y[0] + [-2.2, 2.6]), "ostium", ha="right", va="bottom", fontsize=8, color=INK2)
        q = point_at(Y, s, md)
        ax.text(*(q + [3.2, 0]), f"acute margin,\n{RCA_ACUTE_FRAC:.2f} of the way\nto the PDA origin", ha="left",
                va="center", fontsize=7.5, color=INK2, linespacing=1.1)
        q = point_at(Y, s, pm)
        ax.text(*(q + [3.2, 0]), "half way to the\nacute margin", ha="left", va="center", fontsize=7.5,
                color=INK2, linespacing=1.1)
    else:
        ax.text(*(Y[0] + ([2.0, -1.0] if a == "LAD" else [1.2, 2.2])), "$O$", ha="left",
                va="top" if a == "LAD" else "bottom", fontsize=9)
        ax.text(*(LM[-1] + [0.8, 1.2]), "LM", ha="left", va="bottom", fontsize=8, color=INK2)
    pts = np.vstack([Y] + list(sides.values()) + ([LM, STUB[a]] if a != "RCA" else []))
    lo, hi = pts.min(0) - 6, pts.max(0) + 6
    if a == "RCA":
        hi[0] += 22
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])

key = fig.add_axes([0, 0, 1, PB], zorder=1)
key.set_axis_off()
key.set_xlim(0, 1)
key.set_ylim(0, 1)
for p, (name, x) in enumerate(zip(("proximal", "mid", "distal"), (0.33, 0.47, 0.58))):
    key.add_patch(FancyBboxPatch((x, 0.36), 0.025, 0.26, boxstyle="round,pad=0,rounding_size=0.006",
                                 fc=tint(SERIES[p], 0.55), ec=darken(SERIES[p], 0.25), lw=0.6,
                                 mutation_aspect=W * PB / H))
    key.text(x + 0.033, 0.49, name, ha="left", va="center", fontsize=8, color=INK2)

out = Path(__file__).with_suffix("")
fig.savefig(f"{out}.pdf")
fig.savefig(f"{out}.png", dpi=200)
print({a: tuple(round(float(v), 1) for v in c[:3]) for a, c in CUTS.items()})
