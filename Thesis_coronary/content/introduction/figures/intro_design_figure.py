"""Figure for the Introduction (fig:intro-design, ch:introduction, 2026-12-02): baseline and follow-up scan of one individual.

    python Thesis_coronary/content/introduction/figures/intro_design_figure.py

2026-12-02 (user): an overall figure for the Introduction showing that the thesis predicts plaque at a follow-up
scan; layout "same person twice" (no participant who stays free, no model details, those are in fig:method-models).
2026-12-02 (user, after reports/Introduction figure design.md and the overview-figures skill): artery labels removed
(LM, LAD, LCx, RCA are not defined in the Introduction); plaque enlarged as the answer element; the three features
drawn on the baseline tree (green angle arc, two diameter ticks, a darker traced RCA bend (now the LCx)); heads 'Baseline visit' and
'Follow-up visit' with parallel status lines, so the risk factors no longer sit under a 'CCTA' head; height 2.75 in.
2026-12-02 (user: "improve figure 1.1 using another scan [than 947] ... no repeat scan, use the same twice ... have it
be grey ... go together with the 3 models"): the made-up tree replaced by the real tree of ImageCAS-X scan SCAN_ID,
drawn twice in grey by the renderer of intro_question_figures.py, seen from 30 degrees right anterior oblique
(VIEW) so the angle at the left main opens up. ImageCAS-X has one scan per patient, so the follow-up panel is the same tree with a made-up
plaque: the outer wall of the proximal LAD (the side away from the LCx), 6 to 16 mm from the bifurcation, coloured
in the plaque colour (6 to 22 mm). The features on the baseline tree come from the thesis code: the angle arc between the
directions of helpers.artery_direction, the cross-sections of helpers.section at 7.5 mm, and the
LCx stretch with the highest average curvature (curvature_feature) traced darker.
2026-12-02 (user: "make a visual difference in the baseline where we know it is plaque free ... and we are unsure
what happened 10 years later ... remove the text as much as possible"): the baseline tree drawn in full with a check
mark, the follow-up tree faded in a dashed box with a faint plaque and a question mark; only the heads 'Baseline' and
'Follow-up' and '~10 years' remain (the feature words, status lines and risk factors are in the caption).
2026-12-02 (user): the feature marks, the check mark and the question mark removed; the whole follow-up tree shaded
in the plaque colour (where plaque develops is not known in advance), so plaque_vertices, bendiest, measurements and
check are gone.
2026-12-02 (user: "more clear that the coloured part is the unknown, but not childish with a question mark"): the
follow-up tree hatched with diagonal stripes of the plaque colour, the usual mark for 'not determined'.
2026-12-02 (user): scan 195, the tree of the bifurcation panel, seen from 40 degrees left anterior oblique (TREE),
where its arteries do not overlap; VIEW (30 degrees right anterior oblique) is no longer used.
2026-12-02 (user: "a text that says grey = known plaque free and on the other unknown. use a color that makes
sense"): a key at the bottom of each panel ("known to be free of plaque", "unknown"); the follow-up stripes now
alternate grey and the light plaque colour (either can be the case) instead of two shades of the plaque colour.
2026-12-02 (user: "elevate the introduction figure ... make real drawings of all the covariates taken from the scan
to predict the unknown in follow up"; plan: a middle column): three panels. The middle panel holds three real
close-ups of scan 195, each computed by the thesis code: the angle at the left main division (bifurcation_angle: the
eleven points 5 to 10 mm, the fitted lines, the angle), the two cross-sections at 7.5 mm (helpers.section)
with the median diameters (surface_diameters), and the bendiest point of the LCx (curvature_feature: the chord
points 5 mm behind and ahead and the circle through the three points). Dashed boxes on the baseline tree mark where
they come from. The risk factors, measured at the visit and not on the scan, are one line below the column.
2026-12-02 (user: "have different figures so the readers can understand ... that the baseline holds the sex, age and
so on ... then another figure with only the angle and the asymmetry and then a third with the curvature. use figure
1.2 for the second and third ... the left and right will be repeat in all 3 figures"): three figures in one frame,
written by frame(). The close-up column of the previous version is gone; the middle panels are the risk factors
(drawn glyphs), draw_bifurcation and draw_curvature of intro_question_figures.py (the two panels of the former
intro_models), on scan 195 as the side panels, except the curvature panel: scan 195 foreshortens its LAD in
that view, so it stays on scan 947.
2026-12-02 (user: "in figure 1.1 change the width in the middle to be half, stack all 6 on top of each other so the
baseline and follow up trees take center stage"): intro_design_figure only, PANELS_DESIGN: the middle panel half as
wide (0.23), the six risk factors in one column, the two tree panels 0.34 wide. The two model figures keep PANELS.
2026-12-02 (user: "can the asymmetry be made clearer and call it Diameter instead of just D"): scan 18 (LAD 2.4 mm,
LCx 1.6 mm) instead of 195; the close-up labels read 'LAD diameter' and 'LCx diameter', with an inset of the two
diameters as circles to scale.
2026-12-02 (user: "go back, the other version was better, keep only diameter"): scan 195 again and no inset; the
labels keep 'LAD diameter' and 'LCx diameter'.
2026-12-02 (user): the follow-up stripes red (figure_colours.RED, used for nothing else) instead of the plaque
colour; the baseline key reads 'plaque free'.
2026-12-02 (user): the curvature panel on scan SCAN_ID too, as every other panel (was 947).
Panels, left to right (no letters), the same in all three figures except the middle:
- Baseline: the tree in grey; key "plaque free". In the bifurcation figure a dashed box marks the
  left main division.
- Middle: intro_design_figure "Risk factors" (age, sex, smoking, blood pressure, total and HDL cholesterol);
  intro_bifurcation "Bifurcation model"; intro_curvature "Curvature model".
- Follow-up, about 10 years later: the same tree, striped grey and plaque colour; key "unknown".
2026-12-02 (user: "make a vertical figure ... baseline -> 6 risk factors -> split into two (bifurcation and
curvature) come back to follow up scan ... replace figure 1.1, 1.2 and 1.3"): one vertical flow figure, vertical().
Top to bottom: Baseline (grey tree, key "plaque free"); the six risk factors in one row; the split into the
Bifurcation model (draw_bifurcation) and the Curvature model (draw_curvature, the wider panel); the two joining at
the Follow-up ("about 10 years later", red-striped tree, key "unknown"). Arrows fork after the risk factors and merge
before the follow-up. frame(), the column of risk factors and the outputs intro_bifurcation and intro_curvature are
gone. Drawn 6.3 x 7.4 in, so at the text width of 130 mm it prints about 6 in high with room for the caption.
2026-12-02 (user: "more cohesive ... change the look of the arrows, don't have individual boxes, look at the rest of
the thesis; this is the reader's main figure"): one background panel instead of five boxes (as
model_evaluation_figure.py); orthogonal INK2 connectors: a stem from the baseline, a fork into the two models, a
bracket from the two models into the follow-up (as the bracket of model_evaluation_figure.py), its stem labelled
'about 10 years later'; the baseline and follow-up trees the same size on one axis.
2026-12-02 (user): the diameters drawn as see-through cylinders (no 'LAD diameter 1.9 mm' text, no value of theta);
under each model head its feature ('angle and asymmetry', 'average curvature'); a third model, the curvature
profile model ('shape of the curvature profile'), shares the curvature tree with the curvature model, so the fork
and the bracket have three branches and no figure is added.
2026-12-02 (user: "find a better way to write the added geometric features ... duplicate the angle line and write
angle beside it, duplicate the cylinder and write asymmetry below the model, similar under the curvature; show
that curvature is what is measured, no circle"): the feature words under the heads replaced by a row of drawn keys
under the models (green arc 'angle', two see-through cylinders 'asymmetry', one bar per segment 'average
curvature', the real proximal LAD profile 'curvature profile'); the curvature tree coloured by segment with the
colour stronger where the artery bends (intro_question_figures.curvature_colours).
2026-12-02 (user: "go back, this is much worse; don't change the figures, maybe use background shading instead of
only arrows"): the schematic model row undone; soft shading without outline behind the model row, one area for
the bifurcation model and one shared by the two curvature models.
2026-12-02 (user: "move the small figures above and shade them in with its model name, remove the shading from
the trees"): the feature keys sit under each model name, and the shading covers name and keys only, one area per
model; the drawings below are unshaded.
2026-12-02 (user: "find better small figures for the risk factors"): the speedometer gauge replaced by a blood
pressure cuff with its dial, and the two water drops by two capped blood sample tubes, the HDL tube filled lower
(HDL is part of the total cholesterol).
2026-12-02 (user: "unknown plaque state"): the follow-up key reads 'plaque state unknown', the pair of 'plaque free'.
2026-12-05 (user: "move the whole tree in the middle ... zoom in to fit the LAD and only have that in colors, lose the
arteries that are not in view"): the whole curvature tree sits under the Curvature model only (CURV); under the
Curvature profile model a close-up of the LAD (PROF, draw_lad), seen along the LAD's best-fitting plane
(plane_view; in the view of the whole tree the proximal and mid LAD are foreshortened), its three segments coloured as
in curvature_colours and every other vessel grey. The RCA and its branches, which lie over the LAD in this view, are
left out; the vessels of the left tree are cut off at the edge of the close-up.
2026-12-05 (user: "turn in a bit more around so the LAD is in the center, have the full tree be in the center even
though it won't be directly under. add a header Geometry association and predictive value to incident obstruction
plaque"): the close-up turned TURN = 25 degrees about the vertical of its view, so the LAD stands clear of the
other left-tree vessels; the whole curvature tree centred on the page (CURV), no longer under its model name; a head
'Geometry association and predictive value for incident obstructive coronary plaque' between the risk factors and the
fork into the models, on the stem; the baseline tree and the risk factors moved up to make room.
2026-12-05 (user: "turn the lad 90 degrees to make it more head on, make the middle bigger"): TURN 65 degrees (the
quarter turn that still looks from the front, as the whole tree; -115 shows it mirrored from behind); the whole
curvature tree drawn larger (CURV 0.36 wide, down to just above the bracket).
2026-12-05 (user: "fix the LAD label and remove the dot also cut the last part of the LCx that goes a little away
under the header and then comes back in ... move the full tree ... a little to the right"): in the close-up only the
piece of the surface that is connected to the LAD inside the close-up is drawn (keep_connected), so a cut-off branch
end and the LCx where it re-enters the frame are gone, with their centerlines; the LAD label of the whole tree moved
off the vessel to the left of the LAD's end (draw_tree); CURV moved 0.02 to the right.
2026-12-05 (user: "the same amount of space between the left and the right figure, so the tree is in the middle"):
CURV moved to 0.383, the place of the first centring (user: a later, larger shift was "too severe").
2026-12-05 (user: "it should be the very top over baseline and in bold"): the geometry head moved from the stem
between the risk factors and the models to the top of the figure, in bold (Computer Modern bold, cmb10); the
baseline tree and the risk factors moved down into the freed room.
2026-12-05 (user: "more space between the header and baseline"): the Baseline head 0.015 lower, the baseline tree
slightly smaller below it.
2026-12-10 (user, after Kit Mills Bransby's Overleaf comment: "the flow of information seems a little odd ... a top
row that is baseline (left) to follow up (right) with the question ... show visually what plaque formation looks like
... below the baseline ... traditional risk factors (score2) and then geometric models ... arrows pointing right to
show what they are predicting ... and then a arrow back up to the follow up part"): design() replaces vertical().
Top: the question in bold, Baseline (grey) -> 'about 10 years later' -> Follow-up (red stripes). Under the baseline:
the risk factors (shaded) and one row per model, its name and feature keys shaded on the left and its drawing on the
right ('Bifurcation models' covers the bifurcation and the bifurcation interaction model, both on the angle and the
asymmetry). Each row points right into the Outcome column: the same tree with a drawn plaque (red, RCA 20 to 45 mm,
plaque_colours; drawn, not measured) 'plaque developed', or grey 'no plaque'; the Outcome points up to the follow-up.
Outcome wording: plaque development (user, 2026-12-10), not incident obstructive coronary plaque.
2026-12-10 (user: "there is no bifurcation interaction model"): head 'Bifurcation model', singular.
Writes intro_design_figure.{pdf,png} next to this file.
"""
import io
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from types import SimpleNamespace

from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from matplotlib.colors import to_rgb
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "setup"))
from figure_colours import RED  # noqa: E402
from intro_question_figures import (ANG_COL, GREY, INK, INK2, MUTED, SERIES, TREE, Scan, basis,  # noqa: E402
                                    curvature_colours, curvature_profile, darken, draw_bifurcation, draw_curvature,
                                    panel_box, plane_view, project, render, segment_mean, tint, view)

SCAN_ID = "195"  # one individual in every panel
W, H = 6.3, 7.4
GLYPH = darken(MUTED, 0.25)  # the risk-factor glyphs
LIGHT = tint(MUTED, 0.55)

# drawing areas as (x0, w, y0, h) in figure fractions, all on one background panel (layout of 2026-12-10, Kit)
BASE = (0.10, 0.40, 0.800, 0.120)  # top row: the baseline tree (left) ...
FOLLOW = (0.63, 0.38, 0.800, 0.120)  # ... and the follow-up tree (right), the same size
KEYS_TOP = 0.782  # the keys under the two trees
RISK = (0.02, 0.60, 0.632, 0.115)  # under the baseline: the six risk factors (shaded, head and glyphs)
ROWS = {"bif": (0.440, 0.180), "curv": (0.245, 0.180), "prof": (0.050, 0.180)}  # (y0, h) of the model rows
KEYBOX = (0.02, 0.27)  # (x0, w) of the shaded head and features of each model row
DRAW = (0.30, 0.32)  # (x0, w) of each model's drawing, right of its shaded box
OUT = (0.67, 0.31, 0.050, 0.570)  # the outcome column, right of the model rows, under the follow-up tree
TURN = np.radians(65)  # the LAD close-up turned about its vertical, so the LAD stands clear of the other vessels
MODELS = {"bif": "Bifurcation model", "curv": "Curvature model", "prof": "Curvature profile model"}


# ---------------------------------------------------------------- the risk factors, as small flat glyphs
def hourglass(ax, x, y, r):
    for sgn in (1, -1):
        ax.add_patch(Polygon([(x - r * 0.7, y + sgn * r), (x + r * 0.7, y + sgn * r), (x, y)], fc=LIGHT, ec=GLYPH,
                             lw=0.9, joinstyle="round"))
    ax.add_patch(Polygon([(x - r * 0.4, y - r * 0.95), (x + r * 0.4, y - r * 0.95), (x, y - r * 0.45)], fc=GLYPH,
                         ec="none"))
    for sgn in (1, -1):
        ax.plot([x - r * 0.85, x + r * 0.85], [y + sgn * r] * 2, color=GLYPH, lw=1.4, solid_capstyle="round")


def sex(ax, x, y, r):
    a = r * 0.42
    cf, cm = (x - r * 0.45, y + r * 0.15), (x + r * 0.45, y - r * 0.05)
    for c in (cf, cm):
        ax.add_patch(Circle(c, a, fc="none", ec=GLYPH, lw=1.0))
    ax.plot([cf[0], cf[0]], [cf[1] - a, cf[1] - a - r * 0.55], color=GLYPH, lw=1.0)  # female: cross below
    ax.plot([cf[0] - r * 0.2, cf[0] + r * 0.2], [cf[1] - a - r * 0.3] * 2, color=GLYPH, lw=1.0)
    d = np.array([1, 1]) / np.sqrt(2)  # male: arrow to the upper right
    p0, p1 = np.array(cm) + a * d, np.array(cm) + (a + r * 0.45) * d
    ax.plot(*np.c_[p0, p1], color=GLYPH, lw=1.0)
    ax.plot([p1[0] - r * 0.25, p1[0], p1[0]], [p1[1], p1[1], p1[1] - r * 0.25], color=GLYPH, lw=1.0)


def cigarette(ax, x, y, r):
    L, h = 1.9 * r, 0.32 * r
    ax.add_patch(Rectangle((x - L / 2, y - h / 2), L * 0.72, h, fc="white", ec=GLYPH, lw=0.9))
    ax.add_patch(Rectangle((x - L / 2 + L * 0.72, y - h / 2), L * 0.28, h, fc=LIGHT, ec=GLYPH, lw=0.9))
    ax.add_patch(Rectangle((x - L / 2 - h * 0.5, y - h / 2), h * 0.5, h, fc=GLYPH, ec=GLYPH, lw=0.9))  # ember
    t = np.linspace(0, 1, 30)
    ax.plot(x - L / 2 - h * 0.3 + 0.15 * r * np.sin(6 * t), y + h / 2 + 0.75 * r * t, color=LIGHT, lw=0.9)


def cuff(ax, x, y, r):
    """A blood pressure cuff: the cuff, its tube and the round dial of the manometer."""
    ax.add_patch(FancyBboxPatch((x - 1.05 * r, y - 0.85 * r), 0.75 * r, 1.0 * r, boxstyle=f"round,pad=0,"
                                f"rounding_size={0.15 * r}", fc=LIGHT, ec=GLYPH, lw=0.9))
    t = np.linspace(0, 1, 30)  # the tube from the cuff to the dial
    ax.plot(x - 0.3 * r + 0.55 * r * t, y - 0.55 * r + 0.25 * r * np.sin(np.pi * t) - 0.1 * r * t, color=GLYPH,
            lw=0.9)
    c, R = np.array([x + 0.5 * r, y + 0.05 * r]), 0.55 * r
    ax.add_patch(Circle(c, R, fc="white", ec=GLYPH, lw=0.9))
    for a in np.radians(np.linspace(-30, 210, 7)):
        u = np.r_[np.cos(a), np.sin(a)]
        ax.plot(*np.c_[c + 0.72 * R * u, c + 0.9 * R * u], color=GLYPH, lw=0.6)
    a = np.radians(40)
    ax.plot(*np.c_[c, c + 0.7 * R * np.r_[np.cos(a), np.sin(a)]], color=GLYPH, lw=1.1, solid_capstyle="round")
    ax.add_patch(Circle(c, 0.1 * R, fc=GLYPH, ec="none"))


def tube(ax, x, y, r, level):
    """A capped blood sample tube filled to the fraction level (HDL is part of the total cholesterol)."""
    w, top, bot = 0.6 * r, y + 0.7 * r, y - 0.95 * r
    t = np.linspace(np.pi, 2 * np.pi, 30)

    def outline(ytop):
        return np.r_[[[x - w / 2, ytop]], np.c_[x + w / 2 * np.cos(t), bot + w / 2 + w / 2 * np.sin(t)],
                     [[x + w / 2, ytop]]]
    ax.add_patch(Polygon(outline(bot + w / 2 + level * (top - bot - w / 2)), fc=LIGHT, ec="none"))
    ax.add_patch(Polygon(outline(top), closed=False, fc="none", ec=GLYPH, lw=0.9, joinstyle="round"))
    ax.add_patch(Rectangle((x - 0.65 * w, top), 1.3 * w, 0.28 * r, fc=GLYPH, ec=GLYPH, lw=0.9))


def risk_factors_row(fig, box):
    """The six risk factors of both models in one row, each glyph above its name."""
    x0, w, y0, h = box
    ax = fig.add_axes([x0, y0, w, h - 0.03])
    ax.set_axis_off()
    aw, ah = w * W, (h - 0.03) * H
    ax.set_xlim(0, aw); ax.set_ylim(0, ah); ax.set_aspect("equal")
    items = [(hourglass, "age"), (sex, "sex"), (cigarette, "smoking"),
             (cuff, "blood\npressure"), (lambda a, x, y, r: tube(a, x, y, r, 0.8), "total\ncholesterol"),
             (lambda a, x, y, r: tube(a, x, y, r, 0.3), "HDL\ncholesterol")]
    for k, (draw, name) in enumerate(items):
        gx = aw * (k + 0.5) / len(items)
        draw(ax, gx, ah * 0.78, 0.11)
        ax.text(gx, ah * 0.50, name, ha="center", va="top", fontsize=8, color=INK2, linespacing=1.0)


def tree(fig, box, sc, vcol, B, cl_alpha):
    """The whole tree filling box."""
    x0, w, y0, h = box
    xy, _ = project(B, sc.V)
    lo, hi = xy.min(0), xy.max(0)
    ax = fig.add_axes([x0, y0, w, h])
    ax.set_axis_off()
    ax.set_xlim(lo[0] - 3, hi[0] + 3); ax.set_ylim(lo[1] - 3, hi[1] + 3)
    ax.set_aspect("equal", adjustable="datalim")
    render(ax, sc, vcol, B, lw=0.3, cl_alpha=cl_alpha)


def key(fig, bg, cx, y, text, stripes, fill=GREY):
    """A swatch in the colouring of the tree above it and its meaning, centred on cx."""
    tx = bg.text(cx + 0.03, y, text, ha="center", va="center", fontsize=8, color=INK2)
    tw = tx.get_window_extent(renderer=fig.canvas.get_renderer()).transformed(fig.transFigure.inverted()).width
    xs, sw, sh = cx + 0.03 - tw / 2 - 0.052, 0.038, 0.017
    bg.add_patch(Rectangle((xs, y - sh / 2), sw, sh, transform=fig.transFigure, fc=fill,
                           ec=stripes if stripes is not None else "none", hatch="////" if stripes is not None else None,
                           lw=0))
    bg.add_patch(Rectangle((xs, y - sh / 2), sw, sh, transform=fig.transFigure, fc="none", ec=darken(MUTED, 0.1),
                           lw=0.6))


def connector(bg, fig, pts, head=True):
    """An orthogonal connector through pts (figure fractions), thin INK2, with a small filled head at the end."""
    pts = np.asarray(pts, float)
    if len(pts) > 2:
        bg.plot(pts[:-1, 0], pts[:-1, 1], color=INK2, lw=0.9, solid_joinstyle="miter", solid_capstyle="butt",
                transform=fig.transFigure)
    a, b = pts[-2], pts[-1]
    if head:
        bg.add_patch(FancyArrowPatch(a, b, transform=fig.transFigure, arrowstyle="-|>,head_length=4,head_width=2.2",
                                     color=INK2, lw=0.9, shrinkA=0, shrinkB=0))
    else:
        bg.plot([a[0], b[0]], [a[1], b[1]], color=INK2, lw=0.9, transform=fig.transFigure)


def draw_lad(fig, box, sc):
    """The LAD filling box, seen along its own plane: its segments coloured as in the curvature tree, the other
    vessels of the left tree grey and cut off at the edge of the box, the right tree left out."""
    Y = sc.art["LAD"][4]
    r, u, f = plane_view(Y)
    B = (r * np.cos(TURN) + f * np.sin(TURN), u, f * np.cos(TURN) - r * np.sin(TURN))
    q, _ = project(B, Y)
    lo, hi = q.min(0), q.max(0)
    ax = view(fig, box, H, (lo + hi) / 2, (hi - lo).max() / 2 * 1.15, bottom=0.0, top=0.0, pad=0.0)
    on = np.array([p is not None and p[0] == "LAD" for p in sc.vpart])[:, None]
    vcol = np.where(on, curvature_colours(sc), GREY)
    # the right tree: every vertex and centerline nearer the RCA than the LAD and LCx
    arts = ("LAD", "CX", "RCA")
    kd = cKDTree(np.concatenate([sc.art[a][4] for a in arts]))
    owner = np.repeat(np.arange(3), [len(sc.art[a][4]) for a in arts])
    right_v = owner[kd.query(sc.V)[1]] == 2
    keep = keep_connected(sc, B, ax, ~right_v, sc.art["LAD"][4])
    render(ax, keep, vcol, B, lw=0.35)
    for c in ax.collections + ax.lines:
        c.set_clip_on(True)
    end, _ = project(B, Y[-1])
    ax.annotate("LAD", end[0], xytext=(0, -9), textcoords="offset points", ha="center", va="center", color=INK2,
                fontsize=8.5, zorder=9)


def keep_connected(sc, B, ax, ok, anchor):
    """The part of sc to draw in ax: the faces of vertices ok whose projection lies inside the limits of ax and that
    are connected, inside those limits, to the vertices nearest the points anchor; the centerlines over that part,
    split where they leave it."""
    xy, _ = project(B, sc.V)
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    inside = ok & (xy[:, 0] > x0) & (xy[:, 0] < x1) & (xy[:, 1] > y0) & (xy[:, 1] < y1)
    F = sc.F[inside[sc.F].all(1)]
    e = np.r_[F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]
    n = len(sc.V)
    _, comp = connected_components(coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)), directed=False)
    seed = np.unique(comp[cKDTree(sc.V).query(anchor)[1]])
    on = np.isin(comp, seed) & inside
    fk = on[sc.F].all(1)
    near = cKDTree(sc.V[on])
    lines = []
    for P, lab in sc.tree:  # each centerline split into its runs over the kept surface
        good = near.query(P)[0] < 2.5
        for run in np.split(np.arange(len(P)), np.flatnonzero(np.diff(good.astype(int))) + 1):
            if good[run[0]] and len(run) >= 2:
                lines.append((P[run], [lab[i] for i in run]))
    return SimpleNamespace(V=sc.V, F=sc.F[fk], normal=sc.normal[fk], centroid=sc.centroid[fk], tree=lines)


def draw_tree(fig, box, sc):
    """The whole curvature tree of draw_curvature, its LAD label moved off the vessel to the left of the LAD's end."""
    draw_curvature(fig, box, H, sc)
    ax = fig.axes[-1]
    for t in ax.texts:
        if t.get_text() == "LAD":
            t.xyann = (-15, 0)


# ---------------------------------------------------------------- the feature keys under the models
KW, KH = 0.36 / W, 0.24 / H  # one glyph, in figure fractions


def glyph_axes(fig, x, y):
    """Axes for one glyph, centred at (x, y) in figure fractions, 0.36 x 0.24 in, with data units in inches."""
    ax = fig.add_axes([x - KW / 2, y - KH / 2, KW, KH], zorder=11)
    ax.set_axis_off(); ax.set_xlim(0, 0.36); ax.set_ylim(0, 0.24); ax.set_aspect("equal")
    return ax


def key_angle(ax):
    o = np.array([0.08, 0.04])
    for a in (np.radians(10), np.radians(80)):
        ax.plot(*np.c_[o, o + 0.22 * np.r_[np.cos(a), np.sin(a)]], color=INK, lw=0.9)
    t = np.radians(np.linspace(10, 80, 40))
    ax.plot(o[0] + 0.13 * np.cos(t), o[1] + 0.13 * np.sin(t), color=ANG_COL, lw=1.5)


def key_asymmetry(ax):
    edge = darken(SERIES[0], 0.55)
    for cx, r in ((0.10, 0.075), (0.26, 0.045)):  # a wider and a narrower see-through cylinder, side by side
        L, e = 0.16, 0.35  # length and how flat the end ellipses look
        t = np.linspace(0, 2 * np.pi, 80)
        y0, y1 = 0.12 - L / 2, 0.12 + L / 2
        ax.add_patch(Polygon([(cx - r, y0), (cx + r, y0), (cx + r, y1), (cx - r, y1)], closed=True,
                             fc=tint(SERIES[0], 0.55), ec="none"))
        ax.add_patch(Polygon([(cx - r, y0), (cx + r, y0), (cx + r, y1), (cx - r, y1)], closed=True,
                             fc=(1, 1, 1, 0.38), ec=edge, lw=0.8))
        for y in (y0, y1):
            ax.plot(cx + r * np.cos(t), y + e * r * np.sin(t), color=edge, lw=0.7)


def key_average(ax, means):
    top = max(means) * 1.25
    for j, m in enumerate(means):  # one flat bar per segment, proximal, mid, distal
        x0 = 0.02 + j * 0.11
        ax.plot([x0, x0 + 0.10], [0.03 + 0.18 * m / top] * 2, color=darken(SERIES[j], 0.1), lw=2.0,
                solid_capstyle="butt")
    ax.plot([0.02, 0.35], [0.03, 0.03], color=MUTED, lw=0.6)


def key_profile(ax, pos, kap):
    x = 0.02 + 0.33 * (pos - pos[0]) / (pos[-1] - pos[0])
    ax.plot(x, 0.03 + 0.18 * kap / kap.max(), color=darken(SERIES[0], 0.1), lw=1.3, solid_joinstyle="round")
    ax.plot([0.02, 0.35], [0.03, 0.03], color=MUTED, lw=0.6)


def feature_keys(fig, bg, sc):
    """The features of each model as a small drawing and a word, stacked in the shaded box of its row under the
    model's name. The two curvature keys come from the real curvature profile of the LAD: its average per segment and
    its shape along the proximal segment."""
    pm, md, end, _, Y, s = sc.art["LAD"]
    pos, kap = curvature_profile(Y, s=s)
    means = [segment_mean(pos, kap, lo, hi) for lo, hi in ((0, pm), (pm, md), (md, end + 1))]
    k = pos <= pm
    x = KEYBOX[0] + 0.035
    keys = {"bif": ((key_angle, "angle"), (key_asymmetry, "asymmetry")),
            "curv": ((lambda a: key_average(a, means), "average curvature"),),
            "prof": ((lambda a: key_profile(a, pos[k], kap[k]), "curvature profile"),)}
    for row, items in keys.items():
        y0, h = ROWS[row]
        for j, (draw, word) in enumerate(items):
            y = y0 + h * 0.56 - j * 0.045
            draw(glyph_axes(fig, x + KW / 2, y))
            bg.text(x + KW + 0.012, y, word, ha="left", va="center", fontsize=8, color=INK2)


def plaque_colours(sc, lo=20.0, hi=45.0):
    """Grey everywhere except a drawn plaque (red) on the RCA between lo and hi mm from its ostium, where the RCA is
    seen side on (the proximal LAD runs toward the viewer in this view)."""
    *_, Y, s = sc.art["RCA"]
    s = np.asarray(s) - s[0]
    seg = Y[(s >= lo) & (s <= hi)]
    near = cKDTree(seg).query(sc.V)[0] < 2.8
    return np.where(near[:, None], np.array(to_rgb(RED)), GREY)


def shade(sh, x0, w, y0, h):
    """Soft shading without outline behind a head and its features."""
    sh.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0,rounding_size=0.018", fc=tint(MUTED, 0.17),
                                ec="none", mutation_aspect=W / H))


def design():
    """Kit's layout (2026-12-10): baseline -> follow-up on top under the question; under the baseline the risk
    factors and one row per model, each with an arrow right into the outcome, and the outcome back up to the
    follow-up."""
    sc = Scan(SCAN_ID)
    B = basis(*TREE)
    grey = sc.colours({})  # every vessel grey
    # the whole follow-up tree, not yet known: diagonal stripes of grey (free of plaque) and red, fixed on the page
    q, _ = project(B, sc.V)
    stripe = (np.floor((q[:, 0] + q[:, 1]) / 1.6) % 2).astype(bool)
    UNK = np.array(to_rgb(RED))
    striped = np.where(stripe[:, None], UNK, GREY)

    fig = plt.figure(figsize=(W, H))
    panel_box(fig, (0.005, 0.99, 0.005, 0.99), H)  # one panel behind the whole figure
    sh = fig.add_axes([0, 0, 1, 1], zorder=-4)
    sh.set_axis_off(); sh.set_xlim(0, 1); sh.set_ylim(0, 1)
    shade(sh, RISK[0], RISK[1], RISK[2], RISK[3])
    for y0, h in ROWS.values():
        shade(sh, KEYBOX[0], KEYBOX[1], y0 + 0.02, h - 0.04)
    shade(sh, *OUT)
    bg = fig.add_axes([0, 0, 1, 1], zorder=10)  # heads, keys and connectors
    bg.set_axis_off(); bg.set_xlim(0, 1); bg.set_ylim(0, 1)

    cb, cf = BASE[0] + BASE[1] / 2, FOLLOW[0] + FOLLOW[1] / 2
    bg.text(0.5, 0.972, "Is coronary geometry associated with plaque development?", ha="center", va="center",
            fontsize=10.5, color=INK, fontname="cmb10")
    for x, txt in ((cb, "Baseline"), (cf, "Follow-up")):
        bg.text(x, 0.935, txt, ha="center", va="center", fontsize=10, color=INK)
    tree(fig, BASE, sc, grey, B, 0.85)
    key(fig, bg, cb, KEYS_TOP, "plaque free", None)
    tree(fig, FOLLOW, sc, striped, B, 0.3)
    key(fig, bg, cf, KEYS_TOP, "plaque state unknown", UNK)
    y_arrow = BASE[2] + BASE[3] / 2
    connector(bg, fig, [(0.43, y_arrow), (0.70, y_arrow)])
    bg.text(0.565, y_arrow + 0.014, "about 10 years later", ha="center", va="bottom", fontsize=8, color=INK2)

    # under the baseline: the risk factors, then one row per model
    bg.text(RISK[0] + RISK[1] / 2, RISK[2] + RISK[3] - 0.017, "Risk factors", ha="center", va="center", fontsize=10,
            color=INK)
    risk_factors_row(fig, (RISK[0], RISK[1], RISK[2] + 0.004, RISK[3] - 0.012))
    for row, (y0, h) in ROWS.items():
        bg.text(KEYBOX[0] + KEYBOX[1] / 2, y0 + h - 0.042, MODELS[row], ha="center", va="center", fontsize=10,
                color=INK)
    draw_bifurcation(fig, (DRAW[0], DRAW[1], *ROWS["bif"]), H, sc)
    draw_tree(fig, (DRAW[0], DRAW[1], *ROWS["curv"]), sc)
    draw_lad(fig, (DRAW[0] + 0.03, DRAW[1] - 0.06, ROWS["prof"][0] + 0.005, ROWS["prof"][1] - 0.01), sc)
    feature_keys(fig, bg, sc)
    connector(bg, fig, [(cb, KEYS_TOP - 0.016), (cb, RISK[2] + RISK[3])])  # baseline -> its measurements

    # the outcome: plaque developed or not; each model points right into it, and it is read at the follow-up
    ox = OUT[0] + OUT[1] / 2
    bg.text(ox, OUT[2] + OUT[3] - 0.022, "Outcome", ha="center", va="center", fontsize=10, color=INK)
    hi_box = (OUT[0] + 0.03, OUT[1] - 0.06, 0.405, 0.15)
    lo_box = (OUT[0] + 0.03, OUT[1] - 0.06, 0.135, 0.15)
    tree(fig, hi_box, sc, plaque_colours(sc), B, 0.85)
    key(fig, bg, ox, hi_box[2] - 0.010, "plaque developed", None, fill=UNK)
    bg.text(ox, 0.340, "or", ha="center", va="center", fontsize=9, color=INK2)
    tree(fig, lo_box, sc, grey, B, 0.85)
    key(fig, bg, ox, lo_box[2] - 0.010, "no plaque", None)
    for y0, h in ROWS.values():
        connector(bg, fig, [(DRAW[0] + DRAW[1] + 0.005, y0 + h / 2), (OUT[0] - 0.006, y0 + h / 2)])
    connector(bg, fig, [(ox, OUT[2] + OUT[3] + 0.004), (ox, KEYS_TOP - 0.016)])

    out = Path(__file__).with_suffix("")
    fig.savefig(f"{out}.pdf", dpi=300)
    fig.savefig(f"{out}.png", dpi=200)
    plt.close(fig)
    print(f"wrote {out.name}.{{pdf,png}}")


if __name__ == "__main__":
    design()
