"""Figure for the opener of the Methodology (fig:method-overview, ch:methodology, 00_chapter_intro.tex).

    python Thesis_coronary/content/methodology/figures/method_overview_figure.py

Message: the five stages of the Methods stage sentence, from the baseline scan to the models and the secondary
analysis. One numbered card per stage, landscape as Aida's panels, its contents read left to right; stages 1-3 in the
top row and 4-5 in the bottom row, both rows left to right (no snake), no arrows. No text on the cards besides the
heads and theta; the caption names what each drawing shows. Cards in the order of the stage sentence of 00_chapter_intro.tex
(2026-12-05); the heads are short names of the stages:
  1 Extraction     after Aida Jimenez's 'AI-based segmentation' panel: the CCTA slice stacked three times, an
                   encoder-decoder network (grey bars), the tree that CoronaryExplorer gives (grey tubes)
  2 Features       the LM bifurcation (theta as a green arc, the two diameters as see-through cylinders) and the tree
                   with its nine segments coloured, stronger where the artery bends
  3 Reliability    a Bland-Altman miniature (comparison with Medis) and two groups of dots (known groups)
  4 Models         the inputs (the six risk factors as the glyphs of fig:intro-design, '+', the three models with
                   their feature keys, one row per model), the outcome (plaque: 6-22 mm of the real LAD cut open, its lumen
                   a little narrowed by a yellow plaque at both cut edges), association (odds ratios with intervals)
                   and added value (two ROC curves: base grey, extended black)
  5 Secondary      severity (four LAD pieces with growing plaque, grades 0-3), the cross-sectional design (one artery
                   with plaque, 1, without the '10 years' arrow) and, per feature of the secondary models (angle,
                   asymmetry, average curvature as row labels), the odds ratio of the main model (grey) and of a
                   secondary analysis (black) with its interval
Terms used, all defined before the figure's \\ref or in its own stage sentence: CoronaryExplorer, Medis, LM, LAD,
LCx, O, theta, curvature, plaque, follow-up, odds ratio.

Data. The arteries are real tracings: ImageCAS-X scan 195 (the public data set in ~/Desktop/Speciale/ImageCAS-X_dataset,
CoronaryExplorer centerlines and lumen surface), the tree of fig:intro-design, read by Scan of
content/introduction/figures/intro_question_figures.py; theta, the diameters and the curvature come from the thesis
code in CGPS_data/thesis_final/helpers.py through that module. No CGPS
data. The CCTA slice is ccta_cgps10y_slice.png next to this file: the panel 'CGPS-10Y / Toshiba (2025-26)' of
coronary_explorer/distribution_shift_1.png (slide of Kit Mills Bransby), cropped to pixels x 597-796, y 466-665
(199 x 199, below the panel's own text label and inside its frame), grey scale. It is a different person from the
tree, and a follow-up scan. Made-up: the dots of the Bland-Altman and known-groups miniatures, the odds ratios, the
ROC curves (fixed seed), the narrowed artery of card 4 and the plaque of card 5 (the proximal LAD 3 to 12 mm from
O), schematic, no axis text.

How it is drawn. Each stage is a flat white card with a grey line around it (LINE) and a light grey head bar of the
same width just above it, as Aida's panels and header bars. Everything on a card is drawn in the card's own
coordinates (Card.region), so the CCTA slice, the plots and the trees are placed on the card by one transform.
The trees are rendered as shaded 3D tubes in perspective (render_persp: triangles of the lumen surface facing the
camera, lit from the upper left with a highlight, painted back to front, the centerline drawn where no other vessel
lies in front), from an oblique camera OBLIQUE degrees above the 40-degree left anterior oblique view of
fig:intro-design; the bifurcation close-ups from the same height above the plane of the two daughters.

2026-12-05 (caller, for the user): first version, flat panels after Aida Jimenez's Figure 5.1; the CCTA slice is a
raster image at the user's request (the skill otherwise asks for one visual style).
2026-12-05 (user, through the caller): every stage three-dimensional and turned at an angle, as tilted cards with a
side edge and a soft shadow, the slice warped onto the card, the trees as 3D tubes from an oblique camera in
perspective; drawn at the real text width, 5.12 in (main.tex: 176 mm paper, 25.75 + 20.1 mm margins = 130 mm), so
every label prints at 7.5 pt or more; heads shortened to fit ('Features', 'Models', 'Secondary').
2026-12-06 (user): card 1 redrawn after Aida's first panel: the slice stacked three times, a simplified network,
the grey tree as output. Then every card landscape like Aida's, contents left to right, in two rows; each stage also
saved alone so the stages can be worked on one at a time.
2026-12-06 (user): less text: no status lines, no 'risk factors + geometry', 'same models' or 'at follow-up'; the
heads in pink boxes with a line around each, as Aida's blue header bars (the overview-figures skill advises against
header bars; the user asked for them).
2026-12-06 (user, plan approved): card 4 left to right: the risk factors + the geometry of each model -> the
outcome -> association and added value, labels under the drawings as in the other cards; card 4 wider (2.95 in), card 5 1.50 in.
2026-12-06 (user): the CCTA slices turned like Aida's stack; card 1 wider and its contents and those of card 2
larger. Earlier the same day: no tilt; the cards are upright rectangles (DX = DY = 0), thickness and shadow kept.
2026-12-06 (user, plan approved): more like Aida's Figure 5.1: flat cards (no thickness or shadow) with a pink
line around each; head bars as wide as the card, 0.113 in tall, 0.02 in above it, text bold 6 pt, all measured on
her printed page (below the overview-figures skill's 7.5 pt floor, at the user's request); no arrows, between or
inside the cards; no labels under the drawings and no model names (heads only); obstructive plaque drawn as an
artery narrowed by plaque instead of a purple square; cards lower (0.80 in), card 4 2.62 in.
2026-12-06 (user): the head bars and the line around the cards in the yellow of the thesis (SERIES[0]) instead of pink;
the obstructive plaque of card 4 drawn after the NHLBI drawing of fig:atherosclerosis (the artery cut open along its
length, cut wall, lumpy eccentric plaque with a lipid core and fibrous cap, the open end in cross-section), still in
the plaque purple.
2026-12-06 (user): the yellow looked off too: the cards and head bars in neutral grey (tint of MUTED), as the panel
boxes of the other figures. Plaque yellow (FILLS[0]). The plaque of card 4 then briefly a
cropped real illustration, which the user found too bright and boxy; now drawn on a real stretch of the scan-195 LAD
(plaque_artery, 6-22 mm from O, its own lumen radius; the plaque made-up), cut open and with a lumpy yellow plaque after "Artery Plaque" by BruceBlaus / Blausen Medical
Communications (CC BY-SA 4.0, https://commons.wikimedia.org/wiki/File:Artery_Plaque.png), used only as a model for
the look; nothing of the image is in the figure.
2026-12-06 (user, plan approved): card 4's artery cleaner and more realistic (resampled to 0.25 mm, 161 points around,
plaque only at the cut edges, a lighter fibrous cap on the cut faces, the lumen darkened next to the plaque, no
outline). Card 5 explained: two small cut-open LAD pieces (8-18 mm) as the colour key, plaque-free = grey (study
cohort), mild plaque = black (plaque at baseline, no segment moderate or worse, so it barely narrows); the forest plot
has four rows labelled with the feature keys of card 4 (lad_keys); the bifurcation render dropped.
2026-12-06 (user): card 4 shows the longitudinal design: a labelled arrow '10 years' from the inputs (baseline) to the
outcome artery (follow-up), the one arrow of the figure (the overview-figures skill: one arrow type per meaning, labelled).
2026-12-06 (user): head 4 "Models and Statistical Analysis"; the head bars (white text) and the line around the
cards in DTU red (figure_colours.DTU_RED); card 5 shows an artery with a little plaque (top) and then obstructive
plaque (bottom) instead of plaque-free vs mild, without the dots; the figure goes into 00_chapter_intro.tex.
2026-12-06 (user: "clearer that it is Bernoulli"; "how can the secondary be better visualised"): the outcome in card 4
as two arteries, obstructive plaque labelled 1 above a plaque-free one labelled 0. Card 5 (2.30 in) repeats card 4's
reading for the other cohort: an artery with a little plaque at baseline, '10 years', the same 1/0 outcome, then the
odds ratios of both cohorts per feature.
2026-12-16 (user, plan graceful-mapping-avalanche: "redraw the figure to match the current design"): any plaque is the
only outcome and the secondary analyses are severity and the cross-sectional design. Card 4's '1' artery a little
narrowed (ANY = 0.35) instead of obstructive. Card 5 rewritten: the grades 0-3 (amount 0, 0.30, 0.60, 1.0), one artery
with plaque in the same scan (no arrow), and grey (main) / black (secondary) odds ratios in three rows (the curvature
profile is not in the secondary models); the plaque-at-baseline cohort is gone.
2026-12-16 (user: "the difference ... from main to secondary is not clear enough"): card 5 labels the timing of each
secondary outcome where card 4 has '10 years': '10 years' over the severity grades, 'same scan' over
the 1/0 pair; the grey and black odds ratios labelled 'main' and 'secondary' above the forest plot.
2026-12-16 (user: "make the cross sectional design clearer ... remove the geometric feature to have room"): card 5's
feature keys beside the odds ratios removed; the cross-sectional design drawn as card 4's 1/0 outcome pair under 'same
scan'; thin lines between severity, cross-sectional and the odds ratios.
Writes method_overview_figure.{pdf,png} and each stage alone, method_overview_stage1-5.png, next to this file.
"""
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle
from matplotlib.transforms import Affine2D, Bbox
from scipy.ndimage import minimum_filter
from scipy.spatial import ConvexHull, cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "content" / "introduction" / "figures"))
sys.path.insert(0, str(ROOT / "Thesis_coronary" / "setup"))
from figure_colours import DTU_RED, FILLS, INK, INK2, MUTED, PALETTE, SERIES  # noqa: E402
from intro_question_figures import (DEPTHS, GREY, TREE, Scan, artery_direction, basis, curvature_colours,  # noqa: E402
                                    point_at_depth, surface_diameters)
from intro_design_figure import (cigarette, cuff, hourglass, key_angle, key_asymmetry, key_average,  # noqa: E402
                                 key_profile, sex, tube)
from helpers import curvature_profile, segment_mean  # noqa: E402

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


SCAN_ID = "195"
SLICE = HERE / "ccta_cgps10y_slice.png"
W, H = 5.12, 2.02  # inches; W is the text width
PLAQUE = FILLS[0]  # plaque yellow, after the Blausen drawing (user, 2026-12-06)
ANG_COL = PALETTE[2]
SMALL = 7.5
HEAD = 6.0  # as Aida's heads, measured on her printed page (user, 2026-12-06)
# the cards: face width (in) of each, all the same height
CW = (1.72, 1.62, 1.34, 2.62, 2.30)
ROW = (0, 0, 0, 1, 1)  # the row of each card, 0 at the top
CH = 0.80
ROW_Y0 = (1.06, 0.04)  # the bottom of the cards in each row
HEAD_GAP, HEAD_H = 0.02, 0.113  # the head bar: its gap above the card and its height, as Aida's
HEAD_FC = DTU_RED  # the head bars in DTU red with white text (user, 2026-12-06)
LINE = DTU_RED  # the line around the cards, as Aida's light blue one
GAP = 0.08
OBLIQUE = np.radians(28)  # the camera height above the view of fig:intro-design
STAGES = ("1. Extraction", "2. Features", "3. Reliability", "4. Models and Statistical Analysis", "5. Secondary")


# ---------------------------------------------------------------- the cards
class Card:
    """A card at x0 (inches) with face width w: face coordinates (a, b) in inches, a in [0, w], b in [0, CH]."""

    def __init__(self, ax, x0, y0, w):
        self.ax, self.x0, self.y0, self.w = ax, x0, y0, w
        self.M = Affine2D().translate(x0, y0)

    def pt(self, a, b):
        return self.M.transform((a, b))

    def corners(self):
        return np.array([self.pt(0, 0), self.pt(self.w, 0), self.pt(self.w, CH), self.pt(0, CH)])

    def draw(self):
        """A flat white card with a pink line around it and its head bar just above, as wide as the card."""
        ax = self.ax
        ax.add_patch(Polygon(self.corners(), closed=True, fc="white", ec=LINE, lw=1.1, zorder=1))
        top = self.y0 + CH + HEAD_GAP
        ax.add_patch(FancyBboxPatch((self.x0, top), self.w, HEAD_H, boxstyle="round,pad=0,rounding_size=0.01",
                                    fc=HEAD_FC, ec=LINE, lw=0.6, zorder=2))

    def region(self, box, lo, hi, equal=True):
        """Transform from data coordinates with bounds lo, hi into box = (a0, b0, a1, b1) on the face, centred."""
        a0, b0, a1, b1 = box
        sx, sy = (a1 - a0) / (hi[0] - lo[0]), (b1 - b0) / (hi[1] - lo[1])
        if equal:
            sx = sy = min(sx, sy)
        c = (np.asarray(lo) + np.asarray(hi)) / 2
        return (Affine2D().translate(-c[0], -c[1]).scale(sx, sy).translate((a0 + a1) / 2, (b0 + b1) / 2)
                + self.M + self.ax.transData)

    def text(self, a, b, s, **kw):
        kw = {"ha": "center", "va": "center", "fontsize": SMALL, "color": INK2, "zorder": 9, **kw}
        self.ax.text(*self.pt(a, b), s, **kw)


class OnCard:
    """Hands a drawing function that plots into an axes the card transform instead (for the feature keys)."""

    def __init__(self, ax, T, lw=1.0):
        self.ax, self.T, self.lw = ax, T, lw  # lw scales the line widths, for glyphs drawn smaller than designed

    def plot(self, *a, **k):
        for name in ("lw", "linewidth"):
            if name in k:
                k[name] *= self.lw
        return self.ax.plot(*a, transform=self.T, zorder=6, **k)

    def add_patch(self, p):
        p.set_transform(self.T); p.set_zorder(6); p.set_linewidth(p.get_linewidth() * self.lw)
        return self.ax.add_patch(p)


# ---------------------------------------------------------------- perspective renderer
class Camera:
    """Perspective camera looking along f of basis B at centre, from distance dist (mm)."""

    def __init__(self, B, centre, dist):
        self.B, self.c, self.d = B, np.asarray(centre, float), dist

    def project(self, P):
        r, u, f = self.B
        Q = np.atleast_2d(P) - self.c
        z = Q @ f
        s = self.d / (self.d + z)
        return np.c_[Q @ r * s, Q @ u * s], z


def oblique(forward, up, el):
    """forward tilted el down, so the camera looks from el above; up stays the screen's up as far as it can."""
    f = forward / np.linalg.norm(forward)
    up = up / np.linalg.norm(up)
    f2 = np.cos(el) * f - np.sin(el) * up
    return basis(f2, up)


def render_persp(ax, T, sc, vcol, cam, centre=None, radius=None, lw=0.4, cl_alpha=0.85):
    """The lumen surface of sc in perspective through cam, onto the card transform T: triangles facing the camera,
    shaded as lit tubes, back to front; the centerline where no other vessel lies in front."""
    r, u, f = cam.B
    keep = np.einsum("ij,ij->i", sc.normal, sc.centroid - (cam.c - cam.d * f)) < 0  # facing the camera
    if centre is not None:
        keep &= np.linalg.norm(sc.centroid - centre, axis=1) < radius
    F, n = sc.F[keep], sc.normal[keep]
    L = -f + 0.55 * u - 0.45 * r; L /= np.linalg.norm(L)
    Hh = L - f; Hh /= np.linalg.norm(Hh)
    diff = np.clip(n @ L, 0, 1)[:, None]
    spec = np.clip(n @ Hh, 0, 1)[:, None] ** 12
    rgb = np.clip(vcol[F].mean(1) * (0.50 + 0.50 * diff) + 0.40 * spec, 0, 1)
    xy, z = cam.project(sc.V)
    order = np.argsort(-z[F].mean(1))
    ax.add_collection(PolyCollection(xy[F[order]], facecolors=rgb[order], edgecolors=rgb[order], linewidths=0.2,
                                     rasterized=True, zorder=4, transform=T))
    g, lo = 0.5, xy[F].reshape(-1, 2).min(0)
    ij = ((xy[F].reshape(-1, 2) - lo) / g).astype(int)
    zb = np.full(ij.max(0) + 1, np.inf)
    np.minimum.at(zb, (ij[:, 0], ij[:, 1]), z[F].reshape(-1))
    zb = minimum_filter(zb, size=5)
    for P, _ in sc.tree:
        q, d = cam.project(P)
        k = np.clip(((q - lo) / g).astype(int), 0, np.array(zb.shape) - 1)
        vis = d <= zb[k[:, 0], k[:, 1]] + 4.0
        if centre is not None:
            vis &= np.linalg.norm(P - centre, axis=1) < radius - 2
        q = np.where(vis[:, None], q, np.nan)
        ax.plot(q[:, 0], q[:, 1], color=INK, lw=lw, alpha=cl_alpha, solid_capstyle="round", zorder=5, transform=T)
    return xy[F].reshape(-1, 2)


def bounds_of(cam, P, pad=1.0):
    q, _ = cam.project(P)
    return q.min(0) - pad, q.max(0) + pad


def tree_on(card, box, sc, vcol, lw=0.3):
    """The whole tree, as shaded tubes from the oblique camera, filling box on the card."""
    B = oblique(*TREE, OBLIQUE)
    c = (sc.V.min(0) + sc.V.max(0)) / 2
    cam = Camera(B, c, 260.0)
    lo, hi = bounds_of(cam, sc.V)
    render_persp(card.ax, card.region(box, lo, hi), sc, vcol, cam, lw=lw)


def bifurcation_on(card, box, sc, vcol, marks):
    """The LM bifurcation, from OBLIQUE above the plane of the two daughters, filling box; marks: theta, the fitted
    lines and the diameters as see-through cylinders, with O, LM, LAD and LCx."""
    (*_, Yl, sl), (*_, Yc, sx) = sc.art["LAD"], sc.art["CX"]
    O = Yl[0]
    ul, uc = artery_direction(Yl, sl), artery_direction(Yc, sx)
    nrm = np.cross(ul, uc); nrm /= np.linalg.norm(nrm)
    if nrm @ TREE[0] < 0:
        nrm = -nrm
    mid = (ul + uc) / np.linalg.norm(ul + uc)
    up = TREE[1] - (TREE[1] @ nrm) * nrm  # head up, as in the view of the whole tree
    B = oblique(nrm, up, OBLIQUE * 0.8)
    centre = O + 5 * mid
    cam = Camera(B, centre, 70.0)
    lo, hi = bounds_of(cam, sc.V[np.linalg.norm(sc.V - O, axis=1) < 15], pad=0.5)
    T = card.region(box, lo, hi)
    ax = card.ax
    render_persp(ax, T, sc, vcol, cam, centre=O, radius=16, lw=0.6)
    if not marks:
        return cam, T, O, (Yl, sl)
    edge = darken(SERIES[0], 0.55)
    for Y, s, u, other in ((Yl, sl, ul, Yc), (Yc, sx, uc, Yl)):
        D = np.median(surface_diameters(sc.V, sc.F, Y, s, other))
        pts = np.array([point_at_depth(Y, s, d) for d in DEPTHS])
        m = pts.mean(0)
        q, _ = cam.project(np.r_[[m - u * ((m - O) @ u)], [m + u * 8]])
        ax.plot(q[:, 0], q[:, 1], color=INK, lw=0.8, zorder=6, transform=T)
        p0, p1 = m + u * ((pts[0] - m) @ u), m + u * ((pts[-1] - m) @ u)
        e1 = np.cross(u, nrm); e1 /= np.linalg.norm(e1)
        t = np.linspace(0, 2 * np.pi, 60)
        ring = D / 2 * (np.outer(np.cos(t), e1) + np.outer(np.sin(t), nrm))
        q0, _ = cam.project(p0 + ring)
        q1, _ = cam.project(p1 + ring)
        hull = np.r_[q0, q1][ConvexHull(np.r_[q0, q1]).vertices]
        ax.add_patch(Polygon(hull, closed=True, fc=(1, 1, 1, 0.38), ec=edge, lw=0.7, zorder=6, transform=T))
        for qq in (q0, q1):
            ax.plot(qq[:, 0], qq[:, 1], color=edge, lw=0.5, zorder=6, transform=T)
    # theta: an arc at O between the two fitted directions, in their plane, projected
    w2 = np.cross(nrm, ul)
    ang = np.arctan2(uc @ w2, uc @ ul)
    t = np.linspace(0, ang, 50)
    arc = O + 6.0 * (np.outer(np.cos(t), ul) + np.outer(np.sin(t), w2))
    q, _ = cam.project(arc)
    ax.plot(q[:, 0], q[:, 1], color=ANG_COL, lw=1.3, zorder=7, transform=T)
    qm, _ = cam.project(O + 9.0 * (np.cos(ang / 2) * ul + np.sin(ang / 2) * w2))
    ax.text(*qm[0], r"$\theta$", ha="center", va="center", color=ANG_COL, fontsize=9, zorder=9, transform=T)
    qo, _ = cam.project(O)
    ax.plot(*qo[0], "o", ms=2.6, color=INK, mec="white", mew=0.5, zorder=8, transform=T)
    return cam, T, O, (Yl, sl)


# ---------------------------------------------------------------- small plots, on the card
def axes_lines(ax, T, x0, x1, y0, y1):
    ax.plot([x0, x0, x1], [y1, y0, y0], color=INK2, lw=0.5, zorder=5, transform=T)


def forest(ax, T, ors, lo, hi, colours, offsets=(0.0,)):
    ax.plot([0, 0], [-0.6, len(ors) - 0.4], color=MUTED, lw=0.5, ls=(0, (2, 1.5)), zorder=5, transform=T)
    for k in range(len(ors)):
        for j, off in enumerate(offsets):
            y = len(ors) - 1 - k + off
            ax.plot([lo[k][j], hi[k][j]], [y, y], color=colours[j], lw=0.8, solid_capstyle="butt", zorder=6,
                    transform=T)
            ax.plot(ors[k][j], y, "o", ms=2.4, color=colours[j], zorder=7, transform=T)


def plaque_artery(card, box, sc, s0=6.0, s1=22.0, amount=1.0):
    """Plaque on a real artery: the LAD of sc from s0 to s1 mm after O, rebuilt as a tube of its own lumen radius with
    a wall around it and cut open along its length (a little more than the half facing the camera removed), as the
    Blausen 'Artery Plaque' drawing. A lumpy, grainy yellow plaque grows from the wall into the lumen at both cut
    edges, thicker at one; amount scales it (1: obstructive, about half the lumen left; 0: no plaque). On the cut
    faces the plaque shows under a lighter fibrous cap, the wall in the cut colour; the lumen darkens next to the
    plaque. Shaded as the other tubes (render_persp), painted back to front."""
    from scipy.ndimage import gaussian_filter, gaussian_filter1d
    ax = card.ax
    *_, Y, sl = sc.art["LAD"]
    k = (sl >= s0) & (sl <= s1)
    Pc = gaussian_filter1d(Y[k], 3, axis=0, mode="nearest")
    sc_ = sl[k] - sl[k][0]
    Tc = np.gradient(Pc, axis=0); Tc /= np.linalg.norm(Tc, axis=1, keepdims=True)
    # the lumen radius at each point: the median distance to the LAD surface in a 1 mm slab around it
    lad = np.array([q is not None and q[0] == "LAD" for q in sc.vpart])
    V = sc.V[lad]
    kd = cKDTree(V)
    rad = []
    for p_, t_ in zip(Pc, Tc):
        d = V[kd.query_ball_point(p_, 4.0)] - p_
        d = d[np.abs(d @ t_) < 0.5]
        rad.append(np.median(np.linalg.norm(d - np.outer(d @ t_, t_), axis=1)) if len(d) > 5 else np.nan)
    rad = np.asarray(rad)
    rad = gaussian_filter1d(np.where(np.isnan(rad), np.nanmedian(rad), rad), 4)
    # resampled to 0.25 mm, so no facets show
    s = np.arange(0, sc_[-1], 0.25)
    P = np.c_[[np.interp(s, sc_, Pc[:, d]) for d in range(3)]].T
    rad = np.interp(s, sc_, rad)
    T_ = np.gradient(P, axis=0); T_ /= np.linalg.norm(T_, axis=1, keepdims=True)
    # camera: looking at the plane the stretch bends in, from the side of the view of the whole tree
    c = P.mean(0)
    _, _, Vt = np.linalg.svd(P - c)
    f = Vt[2] if Vt[2] @ TREE[0] > 0 else -Vt[2]
    B = basis(f, TREE[1] - (TREE[1] @ f) * f)
    cam = Camera(B, c, 120.0)
    rr, uu, _ = B
    # a frame around the centerline with phi = 0 towards the camera
    N_ = -f[None, :] - (T_ @ -f)[:, None] * T_; N_ /= np.linalg.norm(N_, axis=1, keepdims=True)
    B_ = np.cross(T_, N_)
    L = s[-1]
    t_wall = 0.30 * rad
    OPEN = 0.20  # the cut lies OPEN rad past the sides towards the camera, so the cut faces show
    phi = np.linspace(np.pi / 2 - OPEN, 3 * np.pi / 2 + OPEN, 161)
    rng = np.random.default_rng(11)
    lumps = gaussian_filter(rng.standard_normal((len(s), len(phi))), (10, 9))
    lumps /= np.abs(lumps).max()
    grain = gaussian_filter(rng.standard_normal((len(s), len(phi))), (1.2, 1.2))
    grain /= np.abs(grain).max()
    u = np.clip((s - 0.16 * L) / (0.68 * L), 0, 1)[:, None]
    along = np.clip(np.sin(np.pi * u) * 1.7, 0, 1) ** 1.3  # a plateau with sloping ends, as Blausen's
    e0, e1 = phi[0], phi[-1]
    around = (np.exp(-((phi - e0) / 0.75) ** 2) + 0.70 * np.exp(-((phi - e1) / 0.75) ** 2))[None, :]
    h = amount * 0.95 * rad[:, None] * along * around * (1 + 0.40 * lumps + 0.04 * grain)
    inner = rad[:, None] - h
    R = (rad + t_wall)[:, None] * np.ones(len(phi))

    def surf(j, ph, radius):
        """points [n_s, n_phi, 3] at radius (array [n_s, n_phi]) around the centerline."""
        e = np.cos(ph)[None, :, None] * N_[j, None, :] + np.sin(ph)[None, :, None] * B_[j, None, :]
        return P[j, None, :] + radius[..., None] * e

    polys, cols, cens, nrms, shine = [], [], [], [], []

    def grid(G, col, spec):
        q = np.stack([G[:-1, :-1], G[1:, :-1], G[1:, 1:], G[:-1, 1:]], 2).reshape(-1, 4, 3)
        n = np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1])
        n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
        cc = np.asarray(col, float)
        cc = ((cc[:-1, :-1] + cc[1:, 1:]) / 2).reshape(-1, 3) if cc.ndim == 3 else np.broadcast_to(cc, (len(q), 3))
        polys.append(q); cols.append(cc); cens.append(q.mean(1)); nrms.append(n)
        shine.append(np.broadcast_to(np.asarray(spec, float).reshape(-1) if np.ndim(spec) else spec, (len(q),)))

    j = np.arange(len(s))
    yel = (np.array(to_rgb(PLAQUE)) + np.array(to_rgb(SERIES[0]))) / 2  # a deeper plaque yellow for shading
    cap = np.array(tint(PLAQUE, 0.55))
    lum = np.array(tint(MUTED, 0.45))
    cut = np.array(tint(MUTED, 0.62))
    m = np.clip(h / (0.10 * rad[:, None]), 0, 1)  # how much of a face is plaque, soft at the plaque's edge
    occ = gaussian_filter(m, (8, 10))  # the lumen darkens next to the plaque
    lumen_c = lum[None, None] * (1 - 0.40 * occ * (1 - m))[..., None]
    plaque_c = np.clip(yel[None, None] * (1 + 0.10 * grain)[..., None], 0, 1)
    col = m[..., None] * plaque_c + (1 - m[..., None]) * lumen_c
    grid(surf(j, phi, R), np.array(GREY), 0.35)  # the outside of the opened artery
    sp = 0.35 - 0.20 * m
    grid(surf(j, phi, inner), col, ((sp[:-1, :-1] + sp[1:, 1:]) / 2))  # the inner wall, with the plaque
    for e in (0, len(phi) - 1):  # the two cut faces: fibrous cap, plaque and wall
        G = lambda r_: surf(j, phi[[e]], r_[:, None])[:, 0]
        hi_cap = inner[:, e] + 0.15 * h[:, e]
        for ra, rb, cc in ((inner[:, e], hi_cap, cap), (hi_cap, rad, yel * 0.92), (rad, rad + t_wall, cut)):
            grid(np.stack([G(ra), G(rb)], 1), cc, 0.10)
    for jj in (0, len(s) - 1):  # the rims at both ends
        G = lambda r_: surf(np.array([jj]), phi, r_[None, :])[0]
        grid(np.stack([G(inner[jj]), G(R[jj])], 1), cut, 0.10)
    Q = np.concatenate(polys); C = np.concatenate(cols); n = np.concatenate(nrms); cen = np.concatenate(cens)
    S = np.concatenate(shine)[:, None]
    n = n * np.where(n @ -f < 0, -1, 1)[:, None]  # two-sided: shade the side facing the camera
    Lt = -f + 0.55 * uu - 0.45 * rr; Lt /= np.linalg.norm(Lt)
    Hh = Lt - f; Hh /= np.linalg.norm(Hh)
    diff = np.clip(n @ Lt, 0, 1)[:, None]
    rgb = np.clip(C * (0.50 + 0.50 * diff) + S * np.clip(n @ Hh, 0, 1)[:, None] ** 14, 0, 1)
    xy = cam.project(Q.reshape(-1, 3))[0].reshape(-1, 4, 2)
    order = np.argsort(-(cen @ f))
    lo, hi = xy.reshape(-1, 2).min(0) - 0.2, xy.reshape(-1, 2).max(0) + 0.2
    Tr = card.region(box, lo, hi)
    ax.add_collection(PolyCollection(xy[order], facecolors=rgb[order], edgecolors=rgb[order], linewidths=0.15,
                                     rasterized=True, zorder=5, transform=Tr))


def lad_keys(sc):
    """The feature keys of fig:intro-design, in model order: angle, asymmetry, average curvature, curvature profile
    (the last two from the real LAD of sc)."""
    pm, md, end, _, Y, s = sc.art["LAD"]
    pos, kap = curvature_profile(Y, s=s)
    means = [segment_mean(pos, kap, lo, hi) for lo, hi in ((0, pm), (pm, md), (md, end + 1))]
    k = pos <= pm
    return (key_angle, key_asymmetry, lambda a: key_average(a, means), lambda a: key_profile(a, pos[k], kap[k]))


# ---------------------------------------------------------------- the five stages
def stage_extraction(card, sc):
    """After Aida Jimenez's 'AI-based segmentation' panel: the CCTA as a stack of slices (the same slice three
    times, the back ones offset up and to the right), the network as an encoder of shrinking bars and a decoder of
    growing ones, and the grey tree as the output, left to right."""
    w, ax = card.w, card.ax
    img = plt.imread(SLICE)
    # each slice turned about its vertical axis as in Aida's stack: narrowed and its left edge raised
    turn = Affine2D(np.array([[0.72, 0, 0], [-0.22, 1, 0.22], [0, 0, 1]]))
    s, step = 0.50, np.array([0.075, 0.035])  # the back slices step up and to the right
    a0, b0 = 0.07, 0.07
    for k in (2, 1, 0):  # back to front
        a, b = a0 + k * step[0], b0 + k * step[1]
        T = turn + card.region((a, b, a + 0.72 * s, b + 1.22 * s), (0, 0), (0.72, 1.22))
        ax.imshow(img, cmap="gray", vmin=0, vmax=1, extent=(0, 1, 0, 1), transform=T, zorder=3 + 0.1 * (2 - k),
                  interpolation="lanczos")
        ax.add_patch(Rectangle((0, 0), 1, 1, fc="none", ec="white", lw=0.6, transform=T, zorder=3.05 + 0.1 * (2 - k)))
    # the network: encoder bars shrink, decoder bars grow, each half on a light background
    T = card.region((0.66, 0.15, 1.00, 0.67), (0, 0), (9, 1), equal=False)
    heights = (0.9, 0.7, 0.5, 0.32)
    for x0, x1, fc in ((0.25, 4.35, tint(MUTED, 0.16)), (4.65, 8.75, tint(MUTED, 0.30))):
        ax.add_patch(Rectangle((x0, 0), x1 - x0, 1, fc=fc, ec="none", transform=T, zorder=3))
    for j, h in enumerate(heights + heights[::-1]):
        x = 0.55 + j * 1.05 + (0.1 if j >= 4 else 0)
        ax.add_patch(Rectangle((x, 0.5 - h / 2), 0.45, h, fc=tint(MUTED, 0.75) if j < 4 else darken(MUTED, 0.15),
                               ec=darken(MUTED, 0.45), lw=0.5, transform=T, zorder=5))
    tree_on(card, (1.08, 0.04, w - 0.03, 0.76), sc, sc.colours({}))


def stage_features(card, sc):
    w = card.w
    show = {("LAD", 0): np.array(to_rgb(SERIES[0])), ("CX", 0): np.array(to_rgb(SERIES[0]))}
    bifurcation_on(card, (0.03, 0.04, 0.84, 0.76), sc, sc.colours(show), marks=True)
    tree_on(card, (0.90, 0.04, w - 0.03, 0.76), sc, curvature_colours(sc))


def stage_reliability(card, rng):
    w, ax = card.w, card.ax
    h = w / 2
    T = card.region((0.09, 0.10, h - 0.05, 0.70), (-2.6, -1.2), (2.6, 1.5), equal=False)
    m = np.clip(rng.normal(0, 1, 40), -2.4, 2.4)
    d = 0.15 + rng.normal(0, 0.35, 40)
    ax.scatter(m, d, s=2.5, color=darken(MUTED, 0.2), lw=0, zorder=6, transform=T)
    for y, ls in ((0.15, "-"), (0.85, (0, (2, 1.5))), (-0.55, (0, (2, 1.5)))):
        ax.plot([-2.6, 2.6], [y, y], color=INK, lw=0.6, ls=ls, zorder=6, transform=T)
    axes_lines(ax, T, -2.6, 2.6, -1.2, 1.5)
    T = card.region((h + 0.06, 0.10, w - 0.07, 0.70), (-0.6, -1.5), (1.6, 2.2), equal=False)
    for k, mu in enumerate((0.0, 0.7)):
        y = rng.normal(mu, 0.45, 30)
        ax.scatter(k + rng.uniform(-0.18, 0.18, 30), y, s=2.5, color=darken(MUTED, 0.2), lw=0, zorder=6, transform=T)
        ax.plot([k - 0.28, k + 0.28], [mu, mu], color=INK, lw=0.9, solid_capstyle="butt", zorder=7, transform=T)
    axes_lines(ax, T, -0.6, 1.6, -1.5, 2.2)


def years_arrow(card, a0, a1, b):
    """The arrow of the 10 years between the baseline scan and the follow-up read, labelled above."""
    card.ax.annotate("", xy=card.pt(a1, b), xytext=card.pt(a0, b),
                     arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.8, mutation_scale=6, shrinkA=0, shrinkB=0),
                     zorder=6)
    card.text((a0 + a1) / 2, b + 0.09, "10 years", color=INK2)


ANY = 0.35  # the plaque of the binary outcome: any plaque, the lumen only a little narrowed


def outcome_pair(card, sc, a0, a1):
    """The binary outcome: an artery with plaque (1) above a plaque-free one (0), labelled at the right."""
    for (b0, b1), amount, lab in (((0.43, 0.75), ANY, "1"), ((0.05, 0.37), 0.0, "0")):
        plaque_artery(card, (a0, b0, a1, b1), sc, 8.0, 18.0, amount=amount)
        card.text(a1 + 0.05, (b0 + b1) / 2, lab, color=INK)


def stage_models(card, sc):
    """Left to right: the inputs (the six risk factors, '+' the geometry of each model as its feature keys, one row
    per model), the outcome (an artery narrowed by plaque), then association (odds ratios) and added value (ROC)."""
    w, ax = card.w, card.ax
    # the risk factors: the glyphs of fig:intro-design, one row, in grey
    items = (hourglass, sex, cigarette, cuff, lambda a, x, y, r: tube(a, x, y, r, 0.8),
             lambda a, x, y, r: tube(a, x, y, r, 0.3))
    T = card.region((0.05, 0.57, 0.81, 0.74), (0, 0), (0.30 * len(items), 0.30))
    on = OnCard(ax, T, lw=0.6)
    for k, draw in enumerate(items):
        draw(on, 0.30 * (k + 0.5), 0.15, 0.11)
    card.text(0.43, 0.485, "+", color=INK, fontsize=SMALL + 1)
    # the three models, each as its feature keys, centred under the risk factors
    angle, asym, average, profile = lad_keys(sc)
    rows = ((0.36, (angle, asym)), (0.23, (average,)), (0.10, (profile,)))
    gw, gh, sep = 0.20, 0.12, 0.03
    for b, draws in rows:
        a0 = 0.43 - (len(draws) * gw + (len(draws) - 1) * sep) / 2
        for j, draw in enumerate(draws):
            a = a0 + j * (gw + sep)
            draw(OnCard(ax, card.region((a, b - gh / 2, a + gw, b + gh / 2), (0, 0), (0.36, 0.24))))
    # about 10 years later the binary outcome: plaque (1) or not (0)
    years_arrow(card, 0.84, 1.18, 0.40)
    outcome_pair(card, sc, 1.22, 1.72)
    # association (odds ratios with intervals) and added value (base grey, extended black)
    xa, xb = 1.99, 2.38
    T = card.region((xa - 0.16, 0.10, xa + 0.16, 0.70), (-0.6, -0.6), (1.2, 2.6), equal=False)
    forest(ax, T, [[0.35], [0.2], [0.5]], [[0.05], [-0.05], [0.15]], [[0.65], [0.45], [0.85]], [INK])
    T = card.region((xb - 0.20, 0.13, xb + 0.20, 0.67), (0, 0), (1, 1))
    t = np.linspace(0, 1, 60)
    ax.plot(t, t, color=MUTED, lw=0.5, ls=(0, (2, 1.5)), zorder=6, transform=T)
    ax.plot(t, t ** 0.55, color=MUTED, lw=0.9, zorder=6, transform=T)
    ax.plot(t, t ** 0.42, color=INK, lw=0.9, zorder=6, transform=T)
    axes_lines(ax, T, 0, 1, 0, 1)


def stage_secondary(card, sc):
    """The two secondary analyses, then their odds ratios beside the main ones. Left, severity: four LAD pieces with
    growing plaque, the ordered grades 0 (none) to 3 (moderate or worse), labelled at the right. Middle, the
    cross-sectional design: an artery with plaque (1) above a plaque-free one (0), as card 4's outcome, under 'same
    scan' where card 4 has '10 years'. Right, three rows of odds ratios of the main model (grey) and of a secondary
    analysis (black), each with its interval, without the feature keys. Thin grey lines between the three parts."""
    w, ax = card.w, card.ax
    # severity: the grades 0 to 3, bottom to top
    hb, gap = 0.13, 0.015
    for g, amount in enumerate((0.0, 0.30, 0.60, 1.0)):
        b0 = 0.035 + g * (hb + gap)
        plaque_artery(card, (0.04, b0, 0.40, b0 + hb), sc, 8.0, 18.0, amount=amount)
        card.text(0.45, b0 + hb / 2, str(g), color=INK)
    card.text(0.24, 0.71, "10 years", color=INK2)  # the grade at follow-up, as card 4
    # the cross-sectional design: plaque (1) or not (0) in the same baseline scan, labelled as card 4's '10 years'
    for (b0, b1), amount, lab in (((0.36, 0.62), ANY, "1"), ((0.04, 0.30), 0.0, "0")):
        plaque_artery(card, (0.66, b0, 1.06, b1), sc, 8.0, 18.0, amount=amount)
        card.text(1.11, (b0 + b1) / 2, lab, color=INK)
    card.text(0.88, 0.71, "same scan", color=INK2)
    for a in (0.56, 1.22):  # thin lines between the three parts
        ax.plot(*np.array([card.pt(a, 0.08), card.pt(a, 0.72)]).T, color=tint(MUTED, 0.45), lw=0.5, zorder=5)
    # the odds ratios: grey the main model, black the secondary analysis
    T = card.region((1.34, 0.06, w - 0.08, 0.62), (-0.9, -0.6), (1.2, 2.6), equal=False)
    card.text(1.56, 0.71, "main", color=MUTED)  # direct labels of the two colours
    card.text(1.98, 0.71, "secondary", color=INK)
    forest(ax, T, [[0.30, 0.20], [0.20, 0.45], [-0.25, 0.15]],
           [[0.05, -0.05], [-0.05, 0.15], [-0.45, -0.15]],
           [[0.55, 0.45], [0.45, 0.75], [-0.05, 0.45]], [MUTED, INK], offsets=(0.17, -0.17))


def main():
    sc = Scan(SCAN_ID)
    rng = np.random.default_rng(3)
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off(); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal")
    cards = []
    for r in (0, 1):
        ks = [k for k in range(len(CW)) if ROW[k] == r]
        x = (W - sum(CW[k] for k in ks) - GAP * (len(ks) - 1)) / 2
        for k in ks:
            c = Card(ax, x, ROW_Y0[r], CW[k])
            c.draw()
            ax.text(x + CW[k] / 2, ROW_Y0[r] + CH + HEAD_GAP + HEAD_H / 2, STAGES[k], ha="center", va="center",
                    fontsize=HEAD, color="white", fontname="cmb10", zorder=3)
            cards.append(c)
            x += CW[k] + GAP

    stage_extraction(cards[0], sc)
    stage_features(cards[1], sc)
    stage_reliability(cards[2], rng)
    stage_models(cards[3], sc)
    stage_secondary(cards[4], sc)

    out = Path(__file__).with_suffix("")
    fig.savefig(f"{out}.pdf", dpi=400)
    fig.savefig(f"{out}.png", dpi=250)
    for k, c in enumerate(cards, 1):  # each stage on its own
        lo, hi = c.x0 - GAP / 2, c.x0 + c.w + GAP / 2
        bot, top = c.y0 - 0.03, c.y0 + CH + HEAD_GAP + HEAD_H + 0.03
        fig.savefig(HERE / f"method_overview_stage{k}.png", dpi=250,
                    bbox_inches=Bbox([[max(lo, 0), max(bot, 0)], [min(hi, W), min(top, H)]]))
    plt.close(fig)
    print(f"wrote {out.name}.{{pdf,png}} and method_overview_stage1-{len(cards)}.png")


if __name__ == "__main__":
    main()
