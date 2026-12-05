"""A visual walk-through of registration.py on made-up arteries: one page per step, drawn with the script's own
functions, so the pictures show what the code does. Needs no data.

    python CGPS_data/thesis_final/registration_explained.py     # -> registration_explained.pdf next to this script

Written 2026-12-05 (user: "make a pdf explaining visually what the code does"). The arteries are the synthetic LADs of
registration.check (one template seen through random warps h(s) = m s + p); the groups in the last page are planted.
"""
import textwrap
from pathlib import Path

import numpy as np

import registration as rg
from registration import ct, cc, INK, INK2, SERIES, PALETTE

HERE = Path(__file__).resolve().parent
MUTED = "#8a8984"
GREY = "#c9c8c3"
XYZ = (SERIES[0], SERIES[1], SERIES[2])
GROUPS = (SERIES[0], SERIES[1])  # plaque-free, plaque


def page(plt, title, text, rows=1, cols=3, height=7.4, **kw):
    fig = plt.figure(figsize=(10.5, height))
    fig.text(0.04, 0.965, title, fontsize=14, color=INK, va="top", weight="bold")
    fig.text(0.04, 0.915, "\n".join(textwrap.wrap(text, 150)), fontsize=8.8, color=INK2, va="top", linespacing=1.45)
    gs = fig.add_gridspec(rows, cols, left=0.07, right=0.97, bottom=0.08, top=kw.pop("top", 0.74), **kw)
    return fig, gs


def ax_of(fig, spec, title, **kw):
    ax = fig.add_subplot(spec, **kw)
    if kw.get("projection") != "3d":
        cc.style(ax)
    ax.set_title(title, fontsize=9.5, color=INK, loc="left")
    return ax


def box(ax, x, y, w, h, head, body, colour):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02", fc="white",
                                ec=colour, lw=1.6))
    ax.text(x + 0.015, y + h - 0.03, head, fontsize=10, color=INK, va="top", weight="bold")
    ax.text(x + 0.015, y + h - 0.09, body, fontsize=8.2, color=INK2, va="top", linespacing=1.5)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1.2))


# ---------------------------------------------------------------- pages

def p_overview(plt):
    fig = plt.figure(figsize=(10.5, 7.4))
    fig.text(0.04, 0.965, "registration.py: what it does", fontsize=15, color=INK, va="top", weight="bold")
    fig.text(0.04, 0.915, "\n".join(textwrap.wrap(
        "Sangalli et al. (2009), Section 3, applied to the LAD, LCx and RCA. Bends sit at different distances from "
        "the ostium in different people (phase). Registration lines the arteries up first, so the FPCA afterwards "
        "describes how much the aligned arteries bend (amplitude), and the warps themselves describe where. Three "
        "runs; the choices are made in the middle run, which reads no plaque data. Every picture on the next pages "
        "is drawn with the script's own functions on made-up arteries.", 150)),
        fontsize=9, color=INK2, va="top", linespacing=1.45)
    ax = fig.add_axes([0.03, 0.05, 0.94, 0.72])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    w, h = 0.29, 0.62
    box(ax, 0.01, 0.3, w, h, "1  --collect  (slow, once)",
        "Step 1. For every participant\n(plaque-free or plaque at baseline):\n\n"
        "the tracer tree  $\\rightarrow$  split_trunks.split\n  $\\rightarrow$ each artery's points x, y, z\n  $\\rightarrow$ arc length s from the "
        "ostium\n  $\\rightarrow$ segment boundaries\n  $\\rightarrow$ the cohort's curvature profile\n\nSaved as csv on the server\n"
        "(individual data, stays there).", SERIES[0])
    box(ax, 0.355, 0.3, w, h, "2  --diagnose  (no plaque data)",
        "LAD only, its first 65 mm (pLAD, mLAD)\n"
        "Step 2  position = s, mm from the ostium\n           (no stretch to [0, 1])\n"
        "Step 3  smooth x, y, z $\\rightarrow$ x', y', z'\n           (local polynomial, degree 4, 3 mm)\n"
        "Step 4  register on x', y', z':\n           warps h(s) = m s + p, loop until\n"
        "           the median gain is below 0.01\n"
        "Step 5  report: similarity before/after,\n           m and p, iterations (+ --rotate)\n"
        "Step 7  window table from lengths only\n\n"
        "Pressing play = collect (if needed) +\ndiagnose without and with rotation.", SERIES[1])
    box(ax, 0.70, 0.3, w, h, "3  --analyse --window ...",
        "Step 6  registered curvature\n           C(s) = kappa((s - p) / m)\n"
        "Step 8  FPCA inside the window\n           A: around the sample mean (Sangalli)\n"
        "           B: each curve's own mean removed\n"
        "Step 9  pLAD and mLAD part, each: plaque-\n           free vs plaque in that segment,\n           adjusted for the six risk factors:\n"
        "           amplitude: K scores, LR q = K\n           phase: m and p, LR q = 2\n\n"
        "Both definitions: obstructive and any.", SERIES[2])
    arrow(ax, 0.30 + 0.012, 0.61, 0.355 - 0.012, 0.61)
    arrow(ax, 0.645 + 0.012, 0.61, 0.70 - 0.012, 0.61)
    ax.text(0.5, 0.17, "Step 10, between run 2 and run 3: you read registration_diagnostics.md, choose the LAD "
            "window and rotation yes/no,\nand record them (dated, in CLAUDE.md) before any follow-up outcome is "
            "linked.", ha="center", fontsize=9, color=INK, linespacing=1.5,
            bbox=dict(boxstyle="round,pad=0.6", fc="#f4f3ef", ec=GREY))
    return fig


def p_smoothing(plt, rng):
    s, Y = rg.made_curve(1.0, 0.0, 85, rng, noise=0.08)
    grid, G = rg.smooth_derivatives(s, Y)
    fig, gs = page(plt, "Steps 1-3: one artery, its position from the ostium, and its derivatives",
                   "Each artery comes as points x, y, z with s = the distance along the centerline from the ostium "
                   "(mm). Nothing is stretched: a 70 mm artery stays 70 mm long. Each coordinate is then smoothed "
                   "against s with a local polynomial of degree 4: around every grid point (each 0.5 mm) a "
                   "polynomial is fitted by weighted least squares, the weights a Gaussian bell of SD 3 mm, and its "
                   "slope at the point is the derivative. x', y', z' say which way the artery heads at each mm; they "
                   "are what the registration aligns.", wspace=0.32, width_ratios=(1.3, 1, 1))
    ax = ax_of(fig, gs[0, 0], "a  the centerline (made-up LAD)", projection="3d")
    sc = ax.scatter(*Y.T, c=s, cmap="viridis", s=3)
    ax.scatter(*Y[0], color=INK, s=30)
    ax.text(*Y[0], "  ostium, s = 0", fontsize=8, color=INK)
    for b, lab in ((25, "pm"), (50, "md")):
        i = np.searchsorted(s, b)
        ax.scatter(*Y[i], color=PALETTE[6], s=25, marker="D")
        ax.text(*Y[i], f"  {lab} boundary", fontsize=7.5, color=PALETTE[6])
    ax.set_xticklabels([]), ax.set_yticklabels([]), ax.set_zticklabels([])
    cb = fig.colorbar(sc, ax=ax, shrink=0.55, pad=0.02)
    cb.set_label("s (mm from the ostium)", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    ax = ax_of(fig, gs[0, 1], "b  x against s, and the smoothing window at s = 30")
    ax.plot(s, Y[:, 0], ".", ms=2, color=MUTED, label="points")
    ax.plot(s, Y[:, 0] - Y[0, 0] + Y[0, 0], lw=0)
    s0 = 30
    w = np.exp(-0.5 * ((s - s0) / rg.BW) ** 2)
    near = np.abs(s - s0) <= 4 * rg.BW
    V = (s[near] - s0)[:, None] ** np.arange(rg.DEGREE + 1)
    beta = np.linalg.lstsq(V * np.sqrt(w[near])[:, None], Y[near, 0] * np.sqrt(w[near]), rcond=None)[0]
    xx = np.linspace(s0 - 8, s0 + 8, 60)
    ax.plot(xx, ((xx - s0)[:, None] ** np.arange(rg.DEGREE + 1)) @ beta, color=SERIES[2], lw=1.8,
            label="local polynomial at s = 30")
    ax.plot(xx, beta[0] + beta[1] * (xx - s0), "--", color=INK, lw=1, label=f"its slope = x'(30) = {beta[1]:.2f}")
    lo = ax.get_ylim()[0]
    ax.fill_between(s, lo, lo + w * 4, color=SERIES[1], alpha=0.35, lw=0, label="Gaussian weights, SD 3 mm")
    ax.set_xlabel("s (mm)", fontsize=8.5)
    ax.set_ylabel("x (mm)", fontsize=8.5)
    ax.legend(fontsize=7, frameon=False, loc="upper right")
    ax = ax_of(fig, gs[0, 2], "c  the derivatives x', y', z' on a 0.5 mm grid")
    for c, lab in enumerate("xyz"):
        ax.plot(grid, G[:, c], color=XYZ[c], lw=1.5, label=f"{lab}'")
    ax.axhline(0, color=GREY, lw=0.6)
    ax.set_xlabel("s (mm)", fontsize=8.5)
    ax.set_ylabel("change in mm per mm of artery", fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, ncol=3)
    return fig


def p_similarity(plt, rng):
    s, Y = rg.made_curve(1.0, 0.0, 85, rng)
    s2, Y2 = rg.made_curve(1.07, 4.0, 75, rng)
    A = dict(zip(("grid", "G"), rg.smooth_derivatives(s, Y)))
    B = dict(zip(("grid", "G"), rg.smooth_derivatives(s2, Y2)))
    S = np.arange(-20, 120, rg.STEP)
    GA, okA = rg.warped(A, 1.0, 0.0, S)
    GB, okB = rg.warped(B, 1.0, 0.0, S)
    r0 = rg.similarity(GB, okB, GA, okA)
    a, b, r1 = rg.best_step(B, 1.0, 0.0, S, np.nan_to_num(GA), okA)
    GBw, okBw = rg.warped(B, a, b, S)
    fig, gs = page(plt, "Step 4a: how alike two arteries are (the similarity) and the warp h(s) = m s + p",
                   "The similarity compares two arteries' derivatives on the stretch both cover: per coordinate the "
                   "cosine of the two curves, sum(g1' g0') / sqrt(sum g1'^2 sum g0'^2), then the mean over x, y, z "
                   "(Sangalli's index (2)). 1 = the same shape along s. The warp h(s) = m s + p moves a curve along "
                   "the common axis: p shifts it (mm), m stretches it (m = 1.05 is 5% longer). Here curve B is the "
                   "same artery as A seen 4 mm later and 7% stretched; the best warp within one step (at most "
                   "5 mm and 10%) finds it.", wspace=0.3)
    for j, (title, G, ok, r) in enumerate((("a  before: B as measured", GB, okB, r0),
                                            (f"b  after: B warped, m = {a:.3f}, p = {b:.1f} mm", GBw, okBw, r1))):
        ax = ax_of(fig, gs[0, j], title)
        ov = ok & okA
        ax.axvspan(S[ov][0], S[ov][-1], color="#f4f3ef", lw=0)
        ax.plot(S[okA], GA[okA, 0], color=INK, lw=1.4, label="A, x'")
        ax.plot(S[ok], G[ok, 0], color=SERIES[1], lw=1.6, label="B, x'")
        ax.text(0.03, 0.04, f"similarity = {r:.3f}", transform=ax.transAxes, fontsize=9, color=INK,
                bbox=dict(fc="white", ec=GREY, boxstyle="round"))
        ax.set_xlabel("common axis (mm)", fontsize=8.5)
        ax.legend(fontsize=7.5, frameon=False, loc="upper right")
        if j == 0:
            ax.text(S[ov][0] + 1, ax.get_ylim()[1] * 0.92, "overlap (shaded)", fontsize=7, color=INK2)
    ax = ax_of(fig, gs[0, 2], "c  warps: where s on the artery lands")
    u = np.linspace(0, 80, 50)
    for (m, p, lab, col) in ((1, 0, "identity", MUTED), (1, 5, "shift p = 5 mm", SERIES[0]),
                             (1.1, 0, "stretch m = 1.10", SERIES[1]), (0.92, -4, "m = 0.92, p = -4", SERIES[2])):
        ax.plot(u, m * u + p, color=col, lw=1.6, label=lab)
    ax.set_xlabel("s on the artery (mm from its ostium)", fontsize=8.5)
    ax.set_ylabel("h(s), position on the common axis", fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False)
    return fig


def p_iteration(plt, cv, reg):
    S = reg["S"]
    n = len(cv)
    ref0 = rg.reference(cv, np.tile([1.0, 0.0], (n, 1)), S)
    fig, gs = page(plt, "Step 4b: the loop that registers all arteries together (Procrustes)",
                   "Start with no warps. Then repeat: (E) the reference = a loess smooth (span 20%) of all curves' "
                   "current x', y', z' together; (M) for each curve, the warp step (at most +-5 mm, +-10%) that makes "
                   "it most similar to the reference, added onto its warp so far, the whole warp kept within m 0.8-1.25 and "
                   "p between -10 and 10 mm and at least 80% of the curve overlapping the reference; (normalise) one common map so the "
                   "mean m = 1 and mean p = 0, so the common axis keeps the cohort's average scale. Stop after the "
                   "first round in which the median curve's similarity rose by less than 0.01 (the safeguard is 30 rounds). "
                   f"Below: {n} made-up LADs, x' only.", rows=1, cols=3, wspace=0.3)
    for j, (title, warps, ref) in enumerate((("a  before: as measured from the ostium", np.tile([1.0, 0.0], (n, 1)),
                                              ref0),
                                             ("b  after registration", reg["warps"], reg["ref"]))):
        ax = ax_of(fig, gs[0, j], title)
        for i, c in enumerate(cv):
            G, ok = rg.warped(c, *warps[i], S)
            ax.plot(S[ok], G[ok, 0], color=GREY, lw=0.6)
        ok = ~np.isnan(ref[:, 0])
        ax.plot(S[ok], ref[ok, 0], color=SERIES[2], lw=2, label="reference (loess)")
        ax.set_xlabel("common axis (mm)", fontsize=8.5)
        ax.set_ylabel("x'", fontsize=8.5)
        ax.set_xlim(-5, 95)
        ax.legend(fontsize=7.5, frameon=False, loc="lower left")
    ax = ax_of(fig, gs[0, 2], "c  similarity per round")
    h = [x[~np.isnan(x)] for x in reg["history"]]
    ax.boxplot(h, showfliers=False, widths=0.55, medianprops=dict(color=SERIES[1]))
    ax.set_xticks(range(1, len(h) + 1), ["before"] + [str(i) for i in range(1, len(h))], fontsize=7.5)
    gain = np.nanmedian(reg["history"][-1] - reg["history"][-2])
    ax.text(0.97, 0.05, f"mean {np.mean(h[0]):.3f} $\\rightarrow$ {np.mean(h[-1]):.3f}\nlast round: median gain "
            f"{gain:.4f}\n$<$ 0.01, so it stopped", transform=ax.transAxes, ha="right", fontsize=8, color=INK,
            bbox=dict(fc="white", ec=GREY, boxstyle="round"))
    ax.set_xlabel("round", fontsize=8.5)
    ax.set_ylabel("similarity to the reference", fontsize=8.5)
    return fig


def p_window(plt, cv, reg, win):
    W = reg["warps"]
    dom = np.array([rg.registered_domain(c["prof"], *w) for c, w in zip(cv, W)])
    fig, gs = page(plt, "Steps 5 and 7: the warps and the window",
                   "The warps are reported as they are: m (stretch) and p (shift, mm) per artery. The window is the "
                   "stretch of the common axis that the analysis uses. Every artery covers a different stretch after "
                   "warping (its start m*0 + p, its end m*L + p), and the FPCA needs one shared grid, so the window "
                   "table lists the stretch covered completely by 100%, 95% and 90% of the arteries, and how many "
                   "that keeps. It uses lengths only. Arteries that do not cover the chosen window are left out of "
                   "the FPCA.", cols=3, wspace=0.32, width_ratios=(1, 1, 1.6))
    for j, (k, lab, unit) in enumerate(((0, "a  stretch m", ""), (1, "b  shift p", " (mm)"))):
        ax = ax_of(fig, gs[0, j], lab)
        ax.hist(W[:, k], bins=12, color=SERIES[j], ec="white")
        ax.axvline(W[:, k].mean(), color=INK, lw=1, ls="--")
        ax.set_xlabel(("m" if k == 0 else "p") + unit, fontsize=8.5)
        ax.set_ylabel("arteries", fontsize=8.5)
    ax = ax_of(fig, gs[0, 2], "c  the stretch each artery covers after warping, and the windows")
    o = np.argsort(dom[:, 1])
    for r, i in enumerate(o):
        ax.plot(dom[i], [r, r], color=GREY, lw=1.2)
    cols = (SERIES[2], SERIES[1], SERIES[0])
    for (cov, a, b, n), col, y in zip(win, cols, (1.08, 1.03, 0.98)):
        ax.axvspan(a, b, color=col, alpha=0.12, lw=0)
        ax.plot([a, b], [len(o) * y] * 2, color=col, lw=3, solid_capstyle="butt",
                label=f"{100 * cov:.0f}% cover it: {a:.1f} to {b:.1f} mm, {n} arteries kept")
    ax.set_ylim(-1, len(o) * 1.13)
    ax.set_xlim(dom[:, 0].min() - 5, dom[:, 1].max() + 5)
    ax.legend(fontsize=7.5, frameon=True, framealpha=0.95, edgecolor=GREY, loc="lower left")
    ax.set_yticks([])
    ax.set_xlabel("common axis (mm)", fontsize=8.5)
    ax.set_ylabel("arteries, by where they end", fontsize=8.5)
    return fig


def p_curvature(plt, cv, reg, window):
    W = reg["warps"]
    keep, X, grid = rg.registered_curvature([c["prof"] for c in cv], W, window)
    fig, gs = page(plt, "Step 6: the curvature profile, before and after registration",
                   "The warps were found on the derivatives; they are then applied to the cohort's curvature profile "
                   "(Methods 02c), unchanged in value: C(s) = kappa((s - p) / m), the curvature the artery had at the "
                   "spot that h moves to s. Before, each bend sits at a different distance from the ostium and the "
                   "mean smears it out; after, the bends line up and the mean keeps them. The FPCA is run on the "
                   "right panel, inside the window.", cols=2, wspace=0.22)
    for j, (title, warp) in enumerate((("a  before: curvature against s from the ostium", False),
                                       (f"b  after: registered, window {window[0]:.0f} to {window[1]:.0f} mm",
                                        True))):
        ax = ax_of(fig, gs[0, j], title)
        if warp:
            for x in X:
                ax.plot(grid, x, color=GREY, lw=0.6)
            ax.plot(grid, X.mean(0), color=SERIES[1], lw=2.2, label="mean")
        else:
            G = np.arange(window[0], window[1] + 1e-9, rg.STEP)
            Xr = np.array([np.degrees(np.interp(G, *c["prof"])) for c in cv])
            for x in Xr:
                ax.plot(G, x, color=GREY, lw=0.6)
            ax.plot(G, Xr.mean(0), color=SERIES[1], lw=2.2, label="mean")
        ax.set_xlabel("mm" + (" on the common axis" if warp else " from the ostium"), fontsize=8.5)
        ax.set_ylabel("curvature (degrees/mm)", fontsize=8.5)
        ax.legend(fontsize=8, frameon=False)
    return fig, X, grid, keep


def p_fpca(plt, X, grid):
    fig, gs = page(plt, "Step 8: FPCA of the registered curvature, two variants",
                   "Both variants find the main ways the registered profiles differ from each other. A (Sangalli): "
                   "around the sample mean, so component 1 often says 'more or less curvature overall'. B (as in the "
                   "rest of the thesis): each profile's own mean is removed first, so the components describe where "
                   "along the window it bends more, and the average curvature enters the test model as its own term. "
                   "Each panel: the mean (black) and the mean +- 2 SD of that component's score (coloured).",
                   rows=2, cols=3, wspace=0.3, hspace=0.55)
    for r, (v, fit) in enumerate((("A", rg.fpca_mean(X, 3)), ("B", cc.fpca(X, 3)))):
        mu, V, lam, fve = fit[:4]
        for k in range(3):
            ax = ax_of(fig, gs[r, k], f"{v}  component {k + 1}  ({100 * fve[k]:.0f}% of the variation)")
            d = 2 * np.sqrt(lam[k]) * V[k]
            ax.plot(grid, mu, color=INK, lw=1.4)
            ax.plot(grid, mu + d, color=rg.COMP_COLOURS[k], lw=1.6, label="+2 SD")
            ax.plot(grid, mu - d, color=rg.COMP_COLOURS[k], lw=1.6, ls="--", label="-2 SD")
            ax.set_xlabel("common axis (mm)", fontsize=8)
            if k == 0:
                ax.set_ylabel("degrees/mm" + (" (own mean removed)" if v == "B" else ""), fontsize=8)
                ax.legend(fontsize=7, frameon=False)
    return fig


def p_tests(plt):
    import association_models as am
    import baseline_plaque_geometry as bpg
    fig, gs = page(plt, "Step 9: plaque-free against plaque, adjusted for the six risk factors",
                   "Two questions per artery, each a logistic regression of plaque (1) against plaque-free (0) with the "
                   "six risk factors in both models. Amplitude: do the aligned arteries bend differently? The K "
                   "scores (per SD) are added, LR test with q = K. Phase: do the bends sit at different places? m and "
                   "p (per SD) are added, LR test with q = 2. Below, made-up cohorts with one difference planted "
                   "each: on the left the plaque group's bend sits 4 mm later (phase), on the right it is sharper "
                   "(amplitude). Each test finds its own and leaves the other.", cols=2, wspace=0.25)
    for j, (kw, title) in enumerate((({"shift_group": 4.0}, "a  planted: the bend sits 4 mm later (phase)"),
                                     ({"bend_group": 1.0}, "b  planted: the bend is sharper (amplitude)"))):
        cl, pr, bd, D, _ = rg.synthetic_rows(n=160, seed=5, **kw)
        res = rg.diagnose(cl, pr, bd, False, 20, verbose=False)
        r = res["LAD"]
        win = r["windows"][0]
        cv, W = r["curves"], r["reg"]["warps"]
        keep, X, grid = rg.registered_curvature([c["prof"] for c in cv], W, (win[1], win[2]))
        y = bpg.group_of(D, ct.NAMES["LAD"]).reindex([cv[i]["id"] for i in keep]).to_numpy(float)
        amp, ph = rg.tests(X, y, D.loc[[cv[i]["id"] for i in keep]], W[keep], 3, "A")
        Z = amp["fit"][4] / amp["fit"][4].std(axis=0, ddof=1)
        Wz = (W[keep] - W[keep].mean(0)) / W[keep].std(0, ddof=1)
        ax = ax_of(fig, gs[0, j], title)
        cols = [("p (shift)", Wz[:, 1]), ("m (stretch)", Wz[:, 0]),
                ("score 1", Z[:, 0]), ("score 2", Z[:, 1]), ("score 3", Z[:, 2])]
        for x, (lab, v) in enumerate(cols):
            for g in (0, 1):
                vv = v[y == g]
                xs = x + (g - 0.5) * 0.36 + rng_j.uniform(-0.07, 0.07, len(vv))
                ax.scatter(xs, vv, s=5, color=GROUPS[g], alpha=0.5, lw=0,
                           label=(("plaque-free", "plaque")[g] if x == 0 else None))
                ax.plot([x + (g - 0.5) * 0.36 - 0.13, x + (g - 0.5) * 0.36 + 0.13], [vv.mean()] * 2, color=INK, lw=1.6)
        ax.axvline(1.5, color=GREY, lw=0.8)
        ax.set_xticks(range(len(cols)), [c[0] for c in cols], fontsize=8)
        ax.set_ylabel("per SD", fontsize=8.5)
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi + 1.2)
        ax.text(0.5, hi + 0.6, f"phase test (m, p), q = 2:\n$p$ {bpg.fmt_p_tex(ph['p'])}", ha="center", fontsize=8,
                color=INK)
        ax.text(3, hi + 0.6, f"amplitude test (3 scores), q = 3:\n$p$ {bpg.fmt_p_tex(amp['p'])}", ha="center", fontsize=8,
                color=INK)
        ax.legend(fontsize=7.5, frameon=False, loc="lower left", markerscale=2)
    return fig


rng_j = np.random.default_rng(7)


def main():
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    cc.setup_mpl()
    rng = np.random.default_rng(3)
    cl, pr, bd, _, _ = rg.synthetic_rows(n=60, seed=2)
    cv = rg.curves_of(cl, pr, bd, "LAD")
    reg = rg.register(cv, max_iter=30)
    win = rg.window_table([c["prof"] for c in cv], reg["warps"])
    window = (np.ceil(win[1][1]), np.floor(win[1][2]))
    out = HERE / "registration_explained.pdf"
    with PdfPages(out) as pdf:
        figs = [p_overview(plt), p_smoothing(plt, rng), p_similarity(plt, rng), p_iteration(plt, cv, reg),
                p_window(plt, cv, reg, win)]
        f, X, grid, _ = p_curvature(plt, cv, reg, window)
        figs += [f, p_fpca(plt, X, grid), p_tests(plt)]
        for f in figs:
            pdf.savefig(f)
            plt.close(f)
    print(out)


if __name__ == "__main__":
    main()
