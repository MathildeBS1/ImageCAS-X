"""Which FPCA set-up describes the curvature profiles best? A comparison of options on the LAD, LCx and RCA.

    python CGPS_data/thesis_final/fpca_options.py [--rows DIR] [--ct-rows DIR] [--workers 8] [--limit N]
                                                  [--boot 200] [--from-rows] [--out MD]
    python CGPS_data/thesis_final/fpca_options.py --check   # synthetic profiles, needs no data

Written 2026-12-04 (user: "make a test for the different fpca options, so we can choose the best one for all rca, lad
and lcx, it might be to do segment wise, maybe I should consider smoothing before running fpca"), after the full-LAD
FPCA of curvature_covariates.py explained only 15%, 9% and 6% of the variation with its first three components.

No outcome is read, so the choice can be made before the outcome is linked (as Methods 05 requires for K).

Profiles: the analysed cohort of the text (curvature_covariates.analysed); per artery the profile of
curvature_feature.curvature_profile on the split_trunks.split artery (the cohort's functions) and its segment
boundaries pm and md. Raw profiles (individual data) are saved in --rows and stay on the server.

Options (every combination is one set-up):
  unit        the whole artery, or one segment (proximal, mid, distal; the profile points inside it).
  alignment   whole artery only. uniform: t from 0 at the first to 1 at the last profile point (Methods 05).
              landmark: piecewise linear in arc length, so that the proximal/mid and mid/distal boundaries of every
              participant land at the same t (the cohort mean of their uniform t), so a bend at a boundary is at the
              same t in everyone. A segment is aligned at its two ends by construction.
  smoothing   none, or a Gaussian kernel average along arc length with an SD of 2 or 5 mm, applied to the profile of
              the whole artery before it is cut or put on the grid (so segment ends are not edge points). The
              curvature itself already averages over its 5 mm chords (Methods 02c, no separate smoothing).
Then, as in curvature_covariates.py and Methods 05: 50 grid values (degrees/mm), each curve minus its own mean, FPCA
of the covariance; a curve under 10 mm or with fewer than five profile points is left out.

Measures of each set-up:
  FVE         of components 1 to 3 and their sum; K80, the components needed for 80% of the variation.
  stability   Methods 05 / app:fpca-model: FPCA on --boot bootstrap samples of the curves; for each of the first
              five components the median over samples of the largest |cos| with a component of the sample (1: the
              shape returns unchanged up to its sign). K stable: the components with median |cos| >= 0.9 before
              the first one below.
  roughness   of components 1 to 3: the mean sum of squared second differences of the unit-length eigenfunction
              (0 for a straight line; grows with wiggles), to tell broad shapes from noise.

Pooling check (2026-12-04, user: "we should have all the main arteries like the curvature model", then "yes" to a
check before pooling): could one FPCA serve all nine segments of the curvature GLMM? For each segment, the curves
(segment ends aligned, each minus its own mean) minus the segment's mean shape, so the shape a segment has by design is
removed and only how participants deviate from it remains. Three FPCAs of these deviations: the segment's own, one
pooled over all nine segments, one pooled over the three segments of its artery. Per segment: captured, the variance
the pooled first K components hold in that segment as a % of what its own first K hold (100: pooling loses nothing),
and for each own component its length inside the span of the pooled first K (1: fully described by them). Stability of
the pooled FPCAs as above, but resampling participants, so all segments of a participant enter a sample together.
Run for every smoothing level; the figure (fpca_pooling, --pool-smooth) overlays per artery and component the nine
own components (proximal yellow, mid pink, distal purple, the colours of the thesis) on the pooled ones.

How to choose (also printed in the report): smoothing always raises the FVE, since it removes variation no component
can hold, so the FVE alone favours the most smoothing. Prefer the simplest set-up whose first components are
stable and broad, and smooth only as much as needed for that; a smoothing SD at or below the 5 mm chord changes the
profile little. The chosen set-up must then be written into Methods 05 (it now says uniform t, no smoothing, the
proximal and mid LAD).

Writes fpca_options.md next to this script (aggregates only, counts 1-4 as <5) and, per artery, a figure of the
eigenfunctions of the whole-artery set-ups (fpca_options_<artery>.pdf/.png in --rows; shapes only, no participant)
and one of each segment's own FPCA at every smoothing level (fpca_segments_<artery>; added 2026-12-04, user).
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # the shared modules in CGPS_data/
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "Thesis_coronary" / "setup"))
import cohort_tables as ct  # noqa: E402
import curvature_covariates as cc  # noqa: E402
from figure_colours import INK, INK2, MUTED, SERIES  # noqa: E402

SMOOTH = (0.0, 2.0, 5.0)  # Gaussian SD in mm; 0 = none
ALIGN = ("uniform", "landmark")
KMAX = 5  # components checked for stability
STABLE = 0.9  # median |cos| (Methods 05)
PART_NAMES = ("proximal", "mid", "distal")


# ---------------------------------------------------------------- curves (pure, tested by --check)

def smooth(pos, kappa, sd):
    """Gaussian kernel average of the profile along arc length (SD in mm); normalised, so the ends are not pulled."""
    if sd <= 0:
        return np.asarray(kappa, float)
    pos, kappa = np.asarray(pos, float), np.asarray(kappa, float)
    w = np.exp(-0.5 * ((pos[:, None] - pos[None, :]) / sd) ** 2)
    return w @ kappa / w.sum(axis=1)


def to_grid(pos, kappa, knots_pos, knots_t):
    """50 grid values (degrees/mm) of the profile, with arc length mapped to t piecewise linearly through the knots."""
    t = np.interp(pos, knots_pos, knots_t)
    return np.degrees(np.interp(np.linspace(0, 1, cc.GRID_N), t, kappa))


def usable(pos):
    return len(pos) >= cc.MIN_POINTS and pos[-1] - pos[0] >= cc.MIN_LENGTH


def curves(profiles, unit, align, sd, tau=None):
    """Grid matrix of one set-up over the profiles [(pos, kappa, pm, md), ...] of one artery, and the n left out.
    unit: 'artery' or a part index 0/1/2; tau: the landmark t of the two boundaries (cohort means)."""
    rows, left = [], 0
    for pos, kappa, pm, md, *_ in profiles:
        k = smooth(pos, kappa, sd)
        if unit == "artery":
            if not usable(pos):
                left += 1
                continue
            if align == "landmark":
                if not pos[0] < pm < md < pos[-1]:
                    left += 1
                    continue
                rows.append(to_grid(pos, k, (pos[0], pm, md, pos[-1]), (0.0, tau[0], tau[1], 1.0)))
            else:
                rows.append(to_grid(pos, k, (pos[0], pos[-1]), (0.0, 1.0)))
        else:
            lo, hi = ((-np.inf, pm), (pm, md), (md, np.inf))[unit]
            m = (pos >= lo) & (pos < hi)
            if not usable(pos[m]):
                left += 1
                continue
            rows.append(to_grid(pos[m], k[m], (pos[m][0], pos[m][-1]), (0.0, 1.0)))
    return np.array(rows).reshape(-1, cc.GRID_N), left


def landmark_tau(profiles):
    """Cohort mean of the uniform t of the two boundaries over the usable profiles."""
    t = [((pm - p[0]) / (p[-1] - p[0]), (md - p[0]) / (p[-1] - p[0])) for p, _, pm, md, *_ in profiles
         if usable(p) and p[0] < pm < md < p[-1]]
    return tuple(np.mean(t, axis=0))


def spectrum(X):
    """FVE of every component of the curves (each minus its own mean)."""
    C = X - X.mean(axis=1, keepdims=True)
    lam = np.clip(np.sort(np.linalg.eigvalsh(np.cov(C - C.mean(axis=0), rowvar=False)))[::-1], 0, None)
    return lam / lam.sum()


def stability(X, boot, seed=0):
    """Median over bootstrap samples of the largest |cos| between each of the first KMAX components and the
    components of the sample (Methods 05), and K stable."""
    V = cc.fpca(X, KMAX)[1]
    rng = np.random.default_rng(seed)
    cos = np.empty((boot, KMAX))
    for b in range(boot):
        Vb = cc.fpca(X[rng.integers(0, len(X), len(X))], 2 * KMAX)[1]
        cos[b] = np.abs(V @ Vb.T).max(axis=1)
    med = np.median(cos, axis=0)
    k = int(np.argmin(np.r_[med >= STABLE, False]))
    return med, k


def roughness(V):
    return float(np.mean([np.sum(np.diff(v, 2) ** 2) for v in V]))


def evaluate(profiles, boot):
    """{(unit, align, sd): measures} of every set-up for one artery."""
    tau = landmark_tau(profiles)
    setups = [("artery", a, s) for a in ALIGN for s in SMOOTH] + [(p, "ends", s) for p in range(3) for s in SMOOTH]
    out = {}
    for unit, align, sd in setups:
        X, left = curves(profiles, unit, align, sd, tau)
        if len(X) < 2 * cc.GRID_N:
            out[(unit, align, sd)] = {"n": len(X), "left": left}
            continue
        fve = spectrum(X)
        V = cc.fpca(X, cc.K)[1]
        med, ks = stability(X, boot)
        out[(unit, align, sd)] = {"n": len(X), "left": left, "fve": fve[:cc.K], "k80": int(np.argmax(np.cumsum(fve) >= 0.8)) + 1,
                                  "cos": med, "k_stable": ks, "rough": roughness(V), "V": V}
    return out, tau


# ---------------------------------------------------------------- pooling check (pure, tested by --check)

SEGMENTS = [(a, part) for a in ct.ARTERIES for part in range(3)]


def seg_grids(P, sd):
    """{(artery, part): (grid matrix, participant ids)} of the segment curves (ends aligned) at smoothing sd."""
    out = {}
    for a, part in SEGMENTS:
        rows, ids = [], []
        for i, prof in enumerate(P[a]):
            X, _ = curves([prof], part, "ends", sd)
            if len(X):
                rows.append(X[0])
                ids.append(prof[4] if len(prof) > 4 else f"{a}{i}")
        out[(a, part)] = (np.array(rows).reshape(-1, cc.GRID_N), np.array(ids, dtype=object))
    return out


def deviations(X):
    """Each curve minus its own mean, then minus the mean of these curves (the segment's mean shape)."""
    C = X - X.mean(axis=1, keepdims=True)
    return C - C.mean(axis=0)


def top(D, k):
    """(first k eigenvectors as rows, all eigenvalues) of the covariance of the rows of D (already centred)."""
    lam, V = np.linalg.eigh(D.T @ D / max(len(D) - 1, 1))
    o = np.argsort(lam)[::-1]
    V = V[:, o].T[:k]
    return V * np.where(V[:, :1] < 0, -1.0, 1.0), np.clip(lam[o], 0, None)


def pooled_stability(grids, keys, boot, seed=0):
    """Median largest |cos| of each of the first KMAX pooled components over bootstrap samples of participants
    (all segments of a sampled participant enter together; mean shapes re-estimated per sample), and K stable."""
    V = top(np.vstack([deviations(grids[s][0]) for s in keys]), KMAX)[0]
    ids = np.unique(np.concatenate([grids[s][1] for s in keys]))
    rng = np.random.default_rng(seed)
    cos = np.empty((boot, KMAX))
    for b in range(boot):
        n_of = dict(zip(*np.unique(rng.choice(ids, len(ids)), return_counts=True)))
        D = []
        for s in keys:
            X, sid = grids[s]
            rep = np.array([n_of.get(i, 0) for i in sid], dtype=int)
            if rep.sum() > 1:
                D.append(deviations(np.repeat(X, rep, axis=0)))
        Vb = top(np.vstack(D), 2 * KMAX)[0]
        cos[b] = np.abs(V @ Vb.T).max(axis=1)
    med = np.median(cos, axis=0)
    return med, int(np.argmin(np.r_[med >= STABLE, False]))


def pooling(grids, boot, k=None):
    """Pooled over all segments and per artery: components, FVE, stability; per segment: own FVE, the % of its own
    first k components' variance captured by each pooled set, and the length of each own component in their span."""
    k = k or cc.K
    ok = [s for s in SEGMENTS if len(grids[s][0]) >= 2 * cc.GRID_N]
    D = {s: deviations(grids[s][0]) for s in ok}
    sets = {"all": ok, **{a: [s for s in ok if s[0] == a] for a in ct.ARTERIES}}
    pooled = {}
    for name, keys in sets.items():
        if not keys:
            continue
        V, lam = top(np.vstack([D[s] for s in keys]), k)
        med, ks = pooled_stability(grids, keys, boot)
        pooled[name] = {"V": V, "fve": lam[:k] / lam.sum(), "cos": med, "k_stable": ks, "segments": len(keys)}
    seg = {}
    for s in SEGMENTS:
        if s not in D:
            seg[s] = {"n": len(grids[s][0])}
            continue
        Vo, lam = top(D[s], k)
        S = D[s].T @ D[s] / (len(D[s]) - 1)
        own = lam[:k].sum()
        m = {"n": len(D[s]), "V": Vo, "fve": lam[:k] / lam.sum()}
        for name in ("all", s[0]):
            if name in pooled:
                Vp = pooled[name]["V"]
                m[f"captured {name}"] = 100 * np.trace(Vp @ S @ Vp.T) / own
                m[f"span {name}"] = np.linalg.norm(Vo @ Vp.T, axis=1)
        seg[s] = m
    return {"pooled": pooled, "segments": seg}


# ---------------------------------------------------------------- server

def artery_profiles(pid):
    """Raw profile rows (id, artery, pos, kappa) and boundary rows (id, artery, pm, md, end) of one participant."""
    import tracer_io
    from curvature_feature import curvature_profile
    from split_trunks import graph, split

    try:
        arts = split(*graph(tracer_io.tracer_tree(pid)), roots=tracer_io.tracer_ostia(pid))
    except Exception:  # noqa: BLE001 - no profiles; counted as missing
        return [], []
    prof, meta = [], []
    for a in ct.ARTERIES:
        if a not in arts:
            continue
        pm, md, end, _, Y, s = arts[a]
        pos, kappa = curvature_profile(Y, s=s)
        prof += [(pid, a, p, k) for p, k in zip(pos, kappa)]
        meta.append((pid, a, pm, md, end))
    return prof, meta


def collect(ids, workers=1):
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            res = pool.map(artery_profiles, ids, chunksize=4)
    else:
        res = [artery_profiles(pid) for pid in ids]
    prof = pd.DataFrame([r for p, _ in res for r in p], columns=["id", "artery", "pos", "kappa"])
    meta = pd.DataFrame([r for _, m in res for r in m], columns=["id", "artery", "pm", "md", "end"])
    return prof, meta


def by_artery(prof, meta):
    """{artery: [(pos, kappa, pm, md, id), ...]} in participant order."""
    out = {a: [] for a in ct.ARTERIES}
    groups = dict(tuple(prof.groupby(["id", "artery"], sort=False)))
    for r in meta.itertuples(index=False):
        g = groups.get((r.id, r.artery))
        if g is not None:
            out[r.artery].append((g["pos"].to_numpy(float), g["kappa"].to_numpy(float), r.pm, r.md, r.id))
    return out


# ---------------------------------------------------------------- report and figure

def label(unit, align, sd, artery):
    name = f"whole {ct.ARTERY_LABEL[artery]}" if unit == "artery" else f"{PART_NAMES[unit]} {ct.ARTERY_LABEL[artery]}"
    return name, (align if unit == "artery" else "segment ends"), ("none" if sd == 0 else f"{sd:g} mm")


def report(results, boot):
    from cgps_stats import count
    L = ["# FPCA options for the curvature profiles (fpca_options.py)\n",
         (f"Analysed cohort of the text; no outcome used. Grid of {cc.GRID_N}, each curve minus its own mean. "
          f"Stability over {boot} bootstrap samples: median largest |cos| per component (K stable: components with "
          f"median >= {STABLE} before the first below). Roughness: mean sum of squared second differences of the "
          "unit-length eigenfunctions 1-3 (higher = more wiggly).\n"),
         ("How to choose: smoothing always raises the FVE (it removes variation no component can hold), so the FVE "
          "alone favours the most smoothing. Prefer the simplest set-up whose first components are stable and broad "
          "(low roughness), and smooth only as much as that needs.\n")]
    for a in ct.ARTERIES:
        res, tau = results[a]
        L += [f"## {ct.ARTERY_LABEL[a]}\n", f"Landmark t of the two boundaries: {tau[0]:.2f} and {tau[1]:.2f}.\n",
              "| curves | alignment | smoothing | n | left out | FVE 1, 2, 3 (%) | sum (%) | K80 | median abs(cos) 1-5 "
              "| K stable | roughness |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        for (unit, align, sd), m in res.items():
            name, al, sm = label(unit, align, sd, a)
            if "fve" not in m:
                L.append(f"| {name} | {al} | {sm} | {count(m['n'])} | {count(m['left'])} | too few curves | | | | | |")
                continue
            L.append(f"| {name} | {al} | {sm} | {count(m['n'])} | {count(m['left'])} | "
                     + ", ".join(f"{100 * f:.1f}" for f in m["fve"]) + f" | {100 * m['fve'].sum():.1f} | {m['k80']} | "
                     + ", ".join(f"{c:.2f}" for c in m["cos"]) + f" | {m['k_stable']} | {m['rough']:.3f} |")
        L.append("")
    return "\n".join(L)


def pooling_report(pools, boot):
    from cgps_stats import count
    L = ["## Pooling check: one FPCA for all nine segments?\n",
         ("Deviations from each segment's mean shape (the shape a segment has by design removed). Captured: variance "
          "the pooled first 3 components hold in the segment, as a % of what its own first 3 hold. Span: length of "
          "each own component inside the span of the pooled first 3 (1 = fully described by them). Pooled stability: "
          f"{boot} bootstrap samples of participants. Segments with fewer than {2 * cc.GRID_N} curves are not used.\n"),
         ("Reading: captured near 100% and span near 1 in every segment supports one pooled FPCA (K slopes in the "
          "curvature model); high only against the artery's own pooled FPCA supports pooling per artery (3 K slopes); "
          "low against both means the shapes are segment-specific.\n")]
    for sd, P in pools.items():
        L += [f"### Smoothing: {'none' if sd == 0 else f'{sd:g} mm'}\n",
              "| pooled over | segments | FVE 1, 2, 3 (%) | median abs(cos) 1-5 | K stable |", "|---|---|---|---|---|"]
        for name, m in P["pooled"].items():
            L.append(f"| {'all nine segments' if name == 'all' else ct.ARTERY_LABEL[name]} | {m['segments']} | "
                     + ", ".join(f"{100 * f:.1f}" for f in m["fve"]) + " | "
                     + ", ".join(f"{c:.2f}" for c in m["cos"]) + f" | {m['k_stable']} |")
        L += ["", "| segment | curves | own FVE 1, 2, 3 (%) | captured, all (%) | span 1, 2, 3, all | "
                  "captured, artery (%) | span 1, 2, 3, artery |", "|---|---|---|---|---|---|---|"]
        for a, part in SEGMENTS:
            m = P["segments"][(a, part)]
            name = f"{PART_NAMES[part]} {ct.ARTERY_LABEL[a]}"
            if "V" not in m:
                L.append(f"| {name} | {count(m['n'])} | too few curves | | | | |")
                continue
            L.append(f"| {name} | {count(m['n'])} | " + ", ".join(f"{100 * f:.1f}" for f in m["fve"])
                     + f" | {m['captured all']:.0f} | " + ", ".join(f"{v:.2f}" for v in m["span all"])
                     + f" | {m[f'captured {a}']:.0f} | " + ", ".join(f"{v:.2f}" for v in m[f"span {a}"]) + " |")
        L.append("")
    return "\n".join(L)


def pooling_plot(P, folder, sd):
    """Rows = arteries, columns = components: the own components of the three segments (proximal yellow, mid pink,
    distal purple; sign turned to agree with the pooled one) over the pooled one (black) and the artery-pooled one
    (grey dashed)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    cc.setup_mpl()
    t = np.linspace(0, 1, cc.GRID_N)
    fig, axes = plt.subplots(len(ct.ARTERIES), cc.K, figsize=(6.3, 6.0), sharex=True, sharey=True)
    for r, a in enumerate(ct.ARTERIES):
        for k in range(cc.K):
            ax = axes[r, k]
            ax.axhline(0, color=MUTED, lw=0.5)
            ref = P["pooled"]["all"]["V"][k] if "all" in P["pooled"] else None
            for part in range(3):
                m = P["segments"][(a, part)]
                if "V" in m:
                    v = m["V"][k] * (np.sign(m["V"][k] @ ref) or 1.0 if ref is not None else 1.0)
                    ax.plot(t, v, color=cc.darken(SERIES[part], 0.1), lw=1.0)
            if a in P["pooled"]:
                v = P["pooled"][a]["V"][k]
                ax.plot(t, v * (np.sign(v @ ref) or 1.0 if ref is not None else 1.0), color=INK2, lw=1.0,
                        ls=(0, (3, 2)))
            if ref is not None:
                ax.plot(t, ref, color=INK, lw=1.4)
            cc.style(ax)
            if r == 0:
                ax.annotate(f"Component {k + 1}", xy=(0, 1), xycoords="axes fraction", xytext=(0, 4),
                            textcoords="offset points", ha="left", va="bottom", fontsize=9, color=INK)
            if r == len(ct.ARTERIES) - 1:
                ax.set_xlabel("Position along the segment, $t$", fontsize=8.5, color=INK2)
        axes[r, 0].set_ylabel(ct.ARTERY_LABEL[a], fontsize=9, color=INK2)
    h = [Line2D([], [], color=cc.darken(SERIES[i], 0.1), lw=1.0) for i in range(3)] + \
        [Line2D([], [], color=INK, lw=1.4), Line2D([], [], color=INK2, lw=1.0, ls=(0, (3, 2)))]
    fig.legend(h, ["proximal", "mid", "distal", "pooled, all nine", "pooled, this artery"], loc="lower center",
               ncol=5, fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    files = cc.save(fig, folder, "fpca_pooling")
    plt.close(fig)
    return files


def plot(results, folder):
    """Per artery two figures, columns = components 1-3, the eigenfunctions with FVE and |cos|: fpca_options_<artery>
    (rows = the whole-artery set-ups) and fpca_segments_<artery> (rows = each segment's own FPCA, ends aligned, at
    every smoothing level; added 2026-12-04, user: the segment FVE were only in the md)."""
    import matplotlib.pyplot as plt
    cc.setup_mpl()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    files = []
    t = np.linspace(0, 1, cc.GRID_N)
    for a in ct.ARTERIES:
        res, tau = results[a]
        whole = [k for k in res if k[0] == "artery"]
        parts = sorted((k for k in res if k[0] != "artery"), key=lambda k: (k[0], k[2]))
        for setups, stem, xname in ((whole, "fpca_options", ct.ARTERY_LABEL[a]), (parts, "fpca_segments", "segment")):
            fig, axes = plt.subplots(len(setups), cc.K, figsize=(6.3, 1.05 * len(setups) + 0.5), sharex=True,
                                     sharey=True, squeeze=False)
            for r, key in enumerate(setups):
                m = res[key]
                name, al, sm = label(*key, a)
                row = f"{al}\nsmoothing: {sm}" if key[0] == "artery" else f"{name}\nsmoothing: {sm}"
                axes[r, 0].annotate(row, xy=(0, 0.5), xycoords="axes fraction", xytext=(-36, 0),
                                    textcoords="offset points", ha="right", va="center", fontsize=7.5, color=INK2)
                for k in range(cc.K):
                    ax = axes[r, k]
                    ax.axhline(0, color=MUTED, lw=0.5)
                    if key[1] == "landmark":
                        for tb in tau:
                            ax.axvline(tb, color=MUTED, lw=0.5, ls=(0, (3, 2)))
                    if "V" in m:
                        ax.plot(t, m["V"][k], color=cc.darken(SERIES[k], 0.15), lw=1.1)
                        ax.text(0.98, 0.95, f"FVE {100 * m['fve'][k]:.0f}%, $|\\cos|$ {m['cos'][k]:.2f}",
                                transform=ax.transAxes, ha="right", va="top", fontsize=6.5, color=INK2)
                    elif k == 0:
                        ax.text(0.02, 0.95, "too few curves", transform=ax.transAxes, ha="left", va="top",
                                fontsize=6.5, color=INK2)
                    cc.style(ax)
                    if r == 0:
                        ax.annotate(f"Component {k + 1}", xy=(0, 1), xycoords="axes fraction", xytext=(0, 4),
                                    textcoords="offset points", ha="left", va="bottom", fontsize=9, color=INK)
            for ax in axes[-1]:
                ax.set_xlabel(f"Position along the {xname}, $t$", fontsize=8, color=INK2)
            fig.tight_layout(w_pad=0.6, h_pad=0.4)
            fig.subplots_adjust(left=0.22)
            files += cc.save(fig, folder, f"{stem}_{ct.ARTERY_LABEL[a]}")
            plt.close(fig)
    return files


# ---------------------------------------------------------------- checks

def synthetic(seed=0, n=300, noise=0.015):
    """Profiles whose one shared feature is a bump of random height at the mid/distal boundary, which sits at a
    different fraction of the artery in each participant, plus point noise; 0.5 mm steps."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        end = rng.uniform(80, 140)
        pos = np.arange(5.0, end - 5.0, 0.5)
        pm, md = end * rng.uniform(0.2, 0.35), end * rng.uniform(0.5, 0.75)
        kappa = 0.06 + rng.normal(0, 0.04) * np.exp(-0.5 * ((pos - md) / 6.0) ** 2) + rng.normal(0, noise, len(pos))
        out.append((pos, kappa, pm, md))
    return out


def check():
    import tempfile
    pos = np.arange(0, 50, 0.5)
    assert np.allclose(smooth(pos, np.full(len(pos), 0.07), 2.0), 0.07), "a constant stays"
    noisy = 0.06 + np.random.default_rng(1).normal(0, 0.02, len(pos))
    assert smooth(pos, noisy, 2.0).std() < noisy.std() / 2, "noise reduced"
    assert np.array_equal(smooth(pos, noisy, 0.0), noisy), "SD 0: unchanged"
    g = to_grid(pos, np.radians(pos), (0, 20, 30, 49.5), (0, 0.5, 0.75, 1))
    tt = np.linspace(0, 1, cc.GRID_N)
    assert np.allclose(g, np.interp(tt, (0, 0.5, 0.75, 1), (0, 20, 30, 49.5))), "piecewise-linear landmark map"

    P = synthetic()
    tau = landmark_tau(P)
    Xu, _ = curves(P, "artery", "uniform", 0.0)
    Xl, _ = curves(P, "artery", "landmark", 0.0, tau)
    Xs, _ = curves(P, "artery", "landmark", 2.0, tau)
    fu, fl, fs = spectrum(Xu)[0], spectrum(Xl)[0], spectrum(Xs)[0]
    assert fl > fu + 0.05, (fu, fl)  # the bump is tied to the boundary: alignment gathers it into one component
    assert fs > fl, (fl, fs)  # smoothing removes point noise
    Xm, left = curves(P, 1, "ends", 0.0)
    assert len(Xm) + left == len(P) and Xm.shape[1] == cc.GRID_N
    med, ks = stability(Xs, 40)
    assert med[0] > STABLE and ks >= 1, med
    flat = np.tile(np.linspace(0, 1, cc.GRID_N), (2, 1))
    assert roughness(flat) < 1e-12 and roughness(np.sin(20 * flat)) > roughness(np.sin(2 * flat))

    rng = np.random.default_rng(7)  # same deviation modes in every segment, different mean shapes; then one odd artery
    tt = np.linspace(0, 1, cc.GRID_N)
    f1, f2 = np.sin(np.pi * tt) - np.sin(np.pi * tt).mean(), tt - 0.5
    f2 = f2 - (f2 @ f1) / (f1 @ f1) * f1
    odd = np.cos(4 * np.pi * tt) - np.cos(4 * np.pi * tt).mean()
    f1, f2, odd = (v / np.linalg.norm(v) for v in (f1, f2, odd))  # unit shapes: the amplitudes set the variances
    grids = {}
    for i, (a, part) in enumerate(SEGMENTS):
        n = 300
        shape = np.cos((i + 1) * tt)  # mean shape by design, different per segment
        mode, amp = (odd, 0.6) if a == "RCA" else (f1, 1.0)  # the odd RCA mode too weak to enter the pooled top 2
        X = shape + rng.normal(0, amp, (n, 1)) * mode + rng.normal(0, 0.5, (n, 1)) * f2 + rng.normal(0, 0.05, (n, cc.GRID_N))
        grids[(a, part)] = (X, np.array([f"p{j}" for j in range(n)], dtype=object))
    pr = pooling(grids, 10, k=2)
    lad, rca = pr["segments"][("LAD", 0)], pr["segments"][("RCA", 0)]
    assert lad["captured LAD"] > 98 and rca["captured RCA"] > 98, (lad["captured LAD"], rca["captured RCA"])
    assert rca["captured all"] < lad["captured all"], "the odd artery is described worse by the pooled FPCA"
    assert all(abs(np.linalg.norm(v) - 1) < 1e-9 for v in pr["pooled"]["all"]["V"]), "unit eigenvectors"
    assert pr["pooled"]["LAD"]["cos"][0] > STABLE
    same = {s: (grids[s][0][:, :], grids[s][1]) for s in SEGMENTS if s[0] != "RCA"}
    D = deviations(same[("LAD", 1)][0])
    assert np.allclose(D.mean(axis=0), 0) and np.allclose(D.mean(axis=1), 0), "mean shape and own level removed"

    results = {a: evaluate(synthetic(seed=i), 20) for i, a in enumerate(ct.ARTERIES)}
    P = {a: synthetic(seed=i, n=150) for i, a in enumerate(ct.ARTERIES)}
    pools = {sd: pooling(seg_grids(P, sd), 5) for sd in (0.0, 2.0)}
    ptext = pooling_report(pools, 5)
    assert "| pooled over |" in ptext and "| proximal LAD |" in ptext, ptext[:400]
    text = report(results, 20)
    for sec in ("## LAD", "## LCx", "## RCA", "| whole LAD | landmark | 2 mm |", "| mid RCA | segment ends | none |"):
        assert sec in text, sec
    with tempfile.TemporaryDirectory() as tmp:
        files = plot(results, tmp) + pooling_plot(pools[2.0], tmp, 2.0)
        assert len(files) == 14 and all(f.stat().st_size > 0 for f in files)
    print(f"fpca_options: all checks passed (synthetic FVE 1: uniform {fu:.2f}, landmark {fl:.2f}, "
          f"landmark + 2 mm {fs:.2f})")


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="run the synthetic checks")
    ap.add_argument("--limit", type=int, default=None, help="only the first N participants")
    ap.add_argument("--boot", type=int, default=200, help="bootstrap samples for the stability (Methods 05: 200)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "fpca_options.md"))
    ap.add_argument("--rows", default=None, help="folder for the raw profiles and the figures")
    ap.add_argument("--ct-rows", default=None, help="folder of the saved cohort_tables feature rows")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="parallel participants (1: no pool)")
    ap.add_argument("--from-rows", action="store_true", help="reuse the raw profiles of an earlier run")
    ap.add_argument("--pool-smooth", type=float, default=0.0, choices=SMOOTH, help="smoothing of the pooling figure")
    args = ap.parse_args()
    if args.check:
        check()
        return
    from cgps_stats import OUT_DIR

    rows = Path(args.rows or Path(OUT_DIR) / "fpca_options")
    if args.from_rows:
        prof = pd.read_csv(rows / "profiles.csv", dtype={"id": str})
        meta = pd.read_csv(rows / "boundaries.csv", dtype={"id": str})
    else:
        R = cc.analysed(Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables"))
        prof, meta = collect(sorted(R.index, key=int)[:args.limit], args.workers)
        rows.mkdir(parents=True, exist_ok=True)
        prof.to_csv(rows / "profiles.csv", index=False)
        meta.to_csv(rows / "boundaries.csv", index=False)
    P = by_artery(prof, meta)
    results = {a: evaluate(P[a], args.boot) for a in ct.ARTERIES}
    pools = {sd: pooling(seg_grids(P, sd), args.boot) for sd in SMOOTH}
    text = report(results, args.boot) + "\n" + pooling_report(pools, args.boot)
    Path(args.out).write_text(text, encoding="utf-8")
    files = plot(results, rows) + pooling_plot(pools[args.pool_smooth], rows, args.pool_smooth)
    print(text)
    print(f"written to {args.out}; raw profiles and figures in {rows} ({', '.join(f.name for f in files)})")


if __name__ == "__main__":
    main()
