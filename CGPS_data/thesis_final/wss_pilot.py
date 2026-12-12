"""Wall shear stress pilot: steady CFD on the CoronaryExplorer lumen of the left main bifurcation region.

    python CGPS_data/thesis_final/wss_pilot.py [--n 20] [--seed 0] [--ids 12,34] [--dx 0.1] [--u-lat 0.05]
                                               [--steps 80000] [--conv 3] [--device auto|cpu|gpu]
                                               [--ct-rows DIR] [--rows DIR] [--save-wall] [--out MD]
    python CGPS_data/thesis_final/wss_pilot.py --check   # synthetic tubes on the CPU, needs no data

Written 2026-12-08 (user: "I have gpu" for the CFD wall shear stress of the earlier answer; "yes write the pilot
pipeline"). Exploratory, not prespecified, added after the corrected outcome arrived; not part of the thesis models.
The pilot answers whether a cohort run is worth it: how many lumens go through without manual fixes, the run time per
participant, mesh convergence, and how strongly the wall shear stress (WSS) goes with the curvature and the
bifurcation features already in the models. No outcome is read.

Participants: --n (default 20) drawn with --seed from the saved feature rows of s04 cohort (--ct-rows,
cohort_features.csv) with an LM bifurcation angle and a pLAD curvature, or the ids given by --ids.

Domain (per participant, BL): the left main from the left ostium to the bifurcation point O (helpers.left_main) and the
LAD and LCx from O (helpers.split) to BUFFER (5 mm) beyond the end of their proximal segment (or 1 mm before the
artery's end). The lumen is the CoronaryExplorer lumen surface (helpers.tracer_lumen, triangle mesh, LPS mm).
  voxels    a grid of spacing --dx mm; a voxel is fluid when it lies inside the lumen surface (ray parity along x, y
            and z, majority of the three, so one hole or one grazing ray does not flip it) and within a tube around the
            three centerlines (radius 1.6 x the largest lumen radius within 3 mm along the centerline + 0.5 mm; the
            lumen radius of a centerline point is its distance to the nearest surface vertex). Side branches are cut
            where they leave the tube and become wall. The inlet and the two outlets are planes perpendicular to the
            centerline (tangent over the last 1 mm).
  extensions  a straight cylinder of EXT (3) diameters beyond each plane, radius the median lumen radius over the
            last 1.5 mm, so the inflow develops before the lumen and the outlets do not reflect into it. Only the
            connected fluid that holds the inlet is kept; a participant whose outlets are not connected to it fails.
  flow      steady, Newtonian (MU 0.0035 Pa s, RHO 1060 kg/m^3), rigid wall. Inflow by Murray scaling: Q = pi TAU_REF
            d^3 / (32 MU), the flow that gives a Poiseuille WSS of TAU_REF (1.5 Pa) in a straight tube of the inlet
            diameter d (= 2 x the extension radius). LCx outlet: the Murray share Q d_LCx^3 / (d_LAD^3 + d_LCx^3);
            LAD outlet: constant pressure. Velocity boundaries with a parabolic profile, ramped in over RAMP steps.
            Under this scaling the Poiseuille WSS is TAU_REF in every vessel, so what varies is the effect of
            curvature, the bifurcation and changes in diameter. TAU_REF, MU, RHO and LOW are choices for the pilot, to
            be checked against the literature before any thesis text.
  solver    lattice Boltzmann, D3Q19, regularized BGK collision (the non-equilibrium part projected on its
            second-order moments, stable at relaxation times near 0.5; a two-relaxation-time collision diverged at
            tau 0.52 in the checks). At the lumen wall interpolated bounce-back (Bouzidi, linear; the wall crossing on
            each link found by bisection on the lumen surface), so the wall sits where the surface is and not on the
            voxel staircase (halfway bounce-back gave a WSS that depended on how the wall lies in the grid: -20% on a
            tilted tube against -8% on a straight one); halfway bounce-back on the extensions and where the tube cuts a
            side branch; equilibrium populations at the open boundaries; only fluid voxels are stored (indirect
            addressing). Lattice velocity --u-lat at the inlet mean; the relaxation time follows from it, --dx and the
            viscosity. Converged when the largest change of the velocity over CHECK_EVERY steps is below TOL of the
            largest velocity, or after --steps. On the GPU with CuPy (--device auto uses it when installed,
            `pip install cupy-cuda12x` for CUDA 12), otherwise NumPy on the CPU.
  WSS       the viscous stress from the non-equilibrium populations, sigma = -(1 - 1 / (2 tau)) sum_q f_neq c_q c_q,
            at the wall voxels (a wall link) and the voxels within 2.5 dx of them; at each wall voxel the traction along
            the wall (stress times the wall normal of the nearest surface triangle, normal part removed) of those voxels
            is fitted as a straight line in their distance to the wall and taken at the wall (the stress at a voxel
            centre lies about dx / 2 inside the wall, -6% in a 1 mm tube at 16 voxels across), then averaged over the
            wall voxels within SMOOTH (0.3 mm), in Pa. Summarised per region along the centerline (nearest centerline point):
            the LM, the pLAD and the pLCx (O to the end of the proximal segment): mean, median, 10th percentile and the
            share of wall voxels below LOW x TAU_REF (low WSS).
Mesh convergence: the first --conv participants that ran are run again with dx / 1.5; the report gives the
largest change in the pLAD mean WSS (%) and low-WSS share (percentage points).
Association with the features in the models: Spearman correlation over the participants that ran, of the pLAD mean WSS
and low-WSS share with the pLAD curvature, the LM bifurcation angle and |a|, and of the pLCx mean WSS with the pLCx
curvature (descriptive; 20 participants).

Writes wss_pilot.md in results/: aggregates only, counts 1-4 shown as <5, no participant values. The per-participant
rows (wss_pilot_cases.csv) and, with --save-wall, the wall voxels with their WSS (wall_<id>.npz) stay in --rows on
the server.
"""


import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

import helpers
from helpers import MIN_CELL, count


MU = 0.0035  # Pa s, blood (Newtonian)


RHO = 1060.0  # kg/m^3


TAU_REF = 1.5  # Pa: Poiseuille WSS of the Murray inflow, sets the flow scale


LOW = 0.5  # low WSS: below LOW * TAU_REF


BUFFER = 5.0  # mm of LAD and LCx kept beyond the end of the proximal segment


EXT = 3.0  # extension length in diameters


RAMP = 2000  # steps over which the inflow is ramped in


CHECK_EVERY = 1000  # steps between convergence checks


SMOOTH = 0.3  # mm: WSS averaged over the wall voxels within this distance (damps the voxel staircase)


TOL = 1e-4  # converged: largest velocity change over CHECK_EVERY steps below TOL x the largest velocity


# D3Q19 lattice: velocities, weights, opposite directions
C = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1],
              [1, 1, 0], [-1, -1, 0], [1, -1, 0], [-1, 1, 0], [1, 0, 1], [-1, 0, -1], [1, 0, -1], [-1, 0, 1],
              [0, 1, 1], [0, -1, -1], [0, 1, -1], [0, -1, 1]])


W = np.array([1 / 3] + [1 / 18] * 6 + [1 / 36] * 12)


OPP = np.array([int(np.flatnonzero((C == -c).all(axis=1))[0]) for c in C])


CC = np.einsum("qa,qb->qab", C, C).reshape(19, 9).astype(float)  # c_a c_b, flattened


H2 = (CC - np.eye(3).reshape(1, 9) / 3) * 4.5 * W[:, None]  # w_q 9/2 (c_a c_b - delta_ab / 3)


JITTER = np.array([0.1371, 0.2713, 0.4191])  # grid offset in cells, so no voxel centre lies on a mesh edge


# ---------------------------------------------------------------- lumen surface (pure numpy, tested by --check)

def arc(P):
    return np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]


def resample(P, step):
    """(points, arc length) of the polyline P at spacing step or less."""
    s = arc(P)
    t = np.linspace(0, s[-1], max(int(np.ceil(s[-1] / step)), 1) + 1)
    return np.column_stack([np.interp(t, s, P[:, j]) for j in range(3)]), t


def parity(V, F, Q, axis, bin_size, chunk=100_000):
    """Number of surface crossings along +axis from each query point Q (n, 3), modulo 2 (1 inside a closed surface)."""
    a, b = [j for j in range(3) if j != axis]
    T = V[F]                                          # (m, 3, 3)
    lo, hi = T[:, :, [a, b]].min(axis=1), T[:, :, [a, b]].max(axis=1)
    o = lo.min(axis=0)
    i0, i1 = np.floor((lo - o) / bin_size).astype(int), np.floor((hi - o) / bin_size).astype(int)
    nb = i1.max(axis=0) + 2
    span = (i1 - i0 + 1)
    k = span[:, 0] * span[:, 1]
    tri = np.repeat(np.arange(len(F)), k)
    r = np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k)
    bi = i0[tri, 0] + r // span[tri, 1]
    bj = i0[tri, 1] + r % span[tri, 1]
    pb = bi * nb[1] + bj
    order = np.argsort(pb, kind="stable")
    pb, tri = pb[order], tri[order]
    out = np.zeros(len(Q), np.int8)
    for c0 in range(0, len(Q), chunk):
        q = Q[c0:c0 + chunk]
        qi = np.floor((q[:, [a, b]] - o) / bin_size).astype(int)
        ok = (qi >= 0).all(axis=1) & (qi[:, 0] < nb[0]) & (qi[:, 1] < nb[1])
        qb = np.where(ok, qi[:, 0] * nb[1] + qi[:, 1], -1)
        st, en = np.searchsorted(pb, qb, "left"), np.searchsorted(pb, qb, "right")
        n = np.where(ok, en - st, 0)
        rep = np.repeat(np.arange(len(q)), n)
        t = tri[np.repeat(st, n) + np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)]
        p2 = q[rep][:, [a, b]]
        A, B, Cc = T[t, 0], T[t, 1], T[t, 2]
        cross = lambda u, v: u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]  # noqa: E731
        d1 = cross(B[:, [a, b]] - A[:, [a, b]], p2 - A[:, [a, b]])
        d2 = cross(Cc[:, [a, b]] - B[:, [a, b]], p2 - B[:, [a, b]])
        d3 = cross(A[:, [a, b]] - Cc[:, [a, b]], p2 - Cc[:, [a, b]])
        area = cross(B[:, [a, b]] - A[:, [a, b]], Cc[:, [a, b]] - A[:, [a, b]])
        inside = (((d1 > 0) & (d2 > 0) & (d3 > 0)) | ((d1 < 0) & (d2 < 0) & (d3 < 0))) & (np.abs(area) > 1e-14)
        safe = np.where(inside, area, 1.0)
        z = (d2 * A[:, axis] + d3 * B[:, axis] + d1 * Cc[:, axis]) / safe
        hit = inside & (z > q[rep, axis])
        out[c0:c0 + chunk] = np.bincount(rep[hit], minlength=len(q)) % 2
    return out


class Mesh:
    """Inside test, wall normal and lumen radius of a triangle mesh (V, F), cropped to the box lo..hi."""

    def __init__(self, V, F, lo=None, hi=None):
        if lo is not None:
            keep = ((V[F] >= lo) & (V[F] <= hi)).all(axis=2).any(axis=1)
            F = F[keep]
        self.V, self.F = V, F
        T = V[F]
        n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
        self.n = n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-14)
        self.cent = cKDTree(T.mean(axis=1))
        self.vert = cKDTree(V[np.unique(F)])
        self.bin = max(float(np.median(np.linalg.norm(T[:, 1] - T[:, 0], axis=1))), 1e-3)

    def inside(self, Q):
        votes = sum(parity(self.V, self.F, Q, ax, self.bin).astype(int) for ax in range(3))
        return votes >= 2

    def normal(self, Q):
        return self.n[self.cent.query(Q)[1]]

    def distance(self, Q):
        """Distance to the wall: to the plane of the nearest triangle."""
        i = self.cent.query(Q)[1]
        return np.abs(((Q - self.cent.data[i]) * self.n[i]).sum(1))

    def radius(self, P):
        return self.vert.query(P)[0]


class Capsules:
    """The union of capsules (a, b, r): the analytic lumen of the checks."""

    def __init__(self, caps):
        self.caps = [(np.asarray(a, float), np.asarray(b, float), float(r)) for a, b, r in caps]

    def _near(self, Q):
        best = np.full(len(Q), np.inf)
        foot, rad = np.zeros_like(Q), np.zeros(len(Q))
        for a, b, r in self.caps:
            t = np.clip((Q - a) @ (b - a) / ((b - a) @ (b - a)), 0, 1)
            p = a + t[:, None] * (b - a)
            d = np.linalg.norm(Q - p, axis=1) - r
            m = d < best
            best[m], foot[m], rad[m] = d[m], p[m], r
        return best, foot, rad

    def inside(self, Q):
        return self._near(Q)[0] < 0

    def distance(self, Q):
        return np.abs(self._near(Q)[0])

    def normal(self, Q):
        _, p, _ = self._near(Q)
        v = Q - p
        return v / np.maximum(np.linalg.norm(v, axis=1, keepdims=True), 1e-14)

    def radius(self, P):
        return self._near(P)[2]


# ---------------------------------------------------------------- geometry (pure numpy, tested by --check)

def end_frame(P, s, at, toward):
    """(point, unit tangent) of the polyline (P, s) at arc length `at`, tangent over the 1 mm before (toward=+1, the
    far end) or after (toward=-1, the start) it, pointing out of the domain."""
    p = np.array([np.interp(at, s, P[:, j]) for j in range(3)])
    q = np.array([np.interp(at - toward * 1.0, s, P[:, j]) for j in range(3)])
    t = p - q
    return p, t / np.linalg.norm(t)


def build(lumen, lm, daughters, dx, ext=EXT):
    """Fluid voxels, their links and the open boundaries of one domain. lumen: a Mesh or Capsules. lm: points from the
    inlet to O. daughters: {name: (points from O, cut L in mm, 'pressure' or 'flow')}. Returns a dict (see keys)."""
    step = dx / 2
    names = ["LM", *daughters]
    pts, br, ss = [], [], []
    for k, P in enumerate([lm] + [d[0] for d in daughters.values()]):
        Q, s = resample(np.asarray(P, float), step)
        if k:
            m = s <= daughters[names[k]][1] + 10.0
            Q, s = Q[m], s[m]
        pts.append(Q), br.append(np.full(len(Q), k)), ss.append(s)
    r_cl = [lumen.radius(Q) for Q in pts]
    win = max(int(round(3.0 / step)) * 2 + 1, 1)
    r_tube = np.concatenate([1.6 * maximum_filter1d(r, win, mode="nearest") + 0.5 for r in r_cl])
    P_all, B_all, S_all = np.concatenate(pts), np.concatenate(br), np.concatenate(ss)
    tree = cKDTree(P_all)

    # open ends: (point, outward tangent, radius, kind, branch)
    ends = []
    p, t = end_frame(pts[0], ss[0], 0.0, -1)
    ends.append(dict(p=p, t=t, R=float(np.median(r_cl[0][ss[0] <= 1.5])), kind="inlet", branch=0, name="LM"))
    for k, (nm, (_, L, kind)) in enumerate(daughters.items(), 1):
        p, t = end_frame(pts[k], ss[k], L, +1)
        m = (ss[k] >= L - 1.5) & (ss[k] <= L)
        ends.append(dict(p=p, t=t, R=float(np.median(r_cl[k][m])), kind=kind, branch=k, name=nm, L=L))

    # candidate voxels: fine voxels in the coarse (about 1 mm) cells near the centerlines
    lo = P_all.min(axis=0) - r_tube.max() - 1.0
    for e in ends:
        tip = e["p"] + e["t"] * (ext * 2 * e["R"] + 3 * dx)
        lo = np.minimum(lo, np.minimum(e["p"], tip) - e["R"] - 2 * dx)
    origin = (np.floor(lo / dx) - 2) * dx + JITTER * dx
    m = max(1, int(round(1.0 / dx)))
    hi = P_all.max(axis=0) + r_tube.max() + 1.0
    nc = np.ceil((hi - origin) / (m * dx)).astype(int) + 1
    cc = np.stack(np.meshgrid(*[np.arange(n) for n in nc], indexing="ij"), -1).reshape(-1, 3)
    centres = origin + (cc + 0.5) * m * dx - 0.5 * dx
    d, near = tree.query(centres, distance_upper_bound=r_tube.max() + np.sqrt(3) * m * dx)
    ok = np.isfinite(d)
    ok[ok] = d[ok] < r_tube[near[ok]] + np.sqrt(3) * m * dx
    cells = cc[ok]
    off = np.stack(np.meshgrid(*[np.arange(m)] * 3, indexing="ij"), -1).reshape(-1, 3)
    ijk = (cells[:, None, :] * m + off[None]).reshape(-1, 3)
    X = origin + ijk * dx
    d, near = tree.query(X)
    keep = d < r_tube[near]
    ijk, X, near = ijk[keep], X[keep], near[keep]
    b, s = B_all[near], S_all[near]
    keep = np.ones(len(X), bool)
    for e in ends:  # planar cuts at the inlet and the outlets
        if e["kind"] == "inlet":
            zone = (b == 0) & (s <= 2.0)
        else:
            keep &= ~((b == e["branch"]) & (s > e["L"] + 2.0))
            zone = (b == e["branch"]) & (s >= e["L"] - 2.0)
        keep &= ~(zone & ((X - e["p"]) @ e["t"] > 0))
    ijk, X, b, s = ijk[keep], X[keep], b[keep], s[keep]
    ins = lumen.inside(X)
    ijk, b, s = ijk[ins], b[ins], s[ins]
    region = np.full(len(ijk), -1)

    # extensions and their ghost layers
    ghost_ijk, ghost_end, ghost_shape = [], [], []
    ext_a = np.full(len(ijk), np.nan)
    parts_ijk, parts_reg, parts_a = [ijk], [region], [ext_a]
    for k, e in enumerate(ends):
        Lx = ext * 2 * e["R"]
        a_end = e["p"] + e["t"] * (Lx + 2 * dx)
        lo_e = np.floor((np.minimum(e["p"], a_end) - e["R"] - dx - origin) / dx).astype(int)
        hi_e = np.ceil((np.maximum(e["p"], a_end) + e["R"] + dx - origin) / dx).astype(int)
        g = np.stack(np.meshgrid(*[np.arange(l, h + 1) for l, h in zip(lo_e, hi_e)], indexing="ij"), -1).reshape(-1, 3)
        Y = origin + g * dx - e["p"]
        a = Y @ e["t"]
        rho = np.linalg.norm(Y - a[:, None] * e["t"], axis=1)
        disc = rho <= e["R"]
        fl = disc & (a > 0) & (a <= Lx)
        gh = disc & (a > Lx) & (a <= Lx + 2 * dx)
        parts_ijk.append(g[fl]), parts_reg.append(np.full(fl.sum(), k)), parts_a.append(a[fl])
        ghost_ijk.append(g[gh]), ghost_end.append(np.full(gh.sum(), k))
        ghost_shape.append(np.clip(1 - (rho[gh] / e["R"]) ** 2, 0, None))
        e["Lext"] = Lx
    ijk = np.concatenate(parts_ijk)
    region, ext_a = np.concatenate(parts_reg), np.concatenate(parts_a)
    b = np.r_[b, np.full(len(ijk) - len(b), -1)]
    s = np.r_[s, np.full(len(ijk) - len(s), np.nan)]
    gi, ge, gs = np.concatenate(ghost_ijk), np.concatenate(ghost_end), np.concatenate(ghost_shape)

    if min(ijk.min(), gi.min()) < 1:
        raise RuntimeError("voxel at the edge of the grid")
    shape = np.maximum(ijk.max(axis=0), gi.max(axis=0)) + 3
    lin = lambda q: (q[:, 0] * shape[1] + q[:, 1]) * shape[2] + q[:, 2]  # noqa: E731
    L_f = lin(ijk)
    L_f, first = np.unique(L_f, return_index=True)  # a voxel in the lumen and an extension stays lumen (first)
    ijk, region, ext_a, b, s = ijk[first], region[first], ext_a[first], b[first], s[first]
    L_g = lin(gi)
    gkeep = ~np.isin(L_g, L_f)
    L_g, ge, gs = L_g[gkeep], ge[gkeep], gs[gkeep]
    L_g, gfirst = np.unique(L_g, return_index=True)
    ge, gs = ge[gfirst], gs[gfirst]
    for k, e in enumerate(ends):  # profile shape summed over one of the two ghost layers
        e["shape_layer"] = float(gs[ge == k].sum()) / 2

    # keep the fluid connected to the inlet extension
    rows, cols = [], []
    for q in range(1, 7):
        nb = np.searchsorted(L_f, lin(ijk + C[q]))
        nb = np.minimum(nb, len(L_f) - 1)
        hit = L_f[nb] == lin(ijk + C[q])
        rows.append(np.flatnonzero(hit)), cols.append(nb[hit])
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    A = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(L_f), len(L_f)))
    _, comp = connected_components(A, directed=False)
    inlet_nodes = np.flatnonzero(region == 0)
    if not len(inlet_nodes):
        raise RuntimeError("no inlet extension")
    keep = comp == np.bincount(comp[inlet_nodes]).argmax()
    for k, e in enumerate(ends):
        if not (keep & (region == k)).any():
            raise RuntimeError(f"{e['name']} outlet not connected to the inlet")
    ijk, region, ext_a, b, s, L_f = ijk[keep], region[keep], ext_a[keep], b[keep], s[keep], L_f[keep]

    # links: for each node and direction the source of the pulled population
    N = len(L_f)
    gather = np.empty((N, 19), np.int64)
    wall = np.zeros(N, bool)
    gn, gq, gg = [], [], []
    wi, wq, wj = [], [], []
    for q in range(19):
        src = lin(ijk - C[q])
        pos = np.minimum(np.searchsorted(L_f, src), N - 1)
        fl = L_f[pos] == src
        gpos = np.minimum(np.searchsorted(L_g, src), max(len(L_g) - 1, 0))
        gh = ~fl & (L_g[gpos] == src) if len(L_g) else np.zeros(N, bool)
        wl = ~fl & ~gh
        gather[:, q] = np.where(fl, pos * 19 + q, np.arange(N) * 19 + OPP[q])
        wall |= wl & (q > 0)
        gn.append(np.flatnonzero(gh)), gq.append(np.full(gh.sum(), q)), gg.append(gpos[gh])
        lw = np.flatnonzero(wl & (region == -1) & (q > 0))  # lumen wall links: interpolated bounce-back
        behind = lin(ijk[lw] + C[q])
        bpos = np.minimum(np.searchsorted(L_f, behind), N - 1)
        wi.append(lw), wq.append(np.full(len(lw), q)), wj.append(np.where(L_f[bpos] == behind, bpos, -1))
    gn, gq, gg = np.concatenate(gn), np.concatenate(gq), np.concatenate(gg)
    x = origin + ijk * dx
    bb = wall_links(lumen, x, np.concatenate(wi), np.concatenate(wq), np.concatenate(wj), dx)
    return dict(N=N, x=x, region=region, ext_a=ext_a, branch=b, s=s, gather=gather.ravel(), wall=wall, bb=bb,
                ghost_node=gn, ghost_q=gq, ghost_end=ge[gg], ghost_shape=gs[gg], ends=ends, dx=dx, names=names)


def wall_links(lumen, x, i, q, j, dx, iters=8):
    """Interpolated bounce-back (Bouzidi, linear) of the lumen wall links: node i pulls direction q from the wall,
    which the link from x_i towards x_i - c_q dx crosses at the fraction d (bisection on the lumen surface, iters
    halvings). Returns (target, source 1, source 2, weight 1, weight 2) as flat indices into the (N, 19) populations:
    d < 1/2: f_q(x_i) = 2d f*_o(x_i) + (1 - 2d) f*_o(x_i + c_q); d >= 1/2: f_q(x_i) = f*_o(x_i) / (2d) +
    (1 - 1 / (2d)) f*_q(x_i), o the opposite of q. Halfway bounce-back (d = 1/2) where the far end is inside the
    lumen (the wall is the tube that cuts a side branch) or the node behind is not fluid."""
    o = OPP[q]
    P0, P1 = x[i], x[i] - C[q] * dx
    lo, hi = np.zeros(len(i)), np.ones(len(i))
    out = ~lumen.inside(P1) if len(i) else np.zeros(0, bool)
    for _ in range(iters):
        mid = (lo + hi) / 2
        ins = lumen.inside(P0 + (P1 - P0) * mid[:, None])
        lo, hi = np.where(ins, mid, lo), np.where(ins, hi, mid)
    d = np.where(out, np.clip((lo + hi) / 2, 1e-3, 1.0), 0.5)
    near = (d < 0.5) & (j >= 0)
    d = np.where((d < 0.5) & (j < 0), 0.5, d)
    s1 = i * 19 + o
    s2 = np.where(near, np.maximum(j, 0) * 19 + o, i * 19 + q)
    a1 = np.where(near, 2 * d, 1 / (2 * d))
    a2 = np.where(near, 1 - 2 * d, 1 - 1 / (2 * d))
    return i * 19 + q, s1, s2, a1, a2


# ---------------------------------------------------------------- solver

def array_module(device):
    if device in ("auto", "gpu"):
        try:
            import cupy
            if cupy.cuda.runtime.getDeviceCount() > 0:
                return cupy, "gpu"
        except Exception:  # noqa: BLE001 - no CuPy or no GPU
            if device == "gpu":
                raise
    return np, "cpu"


def equilibrium(xp, rho, u, Cx, Wx):
    cu = u @ Cx.T
    return Wx * rho[:, None] * (1 + 3 * cu + 4.5 * cu ** 2 - 1.5 * (u * u).sum(1)[:, None])


def solve(geo, tau_ref=TAU_REF, u_lat=0.05, steps=80_000, device="auto", dtype=np.float32, tol=TOL):
    """Steady flow on the domain geo (build). Returns WSS (Pa) at the wall voxels of the lumen, the flow through
    each open end (m^3/s, positive out of the domain) and the run's numbers."""
    xp, dev = array_module(device)
    dx_m = geo["dx"] * 1e-3
    ends = geo["ends"]
    d = {e["name"]: 2 * e["R"] * 1e-3 for e in ends}
    q_in = np.pi * tau_ref * d["LM"] ** 3 / (32 * MU)
    flow_out = [e for e in ends if e["kind"] == "flow"]
    pressure = [e for e in ends if e["kind"] == "pressure"]
    denom = sum(d[e["name"]] ** 3 for e in ends if e["kind"] != "inlet")
    Q = {e["name"]: q_in * d[e["name"]] ** 3 / denom for e in flow_out}
    U = q_in / (np.pi * (d["LM"] / 2) ** 2)
    dt = u_lat * dx_m / U
    nu = MU / RHO * dt / dx_m ** 2
    tau = 3 * nu + 0.5
    if tau < 0.502:
        raise RuntimeError(f"relaxation time {tau:.4f} too close to 0.5: use a smaller --dx or a larger --u-lat")
    om = 1 / tau

    # velocity of each ghost voxel (lattice units), scaled to its end's flow over the two ghost layers
    gu = np.zeros((len(geo["ghost_node"]), 3))
    velocity_end = np.zeros(len(geo["ghost_node"]), bool)
    to_lat = dt / dx_m ** 3  # m^3/s -> lattice flux (cells^2 x lattice velocity)
    for k, e in enumerate(ends):
        if e["kind"] == "pressure":
            continue
        m = geo["ghost_end"] == k
        q = (q_in if e["kind"] == "inlet" else Q[e["name"]]) * to_lat
        direction = -e["t"] if e["kind"] == "inlet" else e["t"]
        shape = geo["ghost_shape"][m]
        amp = q / max(e["shape_layer"], 1e-12)
        gu[m] = amp * shape[:, None] * direction
        velocity_end[m] = True

    N = geo["N"]
    Cx, Wx, CCx, H2x = (xp.asarray(a, dtype) for a in (C, W, CC, H2))
    gather = xp.asarray(geo["gather"])
    gn, gq = xp.asarray(geo["ghost_node"]), xp.asarray(geo["ghost_q"])
    gu_x, vel = xp.asarray(gu, dtype), xp.asarray(velocity_end)
    bt, b1, b2 = (xp.asarray(a) for a in geo["bb"][:3])
    a1, a2 = (xp.asarray(a, dtype) for a in geo["bb"][3:])
    f = xp.tile(Wx, (N, 1))
    u_old = xp.zeros((N, 3), dtype)
    t0, it, change, converged = time.time(), 0, np.inf, False
    for it in range(1, steps + 1):
        rho = f.sum(1)
        u = (f @ Cx) / rho[:, None]
        feq = equilibrium(xp, rho, u, Cx, Wx)
        fpost = feq + (1 - om) * (((f - feq) @ CCx) @ H2x.T)  # regularized: second-order non-equilibrium only
        fpf = fpost.reshape(-1)
        fnf = fpf[gather]
        fnf[bt] = a1 * fpf[b1] + a2 * fpf[b2]
        fn = fnf.reshape(N, 19)
        ramp = 0.5 * (1 - np.cos(np.pi * min(it / RAMP, 1.0)))
        ub = xp.where(vel[:, None], gu_x * ramp, u[gn])
        rb = xp.where(vel, rho[gn], xp.ones_like(rho[gn]))
        cu = (Cx[gq] * ub).sum(1)
        fn[gn, gq] = Wx[gq] * rb * (1 + 3 * cu + 4.5 * cu ** 2 - 1.5 * (ub * ub).sum(1))
        f = fn
        if it % CHECK_EVERY == 0:
            umax = float(xp.abs(u).max())
            change = float(xp.abs(u - u_old).max()) / max(umax, 1e-30)
            u_old = u
            if not np.isfinite(umax):
                raise RuntimeError("diverged")
            if it % (10 * CHECK_EVERY) == 0:
                print(f"    step {it:,} of at most {steps:,}, change {change:.1e} (stops below {tol:.0e}), "
                      f"{time.time() - t0:.0f} s", flush=True)
            if it > RAMP and change < tol:
                converged = True
                break
    seconds = time.time() - t0

    rho = f.sum(1)
    u = (f @ Cx) / rho[:, None]
    feq = equilibrium(xp, rho, u, Cx, Wx)
    to_np = (lambda a: xp.asnumpy(a)) if xp is not np else (lambda a: a)
    ru = to_np(rho[:, None] * u).astype(float)
    flux = {}
    for k, e in enumerate(ends):  # mass flow (rho u, rho = 1 at rest), averaged over the middle half of the extension
        lo, hi = e["Lext"] / 4, 3 * e["Lext"] / 4
        m = (geo["region"] == k) & (geo["ext_a"] >= lo) & (geo["ext_a"] < hi)
        flux[e["name"]] = float((ru[m] @ e["t"]).sum()) * geo["dx"] / (hi - lo) / to_lat
    lum = geo["region"] == -1
    wn = np.flatnonzero(geo["wall"] & lum)
    near = cKDTree(geo["x"][wn]).query(geo["x"], distance_upper_bound=2.5 * geo["dx"])[0] < np.inf
    sn = np.flatnonzero(near & lum)  # the wall voxels and the interior voxels next to them
    fneq = to_np(f[xp.asarray(sn)] - feq[xp.asarray(sn)]).astype(float)
    Pi = np.einsum("nq,qi,qj->nij", fneq, C, C)
    sigma = -(1 - om / 2) * Pi * RHO * (dx_m / dt) ** 2
    return dict(wall_nodes=wn, stress_nodes=sn, sigma=sigma, flux=flux, q_in=q_in, Q=Q, steps=it, converged=converged,
                change=change, seconds=seconds, tau=tau, dt=dt, re=RHO * U * d["LM"] / MU, device=dev,
                nodes=N)


def wss(geo, res, lumen, smooth=SMOOTH, k=24):
    """WSS magnitude (Pa) at the wall voxels of the lumen. For each wall voxel, the tangential traction (stress times
    the wall normal) of the interior voxels within 2.5 dx is fitted by least squares as a straight line in their
    distance to the wall and taken at the wall (distance 0): bounce-back on a slanted staircase corrupts the wall
    voxels' own populations, and the interior voxels lie 1-2 dx from the wall, where the stress is already lower.
    Then averaged over the wall voxels within `smooth` mm."""
    x = geo["x"][res["wall_nodes"]]
    xs = geo["x"][res["stress_nodes"]]
    n = lumen.normal(x)
    dist, idx = cKDTree(xs).query(x, k=k, distance_upper_bound=2.5 * geo["dx"])
    m = np.isfinite(dist)
    idx = np.where(m, idx, 0)
    tr = np.einsum("wkij,wj->wki", res["sigma"][idx], n)
    tr = tr - (tr * n[:, None]).sum(2, keepdims=True) * n[:, None]
    dw = lumen.distance(xs)[idx]
    w = m.astype(float)
    S0, S1, S2 = w.sum(1), (w * dw).sum(1), (w * dw * dw).sum(1)
    T0, T1 = (w[..., None] * tr).sum(1), (w[..., None] * tr * dw[..., None]).sum(1)
    det = S0 * S2 - S1 ** 2
    ok = (S0 >= 3) & (det > 1e-6 * np.maximum(S0, 1) ** 2 * geo["dx"] ** 2)
    slope = np.where(ok[:, None], (S0[:, None] * T1 - S1[:, None] * T0) / np.where(ok, det, 1)[:, None], 0)
    at_wall = (T0 - slope * S1[:, None]) / np.maximum(S0, 1)[:, None]
    mag = np.where(S0 > 0, np.linalg.norm(at_wall, axis=1), np.nan)
    if smooth:
        grp = cKDTree(x).query_ball_point(x, smooth)
        mag = np.array([np.nanmean(mag[i]) if np.isfinite(mag[i]).any() else np.nan for i in grp])
    return mag


def summarise(geo, res, tau_mag, seg_end, tau_ref=TAU_REF):
    """{region: {mean, median, p10, low}} of the WSS over the LM and each daughter from O to seg_end[name]."""
    wn = res["wall_nodes"]
    b, s = geo["branch"][wn], geo["s"][wn]
    out = {}
    for k, nm in enumerate(geo["names"]):
        m = (b == k) if k == 0 else (b == k) & (s <= seg_end[nm])
        v = tau_mag[m]
        out[nm] = dict(n=int(m.sum()), mean=float(v.mean()) if len(v) else np.nan,
                       median=float(np.median(v)) if len(v) else np.nan,
                       p10=float(np.percentile(v, 10)) if len(v) else np.nan,
                       low=float((v < LOW * tau_ref).mean()) if len(v) else np.nan)
    return out


# ---------------------------------------------------------------- one participant (server)

def participant_domain(pid):
    """(lumen Mesh, LM points, daughters, proximal segment ends) of one participant, or raises with the reason."""
    tree, roots = helpers.tracer_tree(pid), helpers.tracer_ostia(pid)
    X, lab, G = helpers.graph(tree)
    if not helpers.left_labelled(lab):
        raise RuntimeError("no LM, LAD or LCx label")
    arts = helpers.split(X, lab, G, roots=roots)
    if "LAD" not in arts or "CX" not in arts:
        raise RuntimeError("LAD or LCx missing")
    lm = helpers.left_main(X, lab, G, roots)
    if len(lm) < 2 or arc(lm)[-1] < 2.0:
        raise RuntimeError("left main under 2 mm")
    f = helpers.tracer_lumen(pid)
    if not f.exists():
        raise RuntimeError("no lumen surface")
    V, F = helpers.surface(f)
    daughters, seg_end = {}, {}
    for nm, kind in (("LAD", "pressure"), ("CX", "flow")):
        pm, _, end, _, Y, s = arts[nm]
        L = min(pm + BUFFER, end - 1.0)
        if L < 5.0:
            raise RuntimeError(f"{nm} under 5 mm")
        daughters[nm], seg_end[nm] = (Y, L, kind), min(pm, L)
    pts = np.concatenate([lm] + [d[0] for d in daughters.values()])
    lumen = Mesh(V, F, pts.min(axis=0) - 25.0, pts.max(axis=0) + 25.0)
    return lumen, lm, daughters, seg_end


def run_case(pid, dx, u_lat, steps, device, save=None):
    t0 = time.time()
    lumen, lm, daughters, seg_end = participant_domain(pid)
    geo = build(lumen, lm, daughters, dx)
    t_geo = time.time() - t0
    res = solve(geo, u_lat=u_lat, steps=steps, device=device)
    tau_mag = wss(geo, res, lumen)
    summ = summarise(geo, res, tau_mag, seg_end)
    if save is not None:
        wn = res["wall_nodes"]
        np.savez_compressed(save, x=geo["x"][wn], wss=tau_mag, branch=geo["branch"][wn], s=geo["s"][wn])
    q = res["flux"]
    row = {"id": pid, "dx": dx, "nodes": res["nodes"], "steps": res["steps"], "converged": res["converged"],
           "change": res["change"], "tau": res["tau"], "re": res["re"], "geometry_s": t_geo,
           "solve_s": res["seconds"], "device": res["device"],
           "mass_error": abs(sum(q.values())) / res["q_in"],
           "cx_share_error": abs(q["CX"] - res["Q"]["CX"]) / res["q_in"]}
    for nm, v in summ.items():
        for k, x in v.items():
            row[f"{nm}_{k}"] = x
    return row


# ---------------------------------------------------------------- report

def fmt(x, nd=2):
    return "-" if x is None or not np.isfinite(x) else f"{x:.{nd}f}"


def med_iqr(x, nd=2):
    x = pd.Series(x, dtype=float).dropna()
    if len(x) < MIN_CELL:
        return "-"
    q = x.quantile([0.25, 0.5, 0.75])
    return f"{q[0.5]:.{nd}f} ({q[0.25]:.{nd}f} to {q[0.75]:.{nd}f})"


def report(rows, fails, conv, F, args):
    from scipy.stats import spearmanr
    ok = pd.DataFrame(rows)
    L = ["# Wall shear stress pilot (steady CFD, left main bifurcation region)\n",
         f"Aggregates only; counts 1-4 shown as <{MIN_CELL}. Exploratory (2026-12-08), not prespecified; no outcome "
         "read.\n",
         f"Settings: dx {args.dx} mm, inlet lattice velocity {args.u_lat}, at most {args.steps} steps, MU {MU} Pa s, "
         f"RHO {RHO} kg/m^3, TAU_REF {TAU_REF} Pa (Murray inflow), low WSS below {LOW * TAU_REF:.2f} Pa, extensions "
         f"{EXT} diameters, LAD and LCx kept to {BUFFER} mm beyond the proximal segment.\n", "## Participants\n"]
    L += helpers.md_table(["", "n"], [("attempted", count(len(rows) + sum(fails.values()))), ("ran", count(len(rows))),
                                      *[(f"failed: {k}", count(v)) for k, v in fails.items()]])
    if not len(ok):
        return "\n".join(L + ["No participant ran.\n"])
    L += ["## Run\n"]
    L += helpers.md_table(["", "median (IQR)"], [
        ("fluid voxels", med_iqr(ok["nodes"], 0)), ("steps", med_iqr(ok["steps"], 0)),
        ("geometry time (s)", med_iqr(ok["geometry_s"], 0)), ("solver time (s)", med_iqr(ok["solve_s"], 0)),
        ("relaxation time tau", med_iqr(ok["tau"], 3)), ("inlet Reynolds number", med_iqr(ok["re"], 0)),
        ("mass error (share of the inflow)", med_iqr(ok["mass_error"], 4)),
        ("LCx flow error (share of the inflow)", med_iqr(ok["cx_share_error"], 4))])
    L += [f"Converged: {count(int(ok['converged'].sum()))} of {count(len(ok))}. Device: "
          f"{', '.join(sorted(set(ok['device'])))}.\n", "## WSS per region\n"]
    L += helpers.md_table(["region", "wall voxels", "mean WSS (Pa)", "median WSS (Pa)", "10th percentile (Pa)",
                           f"low-WSS share (< {LOW * TAU_REF:.2f} Pa)"],
                          [(lab, med_iqr(ok[f"{nm}_n"], 0), med_iqr(ok[f"{nm}_mean"]), med_iqr(ok[f"{nm}_median"]),
                            med_iqr(ok[f"{nm}_p10"]), med_iqr(ok[f"{nm}_low"], 3))
                           for nm, lab in (("LM", "LM"), ("LAD", "pLAD"), ("CX", "pLCx"))])
    L += ["Median (IQR) over the participants of each participant's value.\n", "## Mesh convergence\n"]
    if conv:
        d_mean = [abs(b["LAD_mean"] / a["LAD_mean"] - 1) * 100 for a, b in conv]
        d_low = [abs(b["LAD_low"] - a["LAD_low"]) * 100 for a, b in conv]
        L += [f"{count(len(conv))} participants at dx {args.dx} and {args.dx / 1.5:.3f} mm: largest change in the pLAD "
              f"mean WSS {max(d_mean):.1f}%, in the pLAD low-WSS share {max(d_low):.1f} percentage points.\n"]
    else:
        L += ["Not run (--conv 0, or no participant ran).\n"]
    L += ["## WSS and the features in the models\n"]
    J = ok.assign(id=ok["id"].astype(str)).merge(F.assign(id=F["id"].astype(str)), on="id", how="left")
    J["abs_a"] = J["asym"].abs() if "asym" in J else np.nan
    pairs = [("pLAD mean WSS", "LAD_mean", "pLAD curvature", "T_plad"), ("pLAD mean WSS", "LAD_mean", "LM angle", "angle"),
             ("pLAD mean WSS", "LAD_mean", "|a|", "abs_a"), ("pLAD low-WSS share", "LAD_low", "pLAD curvature", "T_plad"),
             ("pLAD low-WSS share", "LAD_low", "LM angle", "angle"), ("pLAD low-WSS share", "LAD_low", "|a|", "abs_a"),
             ("pLCx mean WSS", "CX_mean", "pLCx curvature", "T_pcx")]
    tab = []
    for a, ca, b, cb in pairs:
        if cb not in J:
            continue
        m = J[[ca, cb]].notna().all(axis=1)
        if m.sum() < 10:
            tab.append((a, b, count(int(m.sum())), "-"))
            continue
        r = spearmanr(J.loc[m, ca], J.loc[m, cb])[0]
        tab.append((a, b, count(int(m.sum())), f"{r:+.2f}"))
    L += helpers.md_table(["WSS", "feature", "n", "Spearman r"], tab)
    L += ["Descriptive; computed only with 10 or more participants.\n"]
    return "\n".join(L)


# ---------------------------------------------------------------- checks (no data, CPU)

def sphere_mesh(r=2.0, n=40):
    th, ph = np.linspace(0, np.pi, n), np.linspace(0, 2 * np.pi, 2 * n, endpoint=False)
    V = [[0, 0, r]] + [[r * np.sin(t) * np.cos(p), r * np.sin(t) * np.sin(p), r * np.cos(t)]
                       for t in th[1:-1] for p in ph] + [[0, 0, -r]]
    V, m, F = np.array(V), len(ph), []
    ring = lambda i, j: 1 + i * m + j % m  # noqa: E731
    for j in range(m):
        F.append((0, ring(0, j), ring(0, j + 1)))
        F.append((len(V) - 1, ring(n - 3, j + 1), ring(n - 3, j)))
    for i in range(n - 3):
        for j in range(m):
            F += [(ring(i, j), ring(i + 1, j), ring(i + 1, j + 1)), (ring(i, j), ring(i + 1, j + 1), ring(i, j + 1))]
    return V, np.array(F)


def check_voxels():
    V, F = sphere_mesh()
    mesh = Mesh(V, F)
    dx = 0.1
    g = np.arange(-2.2, 2.2, dx) + 0.0137
    Q = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    vol = mesh.inside(Q).sum() * dx ** 3
    exact = 4 / 3 * np.pi * 2.0 ** 3  # the faceted sphere is slightly smaller
    assert abs(vol / exact - 1) < 0.02, vol / exact
    print(f"voxelised sphere: {vol:.2f} mm^3 against {exact:.2f} ({100 * (vol / exact - 1):+.1f}%)")


def check_tube():
    """Tube of radius 1.2 mm tilted to the grid, 16 voxels across: the WSS of Murray (Poiseuille) flow is TAU_REF,
    the same on a tube along a grid axis, and the mass is conserved."""
    R, tau_ref = 1.2, TAU_REF
    errs = []
    for ax in (np.array([1.0, 0.3, 0.2]) / np.linalg.norm([1.0, 0.3, 0.2]), np.array([1.0, 0, 0])):
        lumen = Capsules([(-1 * ax, 13 * ax, R)])
        lm = np.array([0 * ax, 4 * ax])
        daughters = {"LAD": (np.array([4 * ax, 12 * ax]), 4.0, "pressure")}
        geo = build(lumen, lm, daughters, dx=0.15, ext=1.5)
        res = solve(geo, tau_ref=tau_ref, u_lat=0.05, steps=30000, device="cpu", dtype=np.float64)
        tau = wss(geo, res, lumen)
        wn = res["wall_nodes"]
        mid = (geo["branch"][wn] == 0) & (geo["s"][wn] > 1.5)
        err = np.nanmean(tau[mid]) / tau_ref - 1
        mass = abs(sum(res["flux"].values())) / res["q_in"]
        print(f"tube {'tilted' if ax[1] else 'along x'}: mean WSS {np.nanmean(tau[mid]):.3f} Pa against {tau_ref} "
              f"({100 * err:+.1f}%), SD {np.nanstd(tau[mid]):.3f}, low-WSS share {(tau[mid] < LOW * tau_ref).mean():.3f}, "
              f"mass error {100 * mass:.2f}%, {res['nodes']} voxels, {res['steps']} steps, tau {res['tau']:.3f}")
        assert res["converged"] and abs(err) < 0.05 and mass < 0.03, (err, mass)
        assert (tau[mid] < LOW * tau_ref).mean() == 0, "a straight tube has no low WSS"
        errs.append(err)
    assert abs(errs[0] - errs[1]) < 0.04, "the WSS must not depend on how the tube lies in the grid"


def check_bifurcation():
    """Y bifurcation: the LCx outlet takes its Murray share, the LAD outlet the rest, the mass is conserved."""
    tau_ref = TAU_REF
    O = np.array([6.0, 0, 0])
    dl = np.array([np.cos(0.5), np.sin(0.5), 0])
    dc = np.array([np.cos(0.6), -np.sin(0.6), 0])
    lumen = Capsules([((-1, 0, 0), O, 1.0), (O, O + 14 * dl, 0.85), (O, O + 14 * dc, 0.7)])
    lm = np.array([[0.0, 0, 0], O])
    daughters = {"LAD": (np.array([O, O + 12 * dl]), 7.0, "pressure"),
                 "CX": (np.array([O, O + 12 * dc]), 7.0, "flow")}
    geo = build(lumen, lm, daughters, dx=0.15, ext=1.5)
    res = solve(geo, tau_ref=tau_ref, u_lat=0.05, steps=30000, device="cpu", dtype=np.float64)
    q = res["flux"]
    share = q["CX"] / res["q_in"]
    target = res["Q"]["CX"] / res["q_in"]
    mass = abs(sum(q.values())) / res["q_in"]
    tau = wss(geo, res, lumen)
    print(f"bifurcation: LCx share {share:.3f} against Murray {target:.3f}, LAD {q['LAD'] / res['q_in']:.3f}, mass "
          f"error {100 * mass:.2f}%, {res['nodes']} voxels, {res['steps']} steps; WSS median {np.nanmedian(tau):.3f} Pa")
    assert abs(share - target) < 0.03 and mass < 0.03, (share, target, mass)
    summ = summarise(geo, res, tau, {"LAD": 5.0, "CX": 5.0}, tau_ref)
    assert all(v["n"] > 0 for v in summ.values())


def check():
    check_voxels()
    check_tube()
    check_bifurcation()
    print("all checks passed")


# ---------------------------------------------------------------- run

def progress(done, total, t0, width=30):
    """One line per finished run: a bar, the runs done, the time so far and the time left at the mean pace."""
    el = time.time() - t0
    left = el / done * (total - done) if done else float("nan")
    hm = lambda s: "?" if not np.isfinite(s) else f"{int(s // 3600)}h{int(s % 3600 // 60):02d}m"
    fill = int(width * done / max(total, 1))
    print(f"[{'#' * fill}{'.' * (width - fill)}] {done}/{total} runs, {hm(el)} so far, about {hm(left)} left",
          flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="synthetic tubes on the CPU, no data")
    ap.add_argument("--n", type=int, default=20, help="participants drawn for the pilot")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--ids", default=None, help="comma-separated study ids instead of a random draw")
    ap.add_argument("--dx", type=float, default=0.1, help="voxel size (mm)")
    ap.add_argument("--u-lat", type=float, default=0.05, help="lattice velocity of the inlet mean")
    ap.add_argument("--steps", type=int, default=80_000, help="most solver steps")
    ap.add_argument("--conv", type=int, default=3, help="participants rerun at dx / 1.5 (mesh convergence)")
    ap.add_argument("--device", choices=("auto", "cpu", "gpu"), default="auto")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort_features.csv)")
    ap.add_argument("--rows", default=None, help="folder for the per-participant rows (server only)")
    ap.add_argument("--save-wall", action="store_true", help="save each participant's wall voxels and WSS (npz)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "wss_pilot.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    from helpers import OUT_DIR
    rows_dir = Path(args.rows or Path(OUT_DIR) / "wss_pilot")
    rows_dir.mkdir(parents=True, exist_ok=True)
    F = pd.read_csv(Path(args.ct_rows or Path(OUT_DIR) / "cohort_tables") / "cohort_features.csv", dtype={"id": str})
    if args.ids:
        ids = args.ids.split(",")
    else:
        pool = F[F["angle"].notna() & F["T_plad"].notna()]["id"].astype(str).sort_values(key=lambda c: c.astype(int))
        ids = list(pool.sample(min(args.n, len(pool)), random_state=args.seed))
    xp, dev = array_module(args.device)
    print(f"{len(ids)} participants, device {dev}")
    total = len(ids) + min(args.conv, len(ids))  # the convergence reruns count as runs too
    t_all = time.time()
    progress(0, total, t_all)
    rows, fails = [], {}
    for n, pid in enumerate(ids, 1):
        print(f"participant {n} of {len(ids)}", flush=True)
        try:
            save = rows_dir / f"wall_{pid}.npz" if args.save_wall else None
            r = run_case(pid, args.dx, args.u_lat, args.steps, args.device, save)
            rows.append(r)
            print(f"ran {len(rows)}: {r['nodes']} voxels, {r['steps']} steps, {r['solve_s']:.0f} s, "
                  f"converged {r['converged']}", flush=True)
        except Exception as ex:  # noqa: BLE001 - counted by reason
            why = str(ex) if isinstance(ex, RuntimeError) else f"error:{type(ex).__name__}"
            fails[why] = fails.get(why, 0) + 1
            print(f"failed: {why}", flush=True)
        progress(n, total, t_all)
    conv = []
    total = len(ids) + min(args.conv, len(rows))  # fewer reruns when participants failed
    for n, r in enumerate(rows[:args.conv], 1):
        print(f"convergence rerun {n} of {min(args.conv, len(rows))} (dx / 1.5)", flush=True)
        try:
            conv.append((r, run_case(r["id"], args.dx / 1.5, args.u_lat, args.steps, args.device)))
        except Exception as ex:  # noqa: BLE001 - reported as not run
            print(f"convergence rerun failed: {type(ex).__name__}: {ex}", flush=True)
        progress(len(ids) + n, total, t_all)
    pd.DataFrame(rows).to_csv(rows_dir / "wss_pilot_cases.csv", index=False)
    if conv:
        pd.DataFrame([b for _, b in conv]).to_csv(rows_dir / "wss_pilot_convergence.csv", index=False)
    text = report(rows, fails, conv, F, args)
    Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    print(f"written to {args.out}; per-participant rows in {rows_dir}")


if __name__ == "__main__":
    sys.exit(main())
