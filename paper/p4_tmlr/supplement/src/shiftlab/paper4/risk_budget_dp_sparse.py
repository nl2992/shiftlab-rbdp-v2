"""Sparse RB-DP: the lattice-exact program of ``risk_budget_dp_fast`` with each value row stored by its hull vertices.

Every table V(t, beta, ., n) is convex and piecewise linear in the risk budget w with vertices on the risk lattice
(Theorem 2), but it has only a handful of vertices (typically 3 to 16, against the d * 2**B + 1 lattice points). This
module stores each belief row as its vertex list, all rows of a stage in one compressed (CSR) array, and carries out
every operation of the Bellman step on vertex lists:

* belief interpolation and the weights p0, p1: evaluate on the union of the two rows' vertices;
* the query split min_{w0 <= w'} p0 V0(w0) + p1 V1(min(1, 2 w' - w0)): an infimal convolution, computed by merging
  the two rows' slope segments (plus a flat tail for the clip at 1). Its value is linear between explicitly known
  integer candidates (merge boundaries, the points where the causal cap starts or stops binding, and the input
  vertices), so evaluating it at those candidates is exact;
* the minimum of query / no query and the lower convex hull: the hull vertices of min(F1, F2) are vertices of F1 or
  F2, so the hull of the minimum taken over the union of their vertices is exact.

All values are exact evaluations on the same lattice as the dense solver; only the storage and the work per row
change, from O(d 2**B) to O(number of vertices). The executed policy is evaluated exactly on its forward tree, as in
the dense solver. Only the lattice-exact upper program is implemented (``lattice_exact=True``; L = dp_upper_value).
"""

from __future__ import annotations

import sys
import time
from dataclasses import dataclass
from typing import Any

import numpy as np

from .risk_budget_dp_fast import RBDPConfig, _Evaluator, _Maps, _Solver

_TOL = 1e-12  # a point within this distance above the chord of its neighbours is not kept as a hull vertex


@dataclass
class Rows:
    """R convex piecewise-linear functions on the integer grid 0..N, stored by vertices (CSR)."""

    x: np.ndarray  # int64 vertex positions, sorted within each row; every row has x = 0 and x = N
    y: np.ndarray  # float64 values at the vertices
    ptr: np.ndarray  # int64, length R + 1

    @property
    def R(self) -> int:
        return len(self.ptr) - 1

    def rowid(self) -> np.ndarray:
        return np.repeat(np.arange(self.R), np.diff(self.ptr))


def _from_points(row: np.ndarray, x: np.ndarray, R: int, W: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sorted unique (row, x) point set as CSR arrays (row ids, x, ptr)."""
    key = np.unique(row.astype(np.int64) * W + x.astype(np.int64))
    r, xx = key // W, key % W
    ptr = np.zeros(R + 1, dtype=np.int64)
    np.cumsum(np.bincount(r, minlength=R), out=ptr[1:])
    return r, xx, ptr


def _eval(F: Rows, row: np.ndarray, xq: np.ndarray, W: int) -> np.ndarray:
    """F_row(xq) for query points (row, xq), xq integer in [0, N]."""
    kF = F.rowid() * W + F.x
    kq = row.astype(np.int64) * W + xq
    k = np.searchsorted(kF, kq, side="left")
    hit = kF[k] == kq
    lo = np.maximum(k - 1, 0)
    span = np.where(hit, 1, F.x[k] - F.x[lo])
    lin = F.y[lo] + (xq - F.x[lo]) * (F.y[k] - F.y[lo]) / span
    return np.where(hit, F.y[k], lin)


def _gather(F: Rows, idx: np.ndarray) -> Rows:
    lens = np.diff(F.ptr)[idx]
    ptr = np.zeros(len(idx) + 1, dtype=np.int64)
    np.cumsum(lens, out=ptr[1:])
    pos = np.repeat(F.ptr[idx] - ptr[:-1], lens) + np.arange(ptr[-1])
    return Rows(F.x[pos], F.y[pos], ptr)


def _hull(x: np.ndarray, y: np.ndarray, ptr: np.ndarray) -> Rows:
    """Row-wise lower convex hull of the points (x, y) (CSR, x sorted and unique within rows)."""
    size = len(x)
    prv = np.arange(size, dtype=np.int64) - 1
    nxt = np.arange(size, dtype=np.int64) + 1
    alive = np.ones(size, dtype=bool)
    interior = np.ones(size, dtype=bool)
    interior[ptr[:-1]] = False
    interior[ptr[1:] - 1] = False
    cand = np.flatnonzero(interior)
    xf = x.astype(np.float64)
    while cand.size:
        p, q = prv[cand], nxt[cand]
        dx = xf[q] - xf[p]
        drop = cand[(y[cand] - y[p]) * dx >= (y[q] - y[p]) * (xf[cand] - xf[p]) - _TOL * dx]
        if drop.size == 0:
            break
        alive[drop] = False
        starts = np.sort(drop[alive[prv[drop]]])
        ends = np.sort(drop[alive[nxt[drop]]])
        left, right = prv[starts], nxt[ends]
        nxt[left] = right
        prv[right] = left
        near = np.unique(np.concatenate([left, right]))
        cand = near[interior[near]]
    cnt = np.add.reduceat(alive.astype(np.int64), ptr[:-1]) if size else np.zeros(0, np.int64)
    out_ptr = np.zeros(len(ptr), dtype=np.int64)
    np.cumsum(cnt, out=out_ptr[1:])
    return Rows(x[alive], y[alive], out_ptr)


def _lerp(F: Rows, loc: tuple[np.ndarray, np.ndarray], W: int) -> Rows:
    """Rows (1 - wt) F[lo] + wt F[lo + 1], one per query belief."""
    lo, wt = loc
    Fa, Fb = _gather(F, lo), _gather(F, lo + 1)
    R = len(lo)
    r, x, ptr = _from_points(np.concatenate([Fa.rowid(), Fb.rowid()]), np.concatenate([Fa.x, Fb.x]), R, W)
    y = (1.0 - wt[r]) * _eval(Fa, r, x, W) + wt[r] * _eval(Fb, r, x, W)
    return _hull(x, y, ptr)


def _scale(F: Rows, a: np.ndarray) -> Rows:
    return Rows(F.x, F.y * a[F.rowid()], F.ptr)


class _Split:
    """min over w0 (<= j in the causal mode) of A(w0) + Bm(min(N, 2j - w0)), rows convex and nonincreasing."""

    def __init__(self, A: Rows, Bm: Rows, N: int, causal: bool) -> None:
        self.A, self.Bm, self.N, self.causal = A, Bm, N, causal
        R = A.R
        segs = []
        for prio, F in ((0, Bm), (2, A)):
            ra = F.rowid()
            same = ra[1:] == ra[:-1]
            ln = np.diff(F.x)[same]
            sl = np.diff(F.y)[same] / ln
            segs.append((ra[1:][same], ln, sl, np.full(ln.shape, prio)))
        segs.append((np.arange(R), np.full(R, N + 1), np.zeros(R), np.ones(R, dtype=np.int64)))  # flat tail: clip at N
        row = np.concatenate([s[0] for s in segs])
        ln = np.concatenate([s[1] for s in segs])
        sl = np.concatenate([s[2] for s in segs])
        pr = np.concatenate([s[3] for s in segs])
        order = np.lexsort((pr, sl, row))  # by row, then slope, then Bm before tail before A (smallest minimiser)
        row, ln, isA = row[order], ln[order], (pr[order] == 2)
        first = np.r_[True, row[1:] != row[:-1]]
        start_idx = np.flatnonzero(first)
        cs = np.cumsum(ln)
        ca = np.cumsum(ln * isA)
        base = np.repeat(cs[start_idx] - ln[start_idx], np.diff(np.r_[start_idx, len(row)]))
        basea = np.repeat(ca[start_idx] - (ln * isA)[start_idx], np.diff(np.r_[start_idx, len(row)]))
        self.S1 = cs - base  # segment end (in s = 2j units)
        self.I1 = ca - basea  # A-length up to the segment end
        self.S0 = self.S1 - ln
        self.I0 = self.I1 - ln * isA
        self.isA, self.row = isA, row
        self.L = 3 * N + 4
        self.key = row * self.L + self.S1

    def w0(self, row: np.ndarray, j: np.ndarray) -> np.ndarray:
        s = 2 * j
        k = np.searchsorted(self.key, row.astype(np.int64) * self.L + s, side="left")
        i = self.I0[k] + self.isA[k] * (s - self.S0[k])
        return np.minimum(i, j) if self.causal else i

    def value(self, row: np.ndarray, j: np.ndarray, W: int) -> tuple[np.ndarray, np.ndarray]:
        i0 = self.w0(row, j)
        return _eval(self.A, row, i0, W) + _eval(self.Bm, row, np.minimum(self.N, 2 * j - i0), W), i0

    def rows(self, W: int) -> Rows:
        N, R = self.N, self.A.R
        cands_r = [np.arange(R), np.arange(R), self.row, self.row, self.row, self.A.rowid(), self.Bm.rowid()]
        cross = np.where(self.isA, self.S0 - self.I0, self.I0)  # where the causal cap starts or stops binding
        cands_x = [np.zeros(R, np.int64), np.full(R, N), self.S1 // 2, (self.S1 + 1) // 2, cross, self.A.x, self.Bm.x]
        r, x, ptr = _from_points(np.concatenate(cands_r), np.clip(np.concatenate(cands_x), 0, N), R, W)
        y, _ = self.value(r, x, W)
        return _hull(x, y, ptr)


class _SparseSolver(_Solver):
    def _build_w_tables(self) -> None:
        self.split = {}

    def _step_sparse(self, n: int, mp: _Maps, P: np.ndarray, Vn: Rows, Vm: Rows | None, decisions: bool = False):
        cfg, N, W = self.cfg, self.N, self.N + 1
        R = len(mp.b)
        Vnq = _lerp(Vn, mp.nq, W)
        sp = Qc = None
        if n > 0 and Vm is not None:
            A = _scale(_lerp(Vm, mp.y0, W), mp.p0)
            Bm = _scale(_lerp(Vm, mp.y1, W), mp.p1)
            sp = _Split(A, Bm, N, cfg.mode == "causal")
            Qc = sp.rows(W)
            r, x, ptr = _from_points(np.concatenate([Vnq.rowid(), Qc.rowid()]), np.concatenate([Vnq.x, Qc.x]), R, W)
            vn, vq = _eval(Vnq, r, x, W), cfg.c + _eval(Qc, r, x, W)
            C = mp.pos[r] + np.minimum(vn, vq)
        else:
            r, x, ptr = Vnq.rowid(), Vnq.x, Vnq.ptr
            C = mp.pos[r] + Vnq.y
        last = ptr[1:] - 1  # x = N in every row
        CN = C[last].copy()
        C[last] = np.minimum(CN, P)
        V = _hull(x, C, ptr)
        if not decisions:
            return V, None
        return V, {"Vnq": Vnq, "Qc": Qc, "split": sp, "promote_n": P < CN}

    def _run_dp(self, lower: bool = False, keep: bool = True) -> Rows:
        cfg = self.cfg
        T, B, G, N = cfg.T, cfg.B, self.G, self.N
        zero = Rows(np.tile(np.array([0, N], dtype=np.int64), G), np.zeros(2 * G), np.arange(G + 1, dtype=np.int64) * 2)
        Vnext = [zero for _ in range(B + 1)]
        self.Vup = [[] for _ in range(T + 2)]
        self.Vup[T + 1] = Vnext
        self.max_vertices = 0
        for t in range(T, 0, -1):
            Vcur = []
            for n in range(B + 1):
                V, _ = self._step_sparse(n, self.gmaps, self.P[t][n], Vnext[n], Vnext[n - 1] if n else None)
                self.max_vertices = max(self.max_vertices, int(np.diff(V.ptr).max()))
                Vcur.append(V)
            Vnext = Vcur
            self.Vup[t] = Vcur
        return Vnext[B]

    def root_value_sparse(self, V: Rows, idx: int) -> float:
        lo, wt = self.locate(np.array([self.beta1]))
        W = self.N + 1
        ya = _eval(V, lo, np.array([idx]), W)[0]
        yb = _eval(V, lo + 1, np.array([idx]), W)[0]
        return float((1.0 - wt[0]) * ya + wt[0] * yb)

    def dense(self, V: Rows) -> np.ndarray:
        """Expand a stage table to the dense grid (for checks against the dense solver)."""
        W = self.N + 1
        r = np.repeat(np.arange(V.R), W)
        x = np.tile(np.arange(W), V.R)
        return _eval(V, r, x, W).reshape(V.R, W)


class _VertexLookup:
    """pv[j] / nv[j]: hull vertices to the left / right of j (equal at vertices)."""

    def __init__(self, verts: np.ndarray, right: bool) -> None:
        self.v, self.right = verts, right

    def __getitem__(self, j: int) -> int:
        k = int(np.searchsorted(self.v, j, side="left"))
        if self.v[k] == j or self.right:
            return int(self.v[k])
        return int(self.v[k - 1])


class _LazyAt:
    def __init__(self, fn) -> None:
        self.fn, self.cache = fn, {}

    def __getitem__(self, j: int):
        if j not in self.cache:
            self.cache[j] = self.fn(int(j))
        return self.cache[j]


class _SparseEvaluator(_Evaluator):
    def _decide(self, t: int, n: int, b: float) -> dict[str, Any]:
        key = (t, n, round(b, 12))
        hit = self.dec_cache.get(key)
        if hit is not None:
            return hit
        s: _SparseSolver = self.s  # type: ignore[assignment]
        W = s.N + 1
        mp = _Maps(s, np.array([b]))
        P, pq = s._promote_cost(n, mp, s.J[t + 1])
        V, dec = s._step_sparse(n, mp, P, s.Vup[t + 1][n], s.Vup[t + 1][n - 1] if n else None, decisions=True)
        z = np.zeros(1, dtype=np.int64)
        q = w0 = None
        if dec["Qc"] is not None:
            Vnq, Qc, sp, c = dec["Vnq"], dec["Qc"], dec["split"], self.cfg.c
            q = _LazyAt(lambda j: bool(c + _eval(Qc, z, np.array([j]), W)[0] < _eval(Vnq, z, np.array([j]), W)[0]))
            w0 = _LazyAt(lambda j: int(sp.w0(z, np.array([j]))[0]))
        out = {
            "mp": mp,
            "pq": bool(pq[0]),
            "pv": _VertexLookup(V.x, right=False),
            "nv": _VertexLookup(V.x, right=True),
            "promote_n": bool(dec["promote_n"][0]),
            "q": q,
            "w0": w0,
        }
        self.dec_cache[key] = out
        return out


def solve(config: RBDPConfig) -> dict[str, Any]:
    """Lattice-exact RB-DP with sparse rows; same outputs as ``risk_budget_dp_fast.solve(lattice_exact=True)``."""
    if not config.lattice_exact:
        raise ValueError("the sparse solver implements the lattice-exact program only")
    t0 = time.perf_counter()
    solver = _SparseSolver(config)
    solver._build_post()
    t1 = time.perf_counter()
    lo_idx, _ = solver.root_indices()
    tab = solver._run_dp()
    dp_up = solver.root_value_sparse(tab, lo_idx)
    t2 = time.perf_counter()
    U = rc = ri = float("nan")
    npre = npost = 0
    if config.compute_upper:
        sys.setrecursionlimit(max(100_000, sys.getrecursionlimit()))
        ev = _SparseEvaluator(solver)
        U, rc, ri = ev.pre(1, config.B, lo_idx, float(solver.beta1))
        npre, npost = len(ev.pre_cache), len(ev.post_cache)
    t3 = time.perf_counter()
    return {
        "L": dp_up,
        "U": U,
        "dp_upper_value": dp_up,
        "risk_causal": rc,
        "risk_iid": ri,
        "C0": solver.never_promote_cost(),
        "mode": config.mode,
        "lattice_exact": True,
        "n_beta_grid": solver.G,
        "n_w": solver.Nw,
        "max_vertices": solver.max_vertices,
        "n_pre_nodes": npre,
        "n_post_nodes": npost,
        "time_post": t1 - t0,
        "time_upper": t2 - t1,
        "time_eval": t3 - t2,
        "time_total": t3 - t0,
        "solver": "sparse",
    }
