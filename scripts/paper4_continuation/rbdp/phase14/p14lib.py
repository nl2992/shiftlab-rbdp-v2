"""Phase 14 shared code: P5r at the Stage 4 configurations with B = 6, on the same fits, windows, seeds and controllers.

Scope: only the four configurations (T, B, alpha) in CONFIGS. The results of Stage 4 are read (RB-DP rows of these configurations,
to check that RB-DP is reproduced), never written.

P5r needs the IID-optimal policy at deflated levels alpha'. The IID programme's root value is piecewise linear in the risk budget
with vertices on the lattice, so one IID solve gives the policy at every alpha': it randomises between the two adjacent root
vertices, and its cost, causal risk and IID risk are the linear interpolation of the vertex values. `Deflation` evaluates the
vertices exactly and then finds the largest feasible alpha' on a Farey grid of any order, or over all real alpha' ('inf').
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import json
import re
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "phase13"))
sys.path.insert(0, str(HERE.parent / "real_data"))
import run_phase9 as p9  # noqa: E402  (puts iid_failure and src on sys.path)
from iidlib import Chain, Post  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig, _Maps  # noqa: E402
from shiftlab.paper4.risk_budget_dp_sparse import _SparseEvaluator, _SparseSolver  # noqa: E402

p8 = p9.p8
ROOT = p8.ROOT
RES13 = ROOT / "docs/paper4_continuation/rbdp/results/phase13"
RES = ROOT / "docs/paper4_continuation/rbdp/results/phase14"
SEED = p8.SEED
CQ, KSW, TOL = 0.01, 0.0, 1e-12
CONFIGS = [(64, 6, 0.05), (64, 6, 0.1), (128, 6, 0.05), (128, 6, 0.1)]
ORDERS = (8, 16, 32)


def datasets():
    ids = {json.loads(line)["id"] for line in open(p8.REPLAY)}
    return [r for r in p9.census_ok() if r["id"] in ids]


def windows(cid, T):
    d, n = next((dd, nn) for c, dd, nn in p8.dataset_list() if c == cid)
    _, re_ = p8.split_episodes(p8.episodes_of(d, n))
    return [e[i * T:(i + 1) * T] for e in re_ for i in range(len(e) // T)]


def stage4_p7():
    """Stage 4 RB-DP window costs for CONFIGS only (other rows are skipped without being parsed)."""
    rx, out = re.compile(r'"T": (\d+), "B": (\d+), "alpha": ([\d.]+)'), {}
    for line in open(RES13 / "stage4.jsonl"):
        m = rx.search(line[:300])
        key = (int(m[1]), int(m[2]), float(m[3]))
        if key in CONFIGS:
            r = json.loads(line)
            if r["status"] == "replayed":
                out[(r["id"],) + key] = (r["cost"]["P7"], r["exact"]["P7"])
    return out


def solve(ch, alpha, mode, n_beta=201):
    sys.setrecursionlimit(max(100000, sys.getrecursionlimit()))
    t0 = time.perf_counter()
    cfg = RBDPConfig(T=ch.T, B=ch.B, t01=ch.t01, t10=ch.t10, e0=ch.e0, e1=ch.e1, prior1=ch.prior1, c=ch.c, k=ch.k, alpha=alpha,
                     n_beta=n_beta, mode=mode, lattice_exact=True, compute_lower=False)
    s = _SparseSolver(cfg)
    s._build_post()
    tab = s._run_dp()
    evl = _SparseEvaluator(s)
    lo, _ = s.root_indices()
    L = s.root_value_sparse(tab, lo)
    cst, rc, ri = evl.pre(1, ch.B, lo, float(s.beta1))
    return dict(s=s, evl=evl, lo=lo, L=L, cost=cst, risk_causal=rc, risk_iid=ri, secs=time.perf_counter() - t0)


class Deflation:
    """Exact (cost, causal risk, IID risk) of the IID-optimal policy at every level alpha' in [0, alpha]."""

    def __init__(self, ch, sol, alpha, C0):
        s, evl = sol["s"], sol["evl"]
        self.s, self.evl, self.alpha, self.C0, self.N, self.b = s, evl, alpha, C0, s.N, float(s.beta1)
        dec = evl._decide(1, ch.B, self.b)
        vx = dec["pv"].v
        hi = int(np.searchsorted(vx, sol["lo"]))  # first vertex at or above alpha
        self.vx = [int(v) for v in vx[: hi + 1]]
        self.vv = np.array([evl._vertex(1, ch.B, v, self.b, dec) for v in self.vx])
        self.monotone = bool(np.all(np.diff(self.vv[:, 1]) >= -1e-12))

    def at(self, al):
        j = min(al * self.N, float(self.vx[-1]))
        return tuple(float(np.interp(j, self.vx, self.vv[:, i])) for i in range(3))

    def farey(self, order):
        grid = [g for g, _ in p9.farey_grid(self.alpha, order)]
        grid[-1] = self.alpha
        ok = lambda al: self.at(al)[1] <= self.alpha + TOL  # noqa: E731
        if ok(self.alpha):
            return self.alpha
        lo, hi = -1, len(grid) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            lo, hi = (mid, hi) if ok(grid[mid]) else (lo, mid)
        return grid[lo] if lo >= 0 else 0.0

    def largest(self):
        """Largest real alpha' with causal risk <= alpha (piecewise linear, nondecreasing)."""
        if self.at(self.alpha)[1] <= self.alpha + TOL:
            return self.alpha
        xs = [v / self.N for v in self.vx if v / self.N < self.alpha] + [self.alpha]
        rc = [self.at(x)[1] for x in xs]
        for i in range(len(xs) - 1, 0, -1):
            if rc[i - 1] <= self.alpha + TOL:
                return xs[i - 1] + (xs[i] - xs[i - 1]) * max(0.0, self.alpha - rc[i - 1]) / (rc[i] - rc[i - 1])
        return 0.0

    def plan(self, order):
        u5, rc5, ri5 = self.at(self.alpha)
        a = min(1.0, self.alpha / rc5) if rc5 > 0 else 1.0
        mix = (a * u5 + (1 - a) * self.C0, a * rc5, a * ri5)
        ap = self.largest() if order == "inf" else self.farey(order)
        d = self.at(ap) if ap > 0 else (self.C0, 0.0, 0.0)
        ch_ = "deflated" if d[0] <= mix[0] else "mixing"
        v = d if ch_ == "deflated" else mix
        return dict(choice=ch_, alpha_prime=ap, a=a, cost=v[0], risk_causal=v[1], risk_iid=v[2], cost_deflated=d[0],
                    cost_mixing=mix[0], risk_causal_p5=rc5, cost_p5=u5)


class Exec:
    """Stage 4 executor (run_phase8.Setup.run_solver and its post-promotion controller), also counting labels."""

    def __init__(self, ch):
        self.T, self.B, self.c, self.k = ch.T, ch.B, ch.c, ch.k
        self._pc, self._pm = {}, {}

    def _post(self, evl, t, a, n, b, xs, used, cst):
        while t <= self.T:
            key = (id(evl), t, a, n, round(b, 12))
            h = self._pc.get(key)
            if h is None:
                mp_ = _Maps(evl.s, np.array([b]))
                a2, q = evl._post_choice(t, a, n, mp_)
                h = self._pc[key] = (a2, q, float(mp_.b0[0]), float(mp_.b1[0]), float(mp_.bn[0]))
            a2, q, b0, b1, bn = h
            x = xs[t - 1]
            cst += (x if a2 == 0 else 1 - x) + self.c * q + self.k * (a2 != a)
            used += q
            if t < self.T:
                if q:
                    n -= 1
                    b = b1 if x else b0
                else:
                    b = bn
            a = a2
            t += 1
        return cst, used

    def _promote(self, evl, t, n, b, xs, used):
        key = (id(evl), t, n, round(b, 12))
        h = self._pm.get(key)
        if h is None:
            mp_ = _Maps(evl.s, np.array([b]))
            _, pq = evl.s._promote_cost(n, mp_, evl.s.J[t + 1])
            h = self._pm[key] = (int(pq[0]), float(mp_.b0[0]), float(mp_.b1[0]), float(mp_.bn[0]))
        q, b0, b1, bn = h
        x = xs[t - 1]
        cst = self.k + (1 - x) + self.c * q
        if t < self.T:
            tail, used2 = self._post(evl, t + 1, 1, n - q, (b1 if x else b0) if q else bn, xs, 0, 0.0)
            return cst + tail, used + q + used2
        return cst, used + q

    def run(self, sol, j, xs, rng):
        """Run from root budget j (lattice index; may be fractional at the root). Returns cost, promoted, labels used."""
        s, evl = sol["s"], sol["evl"]
        N, t, n, b, cst, used = s.N, 1, self.B, float(s.beta1), 0.0, 0
        while t <= self.T:
            dec = evl._decide(t, n, b)
            if isinstance(j, float) and j != int(j):
                va, vb = int(dec["pv"][int(j)]), int(dec["nv"][int(j) + 1])
            else:
                j = int(j)
                va, vb = int(dec["pv"][j]), int(dec["nv"][j])
            v = va if va == vb else (vb if rng.random() < (j - va) / (vb - va) else va)
            x = xs[t - 1]
            if v == N and dec["promote_n"]:
                pc, used = self._promote(evl, t, n, b, xs, used)
                return cst + pc, True, used
            m = dec["mp"]
            if dec["q"] is not None and bool(dec["q"][v]):
                i0 = int(dec["w0"][v])
                i1 = min(N, 2 * v - i0)
                cst += x + self.c
                n -= 1
                used += 1
                b, j = (float(m.b1[0]), i1) if x else (float(m.b0[0]), i0)
            else:
                cst += x
                b, j = float(m.bn[0]), v
            t += 1
        return cst, False, used

    def run_p5r(self, sol, plan, alpha, xs, seed):
        rng = np.random.default_rng(seed)
        never = (float(sum(xs[: self.T])), False, 0)
        if plan["choice"] == "mixing":
            if rng.random() >= plan["a"]:
                return never
            return self.run(sol, sol["lo"], xs, rng)
        if plan["alpha_prime"] <= 0:
            return never
        j = sol["lo"] if plan["alpha_prime"] == alpha else plan["alpha_prime"] * sol["s"].N
        if abs(j - round(j)) < 1e-9:
            j = int(round(j))
        return self.run(sol, j, xs, rng)
