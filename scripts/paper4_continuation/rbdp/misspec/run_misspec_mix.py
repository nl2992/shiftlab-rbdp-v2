"""Hedged RB-DP under transition misspecification: plan on a mixture of transition scales.

The planner does not trust its transition estimate and plans on an equal-weight mixture of the planning chain with
its transition probabilities scaled by f in {1/2, 1, 2} (clipped to [0.02, 0.98]). A mixture of M two-state HMMs is
one HMM with 2M states (block-diagonal transitions), so the exact K-state solver applies unchanged and the policy's
adaptive risk is alpha exactly, whatever the alternative. The same mixture is given to the repaired i.i.d. planner.
Costs are evaluated exactly under the true two-state chain by a joint recursion over (planning belief, true belief).

Run from the repo root:
    uv run --no-sync python scripts/paper4_continuation/rbdp/misspec/run_misspec_mix.py [smoke]
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as F
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "kstate"))
from rbdp_kstate import KModel, Solver, key  # noqa: E402
from run_misspec import CHAINS, MIS, TrueMaps, _beta1, never_cost, perturb  # noqa: E402

OUT = HERE.parents[3] / "docs/paper4_continuation/rbdp/results/misspec_mixture_v1.jsonl"
ALPHA = F(1, 10)
T = 32
SCALES = (0.5, 1.0, 2.0)


def mixture_model(sp: dict, B: int, c: float, alpha: F) -> KModel:
    clip = lambda v: float(min(0.98, max(0.02, v)))  # noqa: E731
    M = len(SCALES)
    P = np.zeros((2 * M, 2 * M))
    for i, f in enumerate(SCALES):
        a, b = clip(sp["t01"] * f), clip(sp["t10"] * f)
        P[2 * i:2 * i + 2, 2 * i:2 * i + 2] = [[1 - a, a], [b, 1 - b]]
    e = [sp["e0"], sp["e1"]] * M
    prior = [(1 - sp["prior1"]) / M, sp["prior1"] / M] * M
    return KModel(T=T, B=B, P=P, e=e, prior=prior, c=c, alpha=alpha)


def post_argmin(s: Solver, t, old, n, b):
    best, arg = None, None
    for a in (0, 1):
        for q in ((0, 1) if n else (0,)):
            v = s._post_choice(t, old, n, b, a, q)
            if best is None or v < best:
                best, arg = v, (a, q)
    return arg


class MisEvalK:
    def __init__(self, s: Solver, tsp: dict):
        self.s, self.m, self.tsp = s, s.m, tsp
        self.pre_c, self.post_c = {}, {}

    def post(self, t, a, n, b, bt):
        m = self.m
        if t > m.T:
            return 0.0
        kk = (t, a, n, key(b), round(bt, 12))
        if kk in self.post_c:
            return self.post_c[kk]
        a2, q = post_argmin(self.s, t, a, n, b)
        tm = TrueMaps(self.tsp, bt)
        v = (tm.pos if a2 == 0 else 1 - tm.pos) + m.c * q + m.k * (a2 != a)
        if q:
            v += tm.p0 * self.post(t + 1, a2, n - 1, m.prop(m.post(b, 0)), tm.b0)
            v += tm.p1 * self.post(t + 1, a2, n - 1, m.prop(m.post(b, 1)), tm.b1)
        else:
            v += self.post(t + 1, a2, n, m.prop(b), tm.bn)
        self.post_c[kk] = v
        return v

    def pre(self, t, b, n, j, bt):
        m = self.m
        if t > m.T:
            return 0.0
        kk = (t, key(b), n, j, round(bt, 12))
        if kk in self.pre_c:
            return self.pre_c[kk]
        self.s.value(t, b, n)
        verts, branch, arg = self.s.dec[(t, key(b), n)]
        pos = np.searchsorted(verts, j)
        if verts[pos] == j:
            pts = [(j, 1.0)]
        else:
            lo, hi = verts[pos - 1], verts[pos]
            lam = (hi - j) / (hi - lo)
            pts = [(lo, lam), (hi, 1 - lam)]
        tm = TrueMaps(self.tsp, bt)
        out = 0.0
        for x, wt in pts:
            br = branch[x]
            if br == 2:  # promote: a = 1 at t, best query choice, then the post-promotion policy
                q = min(((0, 1) if n else (0,)), key=lambda qq: self.s._post_choice(t, 0, n, b, 1, qq))
                v = 1 - tm.pos + m.c * q + m.k
                if q:
                    v += tm.p0 * self.post(t + 1, 1, n - 1, m.prop(m.post(b, 0)), tm.b0)
                    v += tm.p1 * self.post(t + 1, 1, n - 1, m.prop(m.post(b, 1)), tm.b1)
                else:
                    v += self.post(t + 1, 1, n, m.prop(b), tm.bn)
            elif br == 0:
                v = tm.pos + self.pre(t + 1, m.prop(b), n, x, tm.bn)
            else:
                i0 = int(arg[x])
                i1 = min(2 * x - i0, m.N)
                v = (tm.pos + m.c + tm.p0 * self.pre(t + 1, m.prop(m.post(b, 0)), n - 1, i0, tm.b0)
                     + tm.p1 * self.pre(t + 1, m.prop(m.post(b, 1)), n - 1, i1, tm.b1))
            out += wt * v
        self.pre_c[kk] = out
        return out


def plan(m: KModel, mode: str):
    s = Solver(m, mode)
    b1 = m.prop(m.prior)
    V = float(s.value(1, b1, m.B)[m.j_alpha])
    rc = s.risk(1, b1, m.B, m.j_alpha, "causal", {})
    return s, V, rc


def true_cost(s: Solver, tsp: dict) -> float:
    m = s.m
    return MisEvalK(s, tsp).pre(1, m.prop(m.prior), m.B, m.j_alpha, _beta1(tsp))


def farey(alpha: F, order=8):
    return [alpha * f for f in sorted({F(p, q) for q in range(1, order + 1) for p in range(1, q + 1)})]


def job(args):
    name, mis, B, c = args
    t0 = time.time()
    tsp = CHAINS[name]
    psp = perturb(tsp, mis)
    C0 = never_cost(tsp)
    m = mixture_model(psp, B, c, ALPHA)
    s7, _, r7 = plan(m, "causal")
    c7 = true_cost(s7, tsp)
    # repaired i.i.d. planner on the same mixture, chosen by its planning-model cost
    s5, V5, r5 = plan(m, "iid")
    C0p = sum(float(m.pos(b)) for b in _traj(m))
    if r5 <= float(ALPHA) + 1e-9:
        c5r, kind = true_cost(s5, tsp), "p5"
    else:
        a = float(ALPHA) / r5
        mix_plan = a * V5 + (1 - a) * C0p
        grid, lo, hi, best = farey(ALPHA), -1, len(farey(ALPHA)) - 1, None
        while hi - lo > 1:
            mid = (lo + hi) // 2
            sd, Vd, rd = plan(mixture_model(psp, B, c, grid[mid]), "iid")
            if rd <= float(ALPHA) + 1e-9:
                lo, best = mid, (sd, Vd)
            else:
                hi = mid
        if best is not None and best[1] <= mix_plan:
            c5r, kind = true_cost(best[0], tsp), "deflated"
        else:
            c5r, kind = a * true_cost(s5, tsp) + (1 - a) * C0, "mixing"
    return dict(chain=name, mis=mis, B=B, c=c, T=T, scales=SCALES, C0=C0, P7mix=c7, P5rmix=c5r, P5r_kind=kind,
                risk_P7mix=r7, secs=time.time() - t0)


def _traj(m: KModel):
    b = m.prop(m.prior)
    for _ in range(m.T):
        yield b
        b = m.prop(b)


if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    if len(sys.argv) > 1 and sys.argv[1] == "smoke":
        print(job(("anti 2/3", "persist_down", 2, 0.01)))
        raise SystemExit
    BS = [int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [2, 3]
    jobs = [(n, mi, B, c) for n in CHAINS for mi in ("persist_up", "persist_down") for B in BS for c in (0.0, 0.01)]
    jobs.sort(key=lambda j: -j[2])
    with Pool(4) as pool, open(OUT, "a") as fh:
        for o in pool.imap_unordered(job, jobs):
            fh.write(json.dumps(o) + "\n")
            fh.flush()
            print(o["chain"], o["mis"], o["B"], o["c"], round(o["P7mix"], 5), round(o["P5rmix"], 5), round(o["secs"]), flush=True)
