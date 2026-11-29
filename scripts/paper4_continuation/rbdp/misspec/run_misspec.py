"""Synthetic misspecification study: plan under a wrong alternative, evaluate exactly under the true one.

For each true two-state chain and each planning-model perturbation, three policies are planned on the perturbed model.
Perturbations: dependence strength (eigenvalue 1 - t01 - t10) x0.5 or x2, capped at +-0.96, with the stationary law
kept ("dep_weaker", "dep_stronger"; paper Appendix app:misspec), emissions pulled toward or pushed away from 1/2
("emit_shrink", "emit_widen"), and the raw transition scalings of the Phase 12b replay ("persist_up", "persist_down",
x0.5 or x2 on t01 and t10; on anti-persistent chains these flip or saturate the dependence). Policies:
  P7  RB-DP (adaptive null, risk alpha),
  P5r the repaired i.i.d.-optimal planner (cheaper, by the planning model, of a deflated i.i.d. re-solve and mixing
      the i.i.d.-optimal policy with never-promote; adaptive risk alpha),
  P5  the unrepaired i.i.d.-optimal planner.
Each policy is executed with its own (planning) beliefs and its expected cost is computed exactly under the true
chain by a joint recursion over (planning belief, true belief). Worst-case risk does not depend on the alternative,
so each policy's adaptive risk is the planning evaluator's value. The oracle P7* plans on the true chain.

Run from the repo root:
    uv run --no-sync python scripts/paper4_continuation/rbdp/misspec/run_misspec.py                 # v1: emit_*, persist_*
    uv run --no-sync python scripts/paper4_continuation/rbdp/misspec/run_misspec.py misspec_synthetic_dep_v1 dep_weaker,dep_stronger
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig, _Evaluator, _Maps, _Solver

ROOT = Path(__file__).resolve().parents[4]
OUT = ROOT / "docs/paper4_continuation/rbdp/results/misspec_synthetic_v1.jsonl"
ALPHA, T, NB = 0.1, 32, 201
TOL = 1e-9


# ---------------------------------------------------------------- models
def perturb(sp: dict, kind: str | None) -> dict:
    sp = dict(sp)
    clip = lambda v: float(min(0.98, max(0.02, v)))  # noqa: E731
    if kind == "persist_up":
        sp["t01"], sp["t10"] = clip(sp["t01"] * 0.5), clip(sp["t10"] * 0.5)
    elif kind == "persist_down":
        sp["t01"], sp["t10"] = clip(sp["t01"] * 2.0), clip(sp["t10"] * 2.0)
    elif kind in ("dep_weaker", "dep_stronger"):  # scale the strength of dependence, keep its sign and the stationary law
        rho = 1.0 - sp["t01"] - sp["t10"]
        rho = max(-0.96, min(0.96, rho * (0.5 if kind == "dep_weaker" else 2.0)))
        pi1 = sp["t01"] / (sp["t01"] + sp["t10"])
        sp["t01"], sp["t10"] = clip(pi1 * (1.0 - rho)), clip((1.0 - pi1) * (1.0 - rho))
    elif kind == "emit_shrink":
        sp["e0"], sp["e1"] = clip(0.5 + 0.6 * (sp["e0"] - 0.5)), clip(0.5 + 0.6 * (sp["e1"] - 0.5))
    elif kind == "emit_widen":
        sp["e0"], sp["e1"] = clip(0.5 + 1.4 * (sp["e0"] - 0.5)), clip(0.5 + 1.4 * (sp["e1"] - 0.5))
    return sp


class TrueMaps:
    """Exact one-step maps of the true chain at a scalar belief."""

    def __init__(self, sp: dict, b: float):
        e0, e1, t01, t10 = sp["e0"], sp["e1"], sp["t01"], sp["t10"]
        prop = lambda x: t01 * (1.0 - x) + (1.0 - t10) * x  # noqa: E731
        self.pos = e0 + (e1 - e0) * b
        self.p1, self.p0 = self.pos, 1.0 - self.pos
        self.bn = prop(b)
        self.b1 = prop(b * e1 / self.p1)
        self.b0 = prop(b * (1.0 - e1) / self.p0)


def solve(sp: dict, B: int, c: float, mode: str, alpha: float):
    cfg = RBDPConfig(T=T, B=B, t01=sp["t01"], t10=sp["t10"], e0=sp["e0"], e1=sp["e1"], prior1=sp["prior1"], c=c,
                     k=0.0, alpha=alpha, n_beta=NB, mode=mode, lattice_exact=True, compute_lower=False)
    s = _Solver(cfg)
    s._build_post()
    s._run_dp(lower=False, keep=True)
    ev = _Evaluator(s)
    lo, _ = s.root_indices()
    cost, rc, ri = ev.pre(1, B, lo, float(s.beta1))
    return dict(s=s, ev=ev, lo=lo, cost_plan=cost, risk_causal=rc, risk_iid=ri)


# ---------------------------------------------------------------- joint evaluation
class MisEval:
    """Expected cost under the true chain of a policy that acts on its planning beliefs."""

    def __init__(self, pol: dict, true_sp: dict):
        self.ev, self.s, self.cfg, self.tsp = pol["ev"], pol["s"], pol["s"].cfg, true_sp
        self.pre_c, self.post_c = {}, {}

    def post(self, t, a, n, b, bt):
        cfg = self.cfg
        if t > cfg.T:
            return 0.0
        key = (t, a, n, round(b, 12), round(bt, 12))
        if key in self.post_c:
            return self.post_c[key]
        mp = _Maps(self.s, np.array([b]))
        a2, q = self.ev._post_choice(t, a, n, mp)
        tm = TrueMaps(self.tsp, bt)
        val = (tm.pos if a2 == 0 else 1.0 - tm.pos) + cfg.c * q + cfg.k * (a2 != a)
        if t < cfg.T:
            if q:
                val += tm.p0 * self.post(t + 1, a2, n - 1, float(mp.b0[0]), tm.b0)
                val += tm.p1 * self.post(t + 1, a2, n - 1, float(mp.b1[0]), tm.b1)
            else:
                val += self.post(t + 1, a2, n, float(mp.bn[0]), tm.bn)
        self.post_c[key] = val
        return val

    def pre(self, t, n, j, b, bt):
        if t > self.cfg.T:
            return 0.0
        key = (t, n, j, round(b, 12), round(bt, 12))
        if key in self.pre_c:
            return self.pre_c[key]
        dec = self.ev._decide(t, n, b)
        va, vb = int(dec["pv"][j]), int(dec["nv"][j])
        if va == vb:
            out = self._vertex(t, n, va, b, bt, dec)
        else:
            lam = (j - va) / (vb - va)
            out = (1 - lam) * self._vertex(t, n, va, b, bt, dec) + lam * self._vertex(t, n, vb, b, bt, dec)
        self.pre_c[key] = out
        return out

    def _vertex(self, t, n, v, b, bt, dec):
        cfg, N = self.cfg, self.s.N
        mp = dec["mp"]
        tm = TrueMaps(self.tsp, bt)
        if v == N and dec["promote_n"]:
            q = 1 if dec["pq"] else 0
            val = cfg.k + 1.0 - tm.pos + cfg.c * q
            if t < cfg.T:
                if q:
                    val += tm.p0 * self.post(t + 1, 1, n - 1, float(mp.b0[0]), tm.b0)
                    val += tm.p1 * self.post(t + 1, 1, n - 1, float(mp.b1[0]), tm.b1)
                else:
                    val += self.post(t + 1, 1, n, float(mp.bn[0]), tm.bn)
            return val
        if dec["q"] is not None and bool(dec["q"][v]):
            i0 = int(dec["w0"][v])
            i1 = min(N, 2 * v - i0)
            return (tm.pos + cfg.c + tm.p0 * self.pre(t + 1, n - 1, i0, float(mp.b0[0]), tm.b0)
                    + tm.p1 * self.pre(t + 1, n - 1, i1, float(mp.b1[0]), tm.b1))
        return tm.pos + self.pre(t + 1, n, v, float(mp.bn[0]), tm.bn)


def true_cost(pol: dict, true_sp: dict, B: int) -> float:
    return MisEval(pol, true_sp).pre(1, B, pol["lo"], float(pol["s"].beta1), _beta1(true_sp))


def _beta1(sp: dict) -> float:
    return sp["t01"] * (1.0 - sp["prior1"]) + (1.0 - sp["t10"]) * sp["prior1"]


def never_cost(sp: dict) -> float:
    b, c0 = _beta1(sp), 0.0
    for _ in range(T):
        c0 += sp["e0"] + (sp["e1"] - sp["e0"]) * b
        b = sp["t01"] * (1.0 - b) + (1.0 - sp["t10"]) * b
    return c0


def farey(alpha, order=8):
    pts = sorted({Fraction(p, q) for q in range(1, order + 1) for p in range(1, q + 1)})
    return [alpha * float(f) for f in pts]


def p5r(plan_sp: dict, B: int, c: float):
    """Repaired i.i.d. planner, chosen by planning-model cost (as in run_phase9.p5r_plan)."""
    C0p = never_cost(plan_sp)
    s5 = solve(plan_sp, B, c, "iid", ALPHA)
    if s5["risk_causal"] <= ALPHA + TOL:
        return dict(kind="p5", pol=s5, a=1.0)
    a = ALPHA / s5["risk_causal"]
    mix_cost = a * s5["cost_plan"] + (1 - a) * C0p
    grid = farey(ALPHA)
    lo, hi, best = -1, len(grid) - 1, None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        s = solve(plan_sp, B, c, "iid", grid[mid])
        if s["risk_causal"] <= ALPHA + TOL:
            lo, best = mid, s
        else:
            hi = mid
    defl_cost = best["cost_plan"] if best else C0p
    if best is not None and defl_cost <= mix_cost:
        return dict(kind="deflated", pol=best, a=1.0, alpha_prime=grid[lo])
    return dict(kind="mixing", pol=s5, a=a)


# ---------------------------------------------------------------- driver
CHAINS = {
    "anti 2/3": dict(t01=2 / 3, t10=2 / 3, e0=0.1, e1=0.9, prior1=0.5),
    "anti 3/4": dict(t01=0.75, t10=0.75, e0=0.1, e1=0.9, prior1=0.5),
    "anti 9/10": dict(t01=0.9, t10=0.9, e0=0.1, e1=0.9, prior1=0.5),
    "asym": dict(t01=0.9, t10=2 / 3, e0=0.1, e1=0.9, prior1=0.5),
    "pers 1/4": dict(t01=0.25, t10=0.25, e0=0.1, e1=0.9, prior1=0.5),
}
MIS = ["persist_up", "persist_down", "emit_shrink", "emit_widen"]
BS, CS = [2, 3, 4], [0.0, 0.01]


def job(args):
    name, mis, B, c = args
    t0 = time.time()
    tsp = CHAINS[name]
    psp = perturb(tsp, mis)
    C0 = never_cost(tsp)
    oracle = solve(tsp, B, c, "causal", ALPHA)
    p7 = solve(psp, B, c, "causal", ALPHA)
    p5 = solve(psp, B, c, "iid", ALPHA)
    r = p5r(psp, B, c)
    c_p7, c_p5 = true_cost(p7, tsp, B), true_cost(p5, tsp, B)
    c_r = r["a"] * true_cost(r["pol"], tsp, B) + (1 - r["a"]) * C0
    return dict(chain=name, mis=mis, B=B, c=c, T=T, alpha=ALPHA, true=tsp, plan=psp, C0=C0,
                oracle=oracle["cost_plan"], P7=c_p7, P5r=c_r, P5=c_p5, P5r_kind=r["kind"],
                risk_P7=p7["risk_causal"], risk_P5r=r["a"] * r["pol"]["risk_causal"], risk_P5=p5["risk_causal"],
                secs=time.time() - t0)


if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    mis = sys.argv[2].split(",") if len(sys.argv) > 2 else MIS
    out = ROOT / f"docs/paper4_continuation/rbdp/results/{sys.argv[1]}.jsonl" if len(sys.argv) > 1 and sys.argv[1] != "smoke" else OUT
    jobs = [(n, m, B, c) for n in CHAINS for m in mis for B in BS for c in CS]
    if len(sys.argv) > 1 and sys.argv[1] == "smoke":
        for nm in ("anti 3/4", "asym"):
            for mode in ("causal", "iid"):
                pol = solve(CHAINS[nm], 3, 0.01, mode, ALPHA)  # self-check: true = planning model
                print(nm, mode, pol["cost_plan"], true_cost(pol, CHAINS[nm], 3))
        print(job(("anti 3/4", "persist_down", 2, 0.0)))
        raise SystemExit
    with Pool(4) as pool, open(out, "w") as fh:
        for o in pool.imap_unordered(job, jobs):
            fh.write(json.dumps(o) + "\n")
            fh.flush()
            v = o["C0"] - o["oracle"]
            print(f"{o['chain']:9s} {o['mis']:12s} B={o['B']} c={o['c']} share P7={(o['C0']-o['P7'])/v if v>1e-12 else float('nan'):.3f} "
                  f"P5r={(o['C0']-o['P5r'])/v if v>1e-12 else float('nan'):.3f} riskP5={o['risk_P5']/ALPHA:.2f} {o['secs']:.0f}s",
                  flush=True)
