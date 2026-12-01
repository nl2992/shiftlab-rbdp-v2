"""WP3 held-out ablation: evidence-constrained RB-DP on the Phase 13 replay windows.

Stage A (this file): per dataset and configuration, RB-DP under each evidence rule (U, E1, W1, M2, LW, G), the repaired
i.i.d. planner P5r under U, E1 and LW, and the calibrated mSPRT P8c (its statistic equals 1 before any label; masked by
the rule). Same windows, seeds, costs (c = 0.01, k = 0) and belief grid (n_beta = 201) as the Phase 13 replay. No Stage 4
file is run or rewritten; the unrestricted RB-DP row is checked against the stored one when summarising.
Rule G is frozen at the fixed-bet e-process with bet 1/2 and threshold 2 (risk_budget_dp_evidence.eprocess_gate defaults).
Output: results/evidence_ablation/stageA.jsonl. Usage: ablation.py [--workers=4] [--configs=0,1,...]
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "real_data"))
sys.path.insert(0, str(HERE.parents[3] / "src"))
import run_phase8 as p8  # noqa: E402
import run_phase9 as p9  # noqa: E402
import run_phase11_msprt as p11  # noqa: E402
from iidlib import Chain, Post, cost as pol_cost, risks  # noqa: E402
from shiftlab.paper4 import risk_budget_dp_evidence as E  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig  # noqa: E402

RES = HERE.parents[3] / "docs/paper4_continuation/rbdp/results/evidence_ablation"
OUT = RES / "stageA.jsonl"
CONFIGS = [(32, 4, 0.1), (64, 6, 0.1), (64, 6, 0.05), (128, 6, 0.1), (128, 6, 0.05), (128, 8, 0.1), (128, 8, 0.05)]
CQ, KSW, TOL, SEED = 0.01, 0.0, 1e-12, p8.SEED


def windows(cid, T):
    d, n = next((dd, nn) for c, dd, nn in p8.dataset_list() if c == cid)
    _, re_ = p8.split_episodes(p8.episodes_of(d, n))
    return [e[i * T:(i + 1) * T] for e in re_ for i in range(len(e) // T)]


class Masked:
    """A count-based gate whose promotion is blocked unless the evidence rule holds (state = (inner state, z))."""

    def __init__(self, pol, rule, B):
        self.pol, self.rule, self.B, self.s0 = pol, rule, B, (pol.s0, rule.init)

    def act(self, t, n, s):
        pi, kap = self.pol.act(t, n, s[0])
        return (pi if self.rule.allow(s[1], self.B - n) else 0.0), kap

    def step(self, s, t, n, ev):
        return (self.pol.step(s[0], t, n, ev), s[1] if ev == "n" else self.rule.step(s[1], int(ev)))


class Runner(p8.Setup):
    def __init__(self, sp, T, B, alpha):  # does not call the parent constructor
        self.ch = Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B, CQ, KSW)
        self.alpha, self.T, self.B, self.c, self.k = alpha, T, B, CQ, KSW
        self.C0 = self.ch.C0()
        self._pc, self._pm, self.exact, self.run_of = {}, {}, {}, {}
        sys.setrecursionlimit(200000)

    def cfg(self, alpha, mode):
        ch = self.ch
        return RBDPConfig(T=self.T, B=self.B, t01=ch.t01, t10=ch.t10, e0=ch.e0, e1=ch.e1, prior1=ch.prior1, c=CQ, k=KSW,
                          alpha=alpha, n_beta=201, mode=mode, lattice_exact=True, compute_lower=False)

    def solve(self, rule, alpha, mode):
        s, ev, lo, tab = E.build(self.cfg(alpha, mode), rule)
        U, rc, ri, free = ev.pre_z(1, self.B, lo, float(s.beta1), s.rule.init)
        return (s, ev, lo), dict(cost=U, L=s.root_value_sparse(tab, lo), risk_causal=rc, risk_iid=ri, p_free=free)

    def run_ev(self, sol, xs, rng):
        """(cost, promoted, labels released before the first promotion or None, latest label)."""
        s, ev, lo = sol
        t, n, b, j, z, cst, last = 1, self.B, float(s.beta1), lo, s.rule.init, 0.0, None
        while t <= self.T:
            dec = ev._decide_z(t, n, b, z)
            va, vb = int(dec["pv"][j]), int(dec["nv"][j])
            v = va if va == vb else (vb if rng.random() < (j - va) / (vb - va) else va)
            x = xs[t - 1]
            if v == s.N and dec["promote_n"]:
                return cst + self.promote(ev, t, n, b, xs), True, self.B - n, last
            m = dec["mp"]
            if dec["q"] is not None and bool(dec["q"][v]):
                i0 = int(dec["w0"][v])
                i1 = min(s.N, 2 * v - i0)
                cst += x + self.c
                n -= 1
                last, z = x, s.rule.step(z, x)
                b, j = (float(m.b1[0]), i1) if x else (float(m.b0[0]), i0)
            else:
                cst += x
                b, j = float(m.bn[0]), v
            t += 1
        return cst, False, None, last

    def add_rbdp(self, name):
        sol, ex = self.solve(E.RULES[name](), self.alpha, "causal")
        self.exact[f"RBDP-{name}"] = ex
        self.run_of[f"RBDP-{name}"] = lambda xs, seed, sol=sol: self.run_ev(sol, xs, np.random.default_rng(seed))

    def add_p5r(self, name):
        """P5r as in run_phase9.p5r_plan, with the i.i.d.-mode evidence solver in place of the dense one."""
        cache = {}

        def S(al):
            if al not in cache:
                cache[al] = self.solve(E.RULES[name](), al, "iid")
            return cache[al]

        al = self.alpha
        sol5, s5 = S(al)
        rc5 = s5["risk_causal"]
        a = min(1.0, al / rc5) if rc5 > 0 else 1.0
        mix = a * s5["cost"] + (1 - a) * self.C0
        grid = [g for g, _ in p9.farey_grid(al)]
        grid[-1] = al
        sd = None
        if rc5 <= al + p9.TOL_RISK:
            sd = (sol5, s5)
        else:
            lo, hi = -1, len(grid) - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                r = S(grid[mid])
                if r[1]["risk_causal"] <= al + p9.TOL_RISK:
                    lo, sd = mid, r
                else:
                    hi = mid
        dc = sd[1]["cost"] if sd else self.C0
        nm = f"P5r-{name}"
        if dc <= mix:
            self.exact[nm] = dict(cost=dc, risk_causal=sd[1]["risk_causal"] if sd else 0.0, choice="deflated")
            if sd is None:
                self.run_of[nm] = lambda xs, seed: (float(sum(xs[: self.T])), False, None, None)
            else:
                self.run_of[nm] = lambda xs, seed, sol=sd[0]: self.run_ev(sol, xs, np.random.default_rng(seed))
        else:
            self.exact[nm] = dict(cost=mix, risk_causal=a * rc5, choice="mixing", a=a)

            def go(xs, seed, sol=sol5, a=a):
                rng = np.random.default_rng(seed)
                if rng.random() >= a:
                    return float(sum(xs[: self.T])), False, None, None
                return self.run_ev(sol, xs, rng)
            self.run_of[nm] = go

    def add_msprt(self, name):
        """Calibrated mSPRT (cheapest member of the threshold path by fitted-model cost), masked by the rule."""
        ch, al, B = self.ch, self.alpha, self.B
        if not hasattr(self, "post"):
            self.post = Post(ch)
        rule = E.RULES[name]()
        mk = lambda tau, th: Masked(p11.P8Msprt(ch, tau, th), rule, B)  # noqa: E731
        best = None
        for tau in p11.levels(ch):
            r0, r1 = risks(mk(tau, 0.0), ch)[1], risks(mk(tau, 1.0), ch)[1]
            if r0 > al + TOL:
                continue
            th = 1.0
            if r1 > al + TOL:
                lo, hi = 0.0, 1.0
                for _ in range(60):
                    mid = 0.5 * (lo + hi)
                    lo, hi = (mid, hi) if risks(mk(tau, mid), ch)[1] <= al else (lo, mid)
                th = lo
            pol = mk(tau, th)
            c_ = pol_cost(pol, ch, self.post)
            if best is None or c_ < best[0] - 1e-13:
                best = (c_, pol, tau, th)
        nm = f"P8c-{name}"
        if best is None:
            self.exact[nm] = dict(cost=self.C0, risk_causal=0.0)
            self.run_of[nm] = lambda xs, seed: (float(sum(xs[: self.T])), False, None, None)
            return
        c_, pol, tau, th = best
        self.exact[nm] = dict(cost=c_, risk_causal=risks(pol, ch)[1], tau=tau, theta=th)
        self.run_of[nm] = lambda xs, seed, pol=pol: (*self.run_baseline(pol, xs, np.random.default_rng(seed)), None, None)


def one(task):
    rec, (T, B, alpha) = task
    t0 = time.perf_counter()
    W = windows(rec["id"], T)
    out = dict(id=rec["id"], T=T, B=B, alpha=alpha, n_windows=len(W))
    if not W:
        out["status"] = "no full window"
        return out
    R = Runner(rec["solver_params"], T, B, alpha)
    jobs = [(R.add_rbdp, n) for n in E.RULES] + [(R.add_p5r, n) for n in ("U", "E1", "LW")] + [(R.add_msprt, n) for n in E.RULES]
    cost, prom, info = {}, {}, {}
    for add, name in jobs:  # one policy in memory at a time
        before = set(R.run_of)
        add(name)
        (nm,) = set(R.run_of) - before
        res = [R.run_of[nm]([int(v) for v in xs], SEED + w) for w, xs in enumerate(W)]
        cost[nm] = [float(r[0]) for r in res]
        prom[nm] = [bool(r[1]) for r in res]
        if nm.startswith("RBDP"):
            info[nm] = dict(free=sum(1 for r in res if r[1] and r[2] == 0), after_loss=sum(1 for r in res if r[1] and r[3] == 0),
                            promoted=sum(prom[nm]))
        R.run_of[nm] = None
        R._pc, R._pm = {}, {}
    out.update(status="replayed", C0=R.C0, exact=R.exact, cost=cost, promoted=prom, info=info, secs=time.perf_counter() - t0)
    return out


if __name__ == "__main__":
    w = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 4))
    idx = [int(x) for x in next((a.split("=")[1] for a in sys.argv if a.startswith("--configs=")), "0,1,2,3,4,5,6").split(",")]
    done = {(r["id"], r["T"], r["B"], r["alpha"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    ids = {json.loads(line)["id"] for line in open(p8.REPLAY)}
    recs = [r for r in p9.census_ok() if r["id"] in ids]
    if "--time" in sys.argv:
        r = one((recs[10], CONFIGS[idx[0]]))
        print(r["id"], r["status"], r.get("secs"), {k: (round(v["cost"], 4), round(v["risk_causal"], 5)) for k, v in r.get("exact", {}).items()})
        sys.exit()
    tasks = [(r, CONFIGS[i]) for i in idx for r in recs if (r["id"], *CONFIGS[i]) not in done]
    print(len(tasks), "tasks", flush=True)
    with mp.Pool(w, maxtasksperchild=2) as pool, open(OUT, "a") as fh:
        for r in pool.imap(one, tasks):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(time.strftime("%H:%M:%S"), r["id"], r["T"], r["B"], r["alpha"], r["status"], r["n_windows"], "%.0fs" % r.get("secs", 0), flush=True)
