"""Phase 13 Stage 5: comparators and RB-DP under a misspecified planning chain, and with a positive switching cost.

For every panel chain (the fitted two-state HMM is taken as the truth), T = 32, B = 4, alpha = 0.1, c = 0.01:
  mis in {dep_weaker, dep_stronger, emit_shrink, emit_widen} (as in the paper's Appendix app:misspec), k = 0: every
      policy (RB-DP and the 21 calibrated comparator variants) is planned and calibrated on the perturbed chain and its
      expected cost is evaluated exactly on the true chain by a joint recursion over (planning belief, true belief);
      the post-promotion controller is the planning chain's, evaluated on the truth. Worst-case adaptive risk does not
      depend on the alternative, so the planning-model risk is the deployed risk.
  mis = none, k = 0.1: correctly specified, positive switching cost (RB-DP re-solved with k; comparators share its
      post-promotion controller).
'BEST' = the safe comparator variant with the lowest planning-model cost (no use of the true chain).
Output: results/phase13/stage5.jsonl (resume-safe).
Usage: uv run --no-sync python scripts/paper4_continuation/rbdp/phase13/stage5.py [--workers=7]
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
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "misspec"))
import comparators as C  # noqa: E402
import run_phase13 as R  # noqa: E402
from run_misspec import MisEval, TrueMaps, perturb  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig, _Evaluator, _Maps, _Solver  # noqa: E402

OUT = R.RES / "stage5.jsonl"
T, B, ALPHA, CQ = 32, 4, 0.1, 0.01
CONDS = [("dep_weaker", 0.0), ("dep_stronger", 0.0), ("emit_shrink", 0.0), ("emit_widen", 0.0), ("none", 0.1)]
TOL = 1e-12


def chain_of(sp, k):
    return C.Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B, CQ, k)


def p7_policy(sp, k):
    cfg = RBDPConfig(T=T, B=B, t01=sp["t01"], t10=sp["t10"], e0=sp["e0"], e1=sp["e1"], prior1=sp["prior1"], c=CQ, k=k,
                     alpha=ALPHA, n_beta=201, mode="causal", lattice_exact=True, compute_lower=False)
    s = _Solver(cfg)
    s._build_post()
    s._run_dp(lower=False, keep=True)
    ev = _Evaluator(s)
    lo, _ = s.root_indices()
    cst, rc, ri = ev.pre(1, B, lo, float(s.beta1))
    return dict(s=s, ev=ev, lo=lo, cost_plan=cst, risk_causal=rc, risk_iid=ri)


def true_cost_comparator(pol, a, plan_post, true_sp, C0_true):
    """Exact true-chain cost of comparator `pol` (planned on plan_post's chain), activated with probability a."""
    me = MisEval({"ev": plan_post.ev, "s": plan_post.s}, true_sp)
    cfg = plan_post.s.cfg
    memo = {}

    def promote(t, n, b, bt):
        mp_ = _Maps(plan_post.s, np.array([b]))
        _, pq = plan_post.s._promote_cost(n, mp_, plan_post.s.J[t + 1])
        q = 1 if bool(pq[0]) else 0
        tm = TrueMaps(true_sp, bt)
        val = cfg.k + 1.0 - tm.pos + cfg.c * q
        if t < cfg.T:
            if q:
                val += tm.p0 * me.post(t + 1, 1, n - 1, float(mp_.b0[0]), tm.b0) + tm.p1 * me.post(t + 1, 1, n - 1, float(mp_.b1[0]), tm.b1)
            else:
                val += me.post(t + 1, 1, n, float(mp_.bn[0]), tm.bn)
        return val

    def Cf(t, n, s, bt):
        if t > T:
            return 0.0
        key = (t, n, s, round(bt, 12))
        hit = memo.get(key)
        if hit is not None:
            return hit
        pi, kap = pol.act(t, n, s)
        val = pi * promote(t, n, s[0], bt) if pi > 0 else 0.0
        if pi < 1:
            tm = TrueMaps(true_sp, bt)
            rest = tm.pos
            if kap < 1:
                rest += (1 - kap) * Cf(t + 1, n, pol.step(s, t, n, "n"), tm.bn)
            if kap > 0:
                rest += kap * (CQ + tm.p0 * Cf(t + 1, n - 1, pol.step(s, t, n, 0), tm.b0)
                               + tm.p1 * Cf(t + 1, n - 1, pol.step(s, t, n, 1), tm.b1))
            val += (1 - pi) * rest
        memo[key] = val
        return val

    bt1 = true_sp["t01"] * (1 - true_sp["prior1"]) + (1 - true_sp["t10"]) * true_sp["prior1"]
    return a * Cf(1, B, pol.s0, bt1) + (1 - a) * C0_true


def one(task):
    chain, mis, k = task
    t0 = time.perf_counter()
    tsp = chain["solver_params"]
    psp = tsp if mis == "none" else perturb(tsp, mis)
    ch_t, ch_p = chain_of(tsp, k), chain_of(psp, k)
    C0 = ch_t.C0()
    # RB-DP: oracle (planned on truth) and planned on the perturbed chain
    orc = p7_policy(tsp, k)
    pl = orc if mis == "none" else p7_policy(psp, k)
    p7_true = pl["cost_plan"] if mis == "none" else MisEval(pl, tsp).pre(1, B, pl["lo"], float(pl["s"].beta1), float(orc["s"].beta1))
    # comparators planned on the perturbed chain
    post_p = C.Post(ch_p)
    v, pols = R.variants(ch_p, post_p, ALPHA, keep_policies=True)
    out = {}
    for nm, rec in v.items():
        if not nm.endswith("/cal"):
            continue
        pol, a = pols[nm]
        tc = rec["cost"] if mis == "none" else true_cost_comparator(pol, a, post_p, tsp, C0)
        out[nm] = dict(cost_plan=rec["cost"], cost_true=tc, risk_causal=rec["risk_causal"])
    safe = {nm: r["cost_plan"] for nm, r in out.items() if r["risk_causal"] <= ALPHA + TOL}
    best = min(safe, key=safe.get)
    return dict(chain_id=chain["id"], mis=mis, k=k, C0=C0, oracle_cost=orc["cost_plan"], p7_cost_true=p7_true,
                p7_risk_causal=pl["risk_causal"], variants=out, best=best, best_cost_true=out[best]["cost_true"],
                wall_s=time.perf_counter() - t0)


if __name__ == "__main__":
    w = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 7))
    done = {(r["chain_id"], r["mis"], r["k"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    tasks = [(c, m, k) for c in R.all_chains() for m, k in CONDS if (c["id"], m, k) not in done]
    R.log("stage5:", len(tasks), "tasks")
    with mp.Pool(w, maxtasksperchild=4) as pool, open(OUT, "a") as fh:
        for n, r in enumerate(pool.imap_unordered(one, tasks), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            R.log("stage5", n, "/", len(tasks), r["chain_id"], r["mis"], r["k"], "BEST-P7 %.3e" % (r["best_cost_true"] - r["p7_cost_true"]),
                  "%.0fs" % r["wall_s"])
