"""Item 3.2c: do the 12-digit belief keys, the 1e-12 e-process tolerance or the 1e-12 hull tolerance change any decision?

Families: S (the 200 solver cells of 3.2b), Y (symmetric chains, prior 1/2: many exact ties), F (fast mixing: beliefs from different
histories come within 1e-12 of one another), N (near-absorbing), X (extreme emissions), P (fitted chains at T = 32, B = 4; no labels
are read). Each cell is solved once; the policy is extracted with keys of 12 digits (shipped), 14 digits and exact keys, and walked
jointly on the tree of the exact-key policy. Risk of the executed policy is computed in exact fractions.
Usage: edges.py FAMILIES (e.g. SYFNX P). Output: results/evidence_work/edges.jsonl
"""
import builtins
import json
import random
import sys
import time
from collections import defaultdict
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(HERE), str(HERE.parent / "real_data"), str(ROOT / "src")]
import numpy as np  # noqa: E402
from check_cap import wait_for_memory  # noqa: E402
from stress import informative  # noqa: E402
from shiftlab.paper4 import risk_budget_dp_evidence as E  # noqa: E402
from shiftlab.paper4 import risk_budget_dp_fast as F  # noqa: E402
from shiftlab.paper4 import risk_budget_dp_sparse as S  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig  # noqa: E402

OUT = ROOT / "docs/paper4_continuation/rbdp/results/evidence_work/edges.jsonl"
CAP = 400_000  # states in a walk before the cell is recorded as too large for exact keys


def keys(digits):
    """Make the belief-key rounding of the three modules use ``digits`` (None: no rounding)."""
    def rnd(x, d=None):
        if d is None:
            return builtins.round(x)
        return x if digits is None else builtins.round(x, digits)
    for m in (E, F, S):
        m.round = rnd


class Big(Exception):
    pass


def evaluate(s, lo, digits):
    keys(digits)
    ev = E.EvidenceEvaluator(s)
    out = ev.pre_z(1, s.cfg.B, lo, float(s.beta1), s.rule.init)
    if len(ev.pre_cache) > CAP:
        raise Big
    return ev, out


def dec_at(ev, s, t, n, j, b, z):
    """What the policy does at (t, n, j, b, z): tuple of (vertex, weight, action, i0)."""
    d = ev._decide_z(t, n, b, z)
    va, vb = int(d["pv"][j]), int(d["nv"][j])
    acts = []
    for v in {va, vb}:
        if v == s.N and d["promote_n"]:
            acts.append((v, "P", 0))
        elif d["q"] is not None and bool(d["q"][v]):
            acts.append((v, "Q", int(d["w0"][v])))
        else:
            acts.append((v, "W", 0))
    return d, va, vb, sorted(acts)


def walk(s, evx, others, lo, digits_other):
    """Joint walk on the exact-key tree: decision differences with each other evaluator, exact-fraction risk, near-collisions."""
    B, T, N = s.cfg.B, s.cfg.T, s.N
    memo, diff, groups = {}, [0] * len(others), defaultdict(set)
    nodes = 0

    def rec(t, n, j, b, z):
        nonlocal nodes
        if t > T:
            return Fr(0)
        k = (t, n, j, b, z)
        if k in memo:
            return memo[k]
        nodes += 1
        if nodes > CAP:
            raise Big
        groups[(t, n, z, builtins.round(b, 12))].add(b)
        keys(None)
        d, va, vb, acts = dec_at(evx, s, t, n, j, b, z)
        for i, ev in enumerate(others):
            keys(digits_other[i])
            diff[i] += (va, vb, acts) != dec_at(ev, s, t, n, j, b, z)[1:]
        keys(None)
        mp, tot = d["mp"], Fr(0)
        for v, a, i0 in acts:
            w = Fr(1) if va == vb else Fr(vb - j, vb - va) if v == va else Fr(j - va, vb - va)
            if a == "P":
                assert s.rule.allow(z, B - n)
                r = Fr(1)
            elif a == "Q":
                i1 = min(N, 2 * v - i0)
                r0 = rec(t + 1, n - 1, i0, float(mp.b0[0]), s.rule.step(z, 0))
                r1 = rec(t + 1, n - 1, i1, float(mp.b1[0]), s.rule.step(z, 1))
                r = max(r0, (r0 + r1) / 2) if s.cfg.mode == "causal" else (r0 + r1) / 2
            else:
                r = rec(t + 1, n, v, float(mp.bn[0]), z)
            tot += w * r
        memo[k] = tot
        return tot

    R = rec(1, B, lo, float(s.beta1), s.rule.init)
    col = [max(g) - min(g) for g in groups.values() if len(g) > 1]
    return R, nodes, diff, len(col), max(col, default=0.0)


def cell(cfg, rule, al, planted=False):
    keys(12)
    s = E.EvidenceSolver(cfg, rule)
    s._build_post()
    res = {}
    for tol in (1e-12, 0.0, 1e-14):
        S._TOL = tol
        tab = s._run_dp()
        lo = s.root_indices()[0]
        res[tol] = s.root_value_sparse(tab, lo)
    S._TOL = 1e-12
    tab = s._run_dp()
    sys.setrecursionlimit(300_000)
    row = dict(L=res[1e-12], dL_tol0=res[0.0] - res[1e-12], dL_tol14=res[1e-14] - res[1e-12], N=s.N, lo=lo, alpha_exact=Fr(lo, s.N) == al)
    try:
        ev12, u12 = evaluate(s, lo, 12)
        ev14, u14 = evaluate(s, lo, 14)
        evx, ux = evaluate(s, lo, None)
        oth, dig = [ev12, ev14], [12, 14]
        if planted:
            ev3, u3 = evaluate(s, lo, 3)
            oth.append(ev3)
            dig.append(3)
            row["planted_dU"] = u3[0] - ux[0]
        R, nodes, diff, ncol, gap = walk(s, evx, oth, lo, dig)
    except Big:
        row["big"] = True
        return row
    adaptive = s.cfg.mode == "causal"
    row.update(U12=u12[0], U14=u14[0], Ux=ux[0], risk12=u12[1 if adaptive else 2], riskx_fraction=str(R), risk_ok=R <= Fr(lo, s.N), nodes=nodes,
               dec_diff_12=diff[0], dec_diff_14=diff[1], dec_diff_planted=diff[2] if planted else None, collisions=ncol, max_gap=gap)
    return row


def cells(fam):
    if fam == "S":
        for seed in range(200):
            I = informative(seed, True)
            cfg = dict(T=I["T"], B=I["B"], t01=float(I["A"][0][1]), t10=float(I["A"][1][0]), e0=float(I["e"][0]), e1=float(I["e"][1]), prior1=float(I["prior"][1]),
                       c=float(I["c"]), k=float(I["k"]), alpha=float(I["alpha"]), n_beta=5 if seed % 2 else 201, mode=I["mode"])
            yield seed, cfg, E.EvidenceRule("R", 0, lambda z, y, I=I: I["step"][z][int(y)], lambda z, u, I=I: (z, u) in I["allow"]), I["alpha"]
        return
    r = random.Random(f"edge{fam}")
    if fam == "P":
        import run_phase8 as p8
        import run_phase9 as p9
        for i, rec in enumerate(p9.census_ok()[:100:10]):
            q = rec["solver_params"]
            for rule in ("U", "W1", "G"):
                yield f"{rec['id']}/{rule}", dict(T=32, B=4, **{k: q[k] for k in ("t01", "t10", "e0", "e1", "prior1")}, c=p8.C_Q, k=p8.K_SW, alpha=0.1, n_beta=201, mode="causal"), E.RULES[rule](), Fr(1, 10)
        return
    for i in range(48):
        T = r.choice([12, 18, 24]) if fam != "X" else r.choice([10, 14])
        a, b = r.uniform(.05, .95), r.uniform(.05, .95)
        e0, e1 = r.uniform(.1, .45), r.uniform(.55, .9)
        if fam == "Y":
            a = b = r.choice([.6, .75, .9, .99, .25, .1])
            e0 = r.choice([.1, .25, .4])
            e1 = 1 - e0
        if fam == "F":
            a = r.choice([.2, .5, .7])
            b = min(.99, 1 - a - r.choice([-1, 1]) * r.choice([.02, .1, .25]))
        if fam == "N":
            a, b = r.choice([1e-3, 1e-2, 1e-6]), r.choice([1e-3, 2e-2, 1e-9])
        if fam == "X":
            e0, e1 = r.choice([1e-9, 1e-4, .02]), 1 - r.choice([1e-9, 1e-4, .02])
        al = r.choice([Fr(1, 20), Fr(1, 10), Fr(1, 7), Fr(1, 2)])
        rule = list(E.RULES)[i % 6]
        yield i, dict(T=T, B=3, t01=a, t10=b, e0=e0, e1=e1, prior1=.5 if fam == "Y" else r.uniform(.1, .9), c=r.choice([0., .01]), k=r.choice([0., .05]), alpha=float(al),
                      n_beta=101, mode="causal" if i % 4 else "iid"), E.RULES[rule](), al


if __name__ == "__main__":
    done = {(x["fam"], str(x["id"])) for x in map(json.loads, open(OUT))} if OUT.exists() else set()
    for fam in sys.argv[1]:
        for cid, kw, rule, al in cells(fam):
            if (fam, str(cid)) in done:
                continue
            wait_for_memory()
            t = time.time()
            row = cell(RBDPConfig(**kw, lattice_exact=True, compute_lower=False), rule, al, planted=True)
            row.update(fam=fam, id=cid, rule=rule.name, T=kw["T"], B=kw["B"], mode=kw["mode"], sec=time.time() - t)
            open(OUT, "a").write(json.dumps(row) + "\n")
    print("done")
