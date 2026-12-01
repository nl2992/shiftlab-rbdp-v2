"""Item 3.2b: falsification of Theorem evlattice. Fixed strata, every drawn cell is kept.

R random instances (check_cap.inst, new seeds), I informative chains with small alpha (so savings, the cap and the rule matter), S the
same at q = 1/2 and two regimes for the solver, D degenerate cases. Each cell: exact DP against the LP, kinks against L_n. S cells
also: L <= V* <= U on belief grids of 5 or 201 points, and the extracted policy executed on its whole tree by code of its own
(rule at every promotion, adaptive or i.i.d. risk, cost). Usage: stress.py R I S D. Output: results/evidence_work/stress.jsonl
"""
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(HERE), str(ROOT / "src")]
from check_cap import CAPS, inst, wait_for_memory  # noqa: E402
from exact_cap import ExactDP, lp_value, off_lattice  # noqa: E402

OUT = ROOT / "docs/paper4_continuation/rbdp/results/evidence_work/stress.jsonl"


def informative(seed, solver=False):
    r = random.Random(f"I{seed}{solver}")
    K = 2 if solver else r.choice([2, 2, 3, 4])
    T, B = r.choice([4, 5, 6] if K == 2 else [4, 5]), r.choice([1, 2, 2, 3])
    eta = r.choice([Fr(1, 20), Fr(1, 10), Fr(1, 4), Fr(3, 4), Fr(9, 10), Fr(19, 20)])
    jit = lambda: max(Fr(1, 20), min(Fr(19, 20), eta + Fr(r.randint(-2, 2), 40)))  # noqa: E731
    if K == 2:
        a, b = jit(), jit()
        A = [(1 - a, a), (b, 1 - b)]
    else:
        A = [tuple(jit() if j == (i + 1) % K else Fr(0) for j in range(K)) for i in range(K)]
        A = [tuple(1 - sum(row) if j == i else row[j] for j in range(K)) for i, row in enumerate(A)]
    lo, hi = Fr(r.randint(1, 5), 20), Fr(r.randint(14, 19), 20)
    e = [lo, hi] if K == 2 else [lo] + [Fr(r.randint(6, 14), 20) for _ in range(K - 2)] + [hi]
    nz = r.randint(2, 8)
    step = [[r.randrange(nz) for _ in range(2)] for _ in range(nz)]
    dens = r.choice([0.3, 0.6, 0.9, 1.0])
    allow = {(z, m) for z in range(nz) for m in range(B + 1) if r.random() < dens}
    if r.random() < 0.3:  # named rules: no promotion before a win / before any label
        step, nz = [[0, 1], [1, 1]], 2
        allow = {(1, m) for m in range(B + 1)} if r.random() < 0.5 else {(z, m) for z in (0, 1) for m in range(1, B + 1)}
    al = Fr(r.randint(1, 12), r.choice([40, 41, 47, 60]))
    return dict(K=K, A=A, e=e, prior=tuple(Fr(1, K) for _ in range(K)), c=r.choice([Fr(0), Fr(0), Fr(1, 200)]), k=r.choice([Fr(0), Fr(0), Fr(1, 50)]), T=T, B=B,
                q=Fr(1, 2) if solver else CAPS[seed % 5], alpha=al, mode="causal" if r.random() < 0.8 else "iid", step=step, allow=allow)


def degenerate(seed):
    I = informative(seed + 50_000)
    k = seed % 6
    if k == 0:
        I["B"], I["allow"] = 0, {(z, 0) for z in range(len(I["step"]))}
    if k == 1:
        I["allow"] = set()
    if k == 2:
        I["e"] = [Fr(0)] + list(I["e"][1:-1]) + [Fr(1)]
    if k == 3:
        I["alpha"] = Fr(0)
    if k == 4:
        I["alpha"] = Fr(1)
    if k == 5:
        I["prior"] = tuple(Fr(int(i == 0)) for i in range(I["K"]))
        I["A"] = [tuple(Fr(int(j == (i + 1) % I["K"])) for j in range(I["K"])) for i in range(I["K"])]
    return I


def run_solver(I, G):
    """Certified bounds, and the executed policy re-evaluated on its whole tree with exact-belief costs."""
    from shiftlab.paper4 import risk_budget_dp_evidence as E
    from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig
    cfg = RBDPConfig(T=I["T"], B=I["B"], t01=float(I["A"][0][1]), t10=float(I["A"][1][0]), e0=float(I["e"][0]), e1=float(I["e"][1]), prior1=float(I["prior"][1]),
                     c=float(I["c"]), k=float(I["k"]), alpha=float(I["alpha"]), n_beta=G, mode=I["mode"], lattice_exact=True, compute_lower=False)
    rule = E.EvidenceRule("R", 0, lambda z, y: I["step"][z][int(y)], lambda z, used: (z, used) in I["allow"])
    s, ev, lo, tab = E.build(cfg, rule)
    U, rc, ri, _ = ev.pre_z(1, I["B"], lo, float(s.beta1), 0)
    L = s.root_value_sparse(tab, lo)
    dp = ExactDP(I)  # exact beliefs and post-promotion costs for the re-evaluation
    bad = [0, 0]

    def walk(t, n, j, b, z, ex):
        if t > I["T"]:
            return 0.0, 0.0
        d = ev._decide_z(t, n, b, z)
        va, vb = int(d["pv"][j]), int(d["nv"][j])
        parts = [(va, 1.0)] if va == vb else [(va, (vb - j) / (vb - va)), (vb, (j - va) / (vb - va))]
        C = R = 0.0
        for v, w in parts:
            p = float(dp.pos(ex))
            if v == s.N and d["promote_n"]:
                bad[0] += (z, I["B"] - n) not in I["allow"]
                bad[1] += 1
                c_, r_ = float(I["k"] + dp.stay(t, 1, n, ex)), 1.0
            elif d["q"] is not None and bool(d["q"][v]):
                i0 = int(d["w0"][v])
                i1 = min(s.N, 2 * v - i0)
                m = d["mp"]
                c0, r0 = walk(t + 1, n - 1, i0, float(m.b0[0]), I["step"][z][0], dp.post(ex, 0))
                c1, r1 = walk(t + 1, n - 1, i1, float(m.b1[0]), I["step"][z][1], dp.post(ex, 1))
                c_ = p + float(I["c"]) + (1 - p) * c0 + p * c1
                r_ = max(r0, 0.5 * (r0 + r1)) if I["mode"] == "causal" else 0.5 * (r0 + r1)
            else:
                c1, r_ = walk(t + 1, n, v, float(d["mp"].bn[0]), z, dp.prop(ex))
                c_ = p + c1
            C += w * c_
            R += w * r_
        return C, R

    C, R = walk(1, I["B"], lo, float(s.beta1), 0, dp.prop(tuple(I["prior"])))
    return dict(G=G, L=L, U=U, risk=rc if I["mode"] == "causal" else ri, walk_cost=C, walk_risk=R, violations=bad[0], promotions=bad[1])


if __name__ == "__main__":
    nR, nI, nS, nD = (int(x) for x in sys.argv[1:5])
    done = {(r["kind"], r["seed"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    todo = [("R", s) for s in range(nR)] + [("I", s) for s in range(nI)] + [("S", s) for s in range(nS)] + [("D", s) for s in range(nD)]
    for kind, seed in todo:
        if (kind, seed) in done:
            continue
        wait_for_memory()
        I = inst(100_000 + seed) if kind == "R" else informative(seed, kind == "S") if kind in "IS" else degenerate(seed)
        d = ExactDP(I)
        v = d.value()
        every = {(z, m) for z in range(len(I["step"])) for m in range(I["B"] + 1)}
        val = lambda **kw: ExactDP({**I, **kw}).value()  # noqa: E731
        row = dict(kind=kind, seed=seed, K=I["K"], T=I["T"], B=I["B"], q=str(I["q"]), alpha=str(I["alpha"]), mode=I["mode"], nz=len(I["step"]), value=float(v),
                   lp=lp_value(I), rows=len(d.rows), off=off_lattice(d), kinks=sum(max(0, len(h) - 2) for _, h in d.rows), saves=bool(v < val(allow=set())),
                   rule_binds=bool(val(allow=every) < v), cap_binds=bool(val(mode="iid") < val(mode="causal")), states=len({k[3] for k in d.W}))
        row["diff"] = row["value"] - row["lp"]
        if kind == "S":
            row["solver"] = run_solver(I, 5 if seed % 2 else 201)
        with open(OUT, "a") as fh:
            fh.write(json.dumps(row) + "\n")
    print("done")
