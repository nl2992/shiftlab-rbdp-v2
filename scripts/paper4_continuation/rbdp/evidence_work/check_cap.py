"""Item 3.2a pilot: exact-fraction DP against the LP at caps 1/3, 2/5, 1/2, 3/5, 3/4, and against the solver's [L, U] at q = 1/2.
Usage: check_cap.py [n]. Output: results/evidence_work/check_cap.jsonl (one row per cell; failures are kept)."""
import json
import random
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import psutil

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(HERE), str(ROOT / "src")]
from exact_cap import ExactDP, lp_value, off_lattice  # noqa: E402

OUT = ROOT / "docs/paper4_continuation/rbdp/results/evidence_work/check_cap.jsonl"
CAPS = [Fr(1, 3), Fr(2, 5), Fr(1, 2), Fr(3, 5), Fr(3, 4)]


def inst(seed):
    r = random.Random(seed)
    K = 2 if seed % 3 else r.choice([2, 3, 4])
    T, B = r.choice([3, 4, 5]), r.choice([0, 1, 2, 2, 3])
    if seed % 25 == 0:
        B = 0
    u = lambda: Fr(r.randint(1, 19), 20)  # noqa: E731

    def dist():
        x = [r.randint(1, 9) for _ in range(K)]
        return tuple(Fr(v, sum(x)) for v in x)
    e = [u() for _ in range(K)]
    if K == 2 and seed % 2:  # the solver's assumption e0 < 1/2 < e1
        e = [Fr(r.randint(1, 9), 20), Fr(r.randint(11, 19), 20)]
    if seed % 10 == 0:  # zero-probability labels
        e[0], e[-1] = Fr(0), Fr(1)
    nz = r.randint(2, 8)
    step = [[r.randrange(nz) for _ in range(2)] for _ in range(nz)]
    allow = {(z, m) for z in range(nz) for m in range(B + 1) if r.random() < 0.5}
    if seed % 20 == 7:
        allow = set()
    if seed % 20 == 13:
        allow = {(z, m) for z in range(nz) for m in range(B + 1)}
    return dict(K=K, A=[dist() for _ in range(K)] if K > 2 else [(1 - (a := u()), a), ((b := u()), 1 - b)], e=e, prior=dist(), c=r.choice([Fr(0), Fr(1, 100), Fr(1, 20)]),
                k=r.choice([Fr(0), Fr(1, 20)]), T=T, B=B, q=CAPS[seed % 5], alpha=Fr(r.randint(0, 40), r.choice([40, 41, 47])), mode=r.choice(["causal", "causal", "iid"]),
                step=step, allow=allow)


def solver(I):
    from shiftlab.paper4 import risk_budget_dp_evidence as E
    from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig
    cfg = RBDPConfig(T=I["T"], B=I["B"], t01=float(I["A"][0][1]), t10=float(I["A"][1][0]), e0=float(I["e"][0]), e1=float(I["e"][1]), prior1=float(I["prior"][1]),
                     c=float(I["c"]), k=float(I["k"]), alpha=0.1, n_beta=201, mode=I["mode"], lattice_exact=True, compute_lower=False)
    rule = E.EvidenceRule("R", 0, lambda z, y: I["step"][z][int(y)], lambda z, used: (z, used) in I["allow"])
    r = E.solve(cfg, rule)
    return r["L"], r["U"], r["risk_causal"] if I["mode"] == "causal" else r["risk_iid"]


def wait_for_memory():
    """Do not compete with other jobs: go on only with 3 GB available and at most 16 GB of swap in use."""
    while psutil.virtual_memory().available < 3e9 or psutil.swap_memory().used > 16e9:
        time.sleep(20)


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 50
    done = {json.loads(l)["seed"] for l in open(OUT)} if OUT.exists() else set()
    for seed in range(n):
        if seed in done:
            continue
        wait_for_memory()
        I = inst(seed)
        d = ExactDP(I)
        v = d.value()
        row = dict(seed=seed, K=I["K"], T=I["T"], B=I["B"], q=str(I["q"]), alpha=str(I["alpha"]), mode=I["mode"], nz=len(I["step"]), allow=len(I["allow"]),
                   value=float(v), lp=lp_value(I), rows=len(d.rows), off=off_lattice(d))
        row["diff"] = row["value"] - row["lp"]
        if I["q"] == Fr(1, 2) and I["K"] == 2 and I["B"] > 0 and 0 < I["e"][0] < Fr(1, 2) < I["e"][1] < 1:
            I["alpha"] = Fr(1, 10)
            ref = float(ExactDP(I).value())
            L, U, risk = solver(I)
            row["solver"] = dict(ref=ref, L=L, U=U, risk=risk)
        with open(OUT, "a") as fh:
            fh.write(json.dumps(row) + "\n")
    R = [json.loads(l) for l in open(OUT)]
    print(len(R), "cells; max |DP - LP|", max(abs(r["diff"]) for r in R), "off-lattice", sum(r["off"] for r in R), "of", sum(r["rows"] for r in R), "rows")
    S = [r["solver"] for r in R if "solver" in r]
    print(len(S), "solver cells; max L - ref", max((s["L"] - s["ref"] for s in S), default=0), "max ref - U", max((s["ref"] - s["U"] for s in S), default=0),
          "max U - ref", max((s["U"] - s["ref"] for s in S), default=0), "max risk - alpha", max((s["risk"] - 0.1 for s in S), default=0))
