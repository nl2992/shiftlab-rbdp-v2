"""Adversarial search (WP2 2.3, 2.5): asymmetric chains, positive costs, parameter boundaries.

Records certified separations and certified (near-)zero gaps, and asserts every proved bound that applies:
  (a) nonnegativity and monotonicity in m, (b) stake-1 saving <= pibar ((v1 - c) B + a r / (1 - r^2)) and bar-m saving
  <= (B - m)(v1 - c) + a r / (1 - r^2) on symmetric chains with c < v1, k = 0 (Theorem evidence3).
Usage: counterexample_search.py [--workers=4] [--n=400]
"""
import json, math, multiprocessing as mp
import numpy as np
from common import *  # noqa: F403
OUT = RES / "counterexamples.jsonl"

def task(i):
    rng = np.random.default_rng(1000 + i)
    B, T = int(rng.choice([1, 2, 3, 4, 6])), int(rng.choice([12, 24, 40]))
    alpha = float(rng.choice([0.01, 0.025, 0.05, 0.1, 0.5]))
    c, k = float(rng.choice([0, 0, 0.001, 0.01, 0.05])), float(rng.choice([0, 0, 0.01, 0.05, 0.1]))
    kind = ["sym", "asym", "boundary"][i % 3]
    if kind == "sym":
        p = dict(r=float(rng.uniform(0.01, 0.97)), g=float(rng.uniform(0.05, 0.95)), k=0.0, c=c)
    elif kind == "asym":
        p = dict(t01=float(rng.uniform(0.02, 0.98)), t10=float(rng.uniform(0.02, 0.98)), e0=float(rng.uniform(0.02, 0.48)),
                 e1=float(rng.uniform(0.52, 0.98)), prior1=float(rng.uniform(0.05, 0.95)), c=c, k=k)
    else:
        p = dict(t01=float(rng.choice([0.02, 0.5, 0.98])), t10=float(rng.choice([0.02, 0.5, 0.98])),
                 e0=float(rng.choice([0.02, 0.49])), e1=float(rng.choice([0.51, 0.98])), prior1=0.5, c=c, k=k)
    p.update(T=T, B=B, alpha=alpha)
    rules = [f"BAR{m}" for m in (1, 2, 3) if m <= B] + [f"S{m}" for m in (1, 2, 3) if m <= B] + ["M1"]
    o = run(p, rules)
    o["kind"] = kind
    for nm in rules:
        assert o["ev"][nm]["gap_hi"] >= -1e-9 and o["ev"][nm]["risk_causal"] <= alpha + 1e-12, (p, nm)
    bars = [o["ev"][f"BAR{m}"]["L"] for m in (1, 2, 3) if m <= B]
    assert all(x <= y + 1e-9 for x, y in zip(bars, bars[1:])), p
    if kind == "sym":
        r, g, a = p["r"], p["g"], p["g"] ** 0.5
        v1 = g * r / (2 * (1 - r))
        if c < v1:
            s = 1 - math.log2(1 + a * r * r)
            pib = min(0.5, 2 ** (s - 1) * alpha**s)
            tail = a * r / (1 - r * r)
            best = max(o["C0"] - o["ev"][f"S{m}"]["U"] for m in (1, 2, 3) if m <= B)
            assert best <= pib * (B * (v1 - c) + tail) + 1e-9, ("stake", p)
            for m in (1, 2, 3):
                if m <= B:
                    assert o["C0"] - o["ev"][f"BAR{m}"]["U"] <= (B - m) * (v1 - c) + tail + 1e-9, ("bar", p, m)
            o["stake_bound_slack"] = pib * (B * (v1 - c) + tail) - best
    return o

if __name__ == "__main__":
    get = lambda k, d: int(next((a.split("=")[1] for a in sys.argv if a.startswith(f"--{k}=")), d))  # noqa: E731
    n, w = get("n", 400), get("workers", 4)
    with mp.Pool(w, maxtasksperchild=8) as pool, open(OUT, "w") as fh:
        for i, o in enumerate(pool.imap_unordered(task, range(n))):
            fh.write(json.dumps(o) + "\n")
            if i % 50 == 0:
                print(i, flush=True)
    print("done: all asserted bounds hold on", n, "cells")
