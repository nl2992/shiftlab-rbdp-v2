"""Exact in-model gap between RB-DP and the calibrated comparators on synthetic chains, against the label budget.

Symmetric anti-persistent chains eta in {2/3, 3/4, 9/10}, e = 1/10, prior 1/2, alpha = 1/10, c = 1/100, k = 0, T = 32,
B = 1..6. RB-DP (dense lattice-exact solver, exact policy evaluation) against all 42 comparator variants of
run_phase13.variants (same calibration as the panel). Records, per cell, each method's fit-selected (lowest exact
cost among safe variants) cost and the best over all variants; share of RB-DP's VOI lost = (cost - V_RB-DP) / (C0 - V_RB-DP).
Resume-safe: results/phase13/synth_gap.jsonl. Usage: uv run --no-sync python .../run_synth_gap.py [--workers=3]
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

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import comparators as C  # noqa: E402
import run_phase13 as R  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig, solve  # noqa: E402

OUT = R.RES / "synth_gap.jsonl"
ETAS = {"2/3": 2 / 3, "3/4": 3 / 4, "9/10": 9 / 10}
GROUPS = {"HZ": ("HZ",), "CR": ("CR-EB", "CR-EB2", "CR-E"), "WSR": ("WSR-aG", "WSR-PE"), "SMT": ("SMT",)}
T, ALPHA, CQ = 32, 0.1, 0.01


def one(task):
    name, B = task
    eta = ETAS[name]
    t0 = time.perf_counter()
    ch = C.Chain(eta, eta, 0.1, 0.9, 0.5, T, B, CQ, 0.0)
    r7 = solve(RBDPConfig(T=T, B=B, t01=eta, t10=eta, e0=0.1, e1=0.9, prior1=0.5, c=CQ, k=0.0, alpha=ALPHA,
                          n_beta=401, mode="causal", lattice_exact=True))
    v = R.variants(ch, C.Post(ch), ALPHA)
    C0 = ch.C0()
    safe = {k: x["cost"] for k, x in v.items() if x["risk_causal"] <= ALPHA + 1e-12}
    best = {g: min(c for k, c in safe.items() if k.split("/")[0] in grp) for g, grp in GROUPS.items()}
    best["ALL"] = min(safe.values())
    voi = C0 - r7["U"]
    return dict(eta=name, B=B, T=T, C0=C0, p7_U=r7["U"], p7_L=r7["L"], p7_risk=r7["risk_causal"], best=best,
                share_lost={g: (c - r7["U"]) / voi if voi > 1e-12 else 0.0 for g, c in best.items()},
                secs=time.perf_counter() - t0)


if __name__ == "__main__":
    w = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 3))
    done = {(r["eta"], r["B"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    tasks = [(e, B) for B in range(1, 7) for e in ETAS if (e, B) not in done]
    with mp.Pool(w, maxtasksperchild=2) as pool, open(OUT, "a") as fh:
        for r in pool.imap_unordered(one, tasks):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(r["eta"], r["B"], {g: round(s, 4) for g, s in r["share_lost"].items()}, "%.0fs" % r["secs"], flush=True)
