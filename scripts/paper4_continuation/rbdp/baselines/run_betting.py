"""Synthetic comparison of RB-DP (P7) with the strongest betting gates: P9 (HMM-informed adaptive betting gate,
cost-optimal controller, exact-risk activation), P6x (stake-1 gate, exact-risk activation) and P6 (Ville activation).
Run from the repo root:
    uv run --no-sync python scripts/paper4_continuation/rbdp/baselines/run_betting.py
"""
from __future__ import annotations

import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "iid_failure"))
from betting_gate import p6x, p9  # noqa: E402
from iidlib import Chain, Post, policy6  # noqa: E402

from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig, solve  # noqa: E402

OUT = HERE.parents[3] / "docs/paper4_continuation/rbdp/results/betting_baseline_v1.jsonl"
ALPHA, E = 0.1, 0.1
ETAS = [0.25, 2 / 3, 0.75, 0.9]
TB = [(16, 2), (16, 3), (16, 4), (32, 2), (32, 3)]
CS = [0.0, 0.01]


def job(args):
    eta, T, B, c = args
    t0 = time.time()
    ch = Chain(t01=eta, t10=eta, e0=E, e1=1 - E, prior1=0.5, T=T, B=B, c=c, k=0.0)
    post = Post(ch)
    r7 = solve(RBDPConfig(T=T, B=B, t01=eta, t10=eta, e0=E, e1=1 - E, prior1=0.5, c=c, k=0.0, alpha=ALPHA,
                          mode="causal", lattice_exact=True))
    r6 = policy6(ch, post, ALPHA)
    return dict(eta=eta, T=T, B=B, c=c, alpha=ALPHA, C0=ch.C0(), P7=r7["U"], P7_L=r7["L"],
                P7_risk=r7["risk_causal"], P9=p9(ch, post, ALPHA), P6x=p6x(ch, post, ALPHA),
                P6={k: r6[k] for k in ("cost", "risk_causal", "th", "activation")}, secs=time.time() - t0)


if __name__ == "__main__":
    jobs = sorted([(eta, T, B, c) for eta in ETAS for (T, B) in TB for c in CS], key=lambda j: -(j[1] * 2 ** j[2]))
    with Pool(4) as pool, open(OUT, "w") as fh:
        for o in pool.imap_unordered(job, jobs):
            fh.write(json.dumps(o) + "\n")
            fh.flush()
            print(f"eta={o['eta']:.2f} T={o['T']} B={o['B']} c={o['c']} C0={o['C0']:.3f} P7={o['P7']:.4f} "
                  f"P9={o['P9']['cost']:.4f} P6x={o['P6x']['cost']:.4f} P6={o['P6']['cost']:.4f} {o['secs']:.0f}s",
                  flush=True)
