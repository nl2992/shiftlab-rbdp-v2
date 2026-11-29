"""Cost of derandomising RB-DP: best deterministic policy vs the randomised optimum under the adaptive null.

Two-state symmetric chains (e = 1/10), uniform prior, alpha = 1/10, c = k = 0, d = 1, solved exactly on the
reachable beliefs (rbdp_kstate.solve / solve_det). With q = 1/2 a deterministic policy's adaptive risk lies in D_B, so
for alpha < 2^-B the only deterministic feasible policy never promotes.
Run from the repo root:
    uv run --no-sync python scripts/paper4_continuation/rbdp/kstate/run_derandomise.py
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as F
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rbdp_kstate import KModel, solve, solve_det  # noqa: E402

OUT = HERE.parents[3] / "docs/paper4_continuation/rbdp/results/derandomise_v1.jsonl"
ETAS = [2 / 3, 3 / 4, 9 / 10]
CELLS = [(16, B) for B in (1, 2, 3, 4, 5, 6)] + [(24, 4), (32, 4)]


def job(args):
    eta, T, B = args
    t0 = time.time()
    m = KModel(T=T, B=B, P=[[1 - eta, eta], [eta, 1 - eta]], e=[0.1, 0.9], prior=[0.5, 0.5], alpha=F(1, 10))
    o, d = solve(m), solve_det(m)
    voi = o["C0"] - o["V_causal"]
    return dict(eta=eta, T=T, B=B, alpha="1/10", C0=o["C0"], V_rand=o["V_causal"], V_det=d["V_det"],
                V_iid=o["V_iid"], VOI=voi, det_loss_share=(d["V_det"] - o["V_causal"]) / voi if voi > 1e-12 else 0.0,
                secs=time.time() - t0)


if __name__ == "__main__":
    jobs = sorted([(eta, T, B) for eta in ETAS for (T, B) in CELLS], key=lambda j: -(j[1] * 4 ** j[2]))
    with Pool(3) as pool, open(OUT, "w") as fh:
        for o in pool.imap_unordered(job, jobs):
            fh.write(json.dumps(o) + "\n")
            fh.flush()
            print(f"eta={o['eta']:.2f} T={o['T']} B={o['B']}: det loses {o['det_loss_share']:.1%} of VOI "
                  f"(VOI {o['VOI']:.4f}) {o['secs']:.0f}s", flush=True)
