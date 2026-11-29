"""Second extension of the multi-state premium experiment: longer horizons for the slow K = 3, eta = 9/10 chain.

K = 3, e = (1/10, 1/2, 9/10), cyclic chain with P(advance) = 9/10, uniform prior, alpha = 1/10, c = k = 0, d = 1,
solved exactly on the reachable belief set: B = 2 at T = 100 and B = 3 at T = 64.
Run from the repo root:
    uv run --no-sync python scripts/paper4_continuation/rbdp/kstate/run_kstate_extend2.py
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_kstate_extend import job  # noqa: E402

OUT = HERE.parents[3] / "docs/paper4_continuation/rbdp/results/kstate_premium_v3.jsonl"
JOBS = [(3, F(9, 10), 3, 64), (3, F(9, 10), 2, 100)]

if __name__ == "__main__":
    with Pool(2) as pool, open(OUT, "w") as fh:
        for o in pool.imap_unordered(job, JOBS):
            fh.write(json.dumps(o) + "\n")
            fh.flush()
            print(o["K"], o["eta"], o["B"], o["T"], o["rho"], o["Gamma"], o["secs"], flush=True)
