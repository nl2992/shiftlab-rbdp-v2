"""Long-horizon causal-safety premium for larger label budgets with the sparse (vertex-list) RB-DP solver.

Same cells as E3 (symmetric anti-persistent chains, e = 1/10, alpha = 1/10, c = k = 0, d = 1, n_beta = 401,
lattice-exact), extended in B. Appends one JSON line per cell to
docs/paper4_continuation/rbdp/results/premium_largeB_sparse_v1.jsonl.
Run from the repo root:
    uv run --no-sync python scripts/paper4_continuation/rbdp/sparse/run_premium_largeB.py [B list] [T list]
"""
import hashlib
import json
import os
import sys
import time

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from fractions import Fraction as Fr  # noqa: E402
from multiprocessing import Pool  # noqa: E402

from shiftlab.paper4 import risk_budget_dp_sparse as SP  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig  # noqa: E402

OUT = os.path.join(ROOT, "docs/paper4_continuation/rbdp/results/premium_largeB_sparse_v1.jsonl")
SOLVER = os.path.join(ROOT, "src/shiftlab/paper4/risk_budget_dp_sparse.py")
CHAINS = ["2/3", "3/4", "9/10"]


def run(args):
    t, B, T = args
    t0 = time.perf_counter()
    tf = float(Fr(t))
    rec = dict(t=t, e="1/10", B=B, T=T, n_beta=401, alpha=0.1, c=0, k=0, d=1)
    for m in ("causal", "iid"):
        rec[m] = SP.solve(RBDPConfig(T=T, B=B, t01=tf, t10=tf, e0=0.1, e1=0.9, alpha=0.1, n_beta=401, mode=m,
                                     lattice_exact=True))
    C0, Uc, Ui = rec["causal"]["C0"], rec["causal"]["U"], rec["iid"]["U"]
    Lc, Li = rec["causal"]["L"], rec["iid"]["L"]
    rec.update(C0=C0, Gamma=Uc - Ui, rho_Gamma=(Uc - Ui) / (C0 - Ui), gap_causal=Uc - Lc, gap_iid=Ui - Li,
               runtime_s=time.perf_counter() - t0,
               solver_sha256=hashlib.sha256(open(SOLVER, "rb").read()).hexdigest())
    with open(OUT, "a") as f:
        f.write(json.dumps(rec) + "\n")
    return rec


if __name__ == "__main__":
    BS = [int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [6, 8, 10, 12, 16]
    TS = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [32, 64, 100]
    jobs = sorted([(t, B, T) for t in CHAINS for B in BS for T in TS if B <= T], key=lambda j: j[1] * j[2])
    with Pool(4) as pool:
        for r in pool.imap_unordered(run, jobs):
            print(f"t={r['t']:>5} B={r['B']:>2} T={r['T']:>3} rho={r['rho_Gamma']:.4f} Gamma={r['Gamma']:.4f} "
                  f"gap={max(r['gap_causal'], r['gap_iid']):.1e} risk_c={r['causal']['risk_causal']:.4f} "
                  f"verts={r['causal']['max_vertices']} {r['runtime_s']:.0f}s", flush=True)
