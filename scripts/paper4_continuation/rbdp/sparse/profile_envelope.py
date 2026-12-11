"""Computational envelope of RB-DP: wall time and peak memory, dense vs sparse, against the label budget B.

Each solve runs in a fresh subprocess (one BLAS thread) so peak RSS (ru_maxrss of the child) is that solve's alone.
Cell: eta = 3/4 anti-persistent chain, e = 1/10, alpha = 1/10, adaptive mode, G = 401, lattice_exact, T = 32.
Dense runs to B = 8, sparse to B = 12 (B = 16 sparse is reported from premium_largeB_sparse_v1 timings in the paper).
Writes docs/paper4_continuation/rbdp/results/envelope_v1.json.

    uv run --no-sync python scripts/paper4_continuation/rbdp/sparse/profile_envelope.py
"""
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
OUT = ROOT / "docs/paper4_continuation/rbdp/results/envelope_v1.json"

CHILD = r"""
import json, resource, sys, time
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig, solve as dense
from shiftlab.paper4.risk_budget_dp_sparse import solve as sparse
kind, T, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
cfg = RBDPConfig(T=T, B=B, t01=0.75, t10=0.75, e0=0.1, e1=0.9, alpha=0.1, n_beta=401, mode="causal", lattice_exact=True)
t0 = time.perf_counter(); r = (dense if kind == "dense" else sparse)(cfg); dt = time.perf_counter() - t0
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024 if sys.platform == "darwin" else 1024)
print(json.dumps(dict(kind=kind, T=T, B=B, secs=dt, peak_mb=rss, L=float(r["L"]), U=float(r["U"]), n_w=int(r.get("n_w", -1)))))
"""

if __name__ == "__main__":
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    jobs = [("dense", 32, b) for b in (1, 2, 4, 6, 8)] + [("sparse", 32, b) for b in (1, 2, 4, 6, 8, 10, 12)]
    out = []
    for kind, T, B in jobs:
        p = subprocess.run([sys.executable, "-c", CHILD, kind, str(T), str(B)], capture_output=True, text=True, env=env)
        if p.returncode:
            print(kind, B, "FAILED", p.stderr[-400:], flush=True)
            continue
        rec = json.loads(p.stdout.strip().splitlines()[-1])
        out.append(rec)
        print(rec, flush=True)
        OUT.write_text(json.dumps(out, indent=1))
