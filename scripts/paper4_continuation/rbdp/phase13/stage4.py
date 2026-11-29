"""Phase 13 Stage 4: held-out replay at larger horizons and budgets (resource-capped, resumable).

Configurations (T, B, alpha) in priority order; c = 0.01, k = 0; the same held-out episodes as the Phase 8 replay, cut
into non-overlapping windows of length T. RB-DP (P7) is solved with the sparse lattice-exact solver (identical values to
the dense solver; risk_budget_dp_sparse.py) and executed by the same replay code; comparators as in run_phase13.py
(42 variants, calibrated on the fitted model only). A task that has not finished by the deadline is reported as not run.
Output: results/phase13/stage4.jsonl, one line per (dataset, configuration).
Usage: uv run --no-sync python scripts/paper4_continuation/rbdp/phase13/stage4.py [--workers=7] [--hours=6] [--configs=0,1]
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import json
import multiprocessing as mp
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import comparators as C  # noqa: E402
import run_phase13 as R  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig  # noqa: E402
from shiftlab.paper4.risk_budget_dp_sparse import _SparseEvaluator, _SparseSolver  # noqa: E402

p8, p11 = R.p8, R.p11
OUT = R.RES / "stage4.jsonl"
CONFIGS = [(64, 6, 0.1), (128, 8, 0.1), (64, 6, 0.05), (128, 8, 0.05), (64, 8, 0.1), (128, 6, 0.1), (64, 8, 0.05), (128, 6, 0.05)]
CQ, KSW = 0.01, 0.0


class Setup4(R.Setup13):
    def __init__(self, sp, T, B, alpha):  # noqa: D401  (does not call the parent constructors: sparse RB-DP instead)
        self.ch = ch = C.Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B, CQ, KSW)
        self.alpha, self.T, self.B, self.c, self.k = alpha, T, B, CQ, KSW
        self.post = C.Post(ch)
        self.C0 = ch.C0()
        self.pols, self.exact, self.sol = {}, {}, {}
        self._pc, self._pm = {}, {}
        sys.setrecursionlimit(max(100000, sys.getrecursionlimit()))
        t0 = time.perf_counter()
        cfg = RBDPConfig(T=T, B=B, t01=ch.t01, t10=ch.t10, e0=ch.e0, e1=ch.e1, prior1=ch.prior1, c=CQ, k=KSW, alpha=alpha,
                         n_beta=201, mode="causal", lattice_exact=True, compute_lower=False)
        s = _SparseSolver(cfg)
        s._build_post()
        s._run_dp()
        evl = _SparseEvaluator(s)
        lo, _ = s.root_indices()
        cst, rc, ri = evl.pre(1, B, lo, float(s.beta1))
        self.sol["P7"] = (s, evl, lo)
        self.exact["P7"] = dict(cost=cst, risk_causal=rc, risk_iid=ri)
        self.exact["never"] = dict(cost=self.C0, risk_causal=0.0, risk_iid=0.0)
        self.p7_s = time.perf_counter() - t0
        self.v13, self.p13, self.cmp_s = {}, {}, 0.0


def windows(cid, T):
    d, n = next((dd, nn) for c, dd, nn in p8.dataset_list() if c == cid)
    _, re_ = p8.split_episodes(p8.episodes_of(d, n))
    return [e[i * T:(i + 1) * T] for e in re_ for i in range(len(e) // T)]


def one(task):
    rec, (T, B, alpha), deadline = task
    if time.time() > deadline:
        return None
    W = windows(rec["id"], T)
    out = dict(id=rec["id"], T=T, B=B, alpha=alpha, n_windows=len(W))
    if not W:
        out["status"] = "no full window"
        return out
    S = Setup4(rec["solver_params"], T, B, alpha)
    cst, prom = {}, {}
    for nm in ("P7", "never"):
        cst[nm], prom[nm] = [], []
        for w, xs in enumerate(W):
            c_, pr = S.run(nm, xs, R.SEED + w)
            cst[nm].append(c_)
            prom[nm].append(bool(pr))
    t0 = time.perf_counter()
    for nm, vrec, pol, a in R.variants_iter(S.ch, S.post, alpha):  # one comparator in memory at a time
        S.v13[nm] = vrec
        S.p13 = {nm: (pol, a)}
        cst[nm], prom[nm] = [], []
        for w, xs in enumerate(W):
            c_, pr, _, _ = S.run13(nm, xs, np.random.default_rng(R.SEED + w))
            cst[nm].append(c_)
            prom[nm].append(bool(pr))
        S.p13 = {}
        del pol
    S.cmp_s = time.perf_counter() - t0
    out["exact"] = {**S.exact, **S.v13}
    out.update(status="replayed", cost=cst, promoted=prom, p7_solve_s=S.p7_s, comparators_s=S.cmp_s,
               peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20)
    return out


if __name__ == "__main__":
    w = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 7))
    hours = float(next((a.split("=")[1] for a in sys.argv if a.startswith("--hours=")), 6))
    cfg_idx = [int(x) for x in next((a.split("=")[1] for a in sys.argv if a.startswith("--configs=")), "0,1,2,3,4,5,6,7").split(",")]
    deadline = time.time() + hours * 3600
    done = {(r["id"], r["T"], r["B"], r["alpha"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    ids = {json.loads(line)["id"] for line in open(p8.REPLAY)}
    recs = [r for r in p11.census_ok() if r["id"] in ids]
    tasks = [(r, CONFIGS[i], deadline) for i in cfg_idx for r in recs if (r["id"],) + CONFIGS[i] not in done]
    R.log("stage4:", len(tasks), "tasks; deadline in", hours, "h")
    with mp.Pool(w, maxtasksperchild=2) as pool, open(OUT, "a") as fh:
        for r in pool.imap(one, tasks):
            if r is None:
                continue
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            R.log("stage4", r["id"], r["T"], r["B"], r["alpha"], r["status"], "windows", r["n_windows"])
