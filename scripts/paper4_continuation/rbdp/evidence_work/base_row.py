"""Item 6.0: why does unrestricted RB-DP differ at T = 32 between the evidence ablation (sparse solver) and the paper (dense)?

Per dataset, on the Phase 13 replay windows (T = 32, B = 4, alpha = 0.1): run the dense and the sparse (evidence, rule U) policy
with the stored seeds, check each against its stored row, and average each policy exactly over its private randomisation
(no draws). No Stage 4 record is read. Output: results/evidence_work/base_row.jsonl
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import gc
import json
import sys
import time
from pathlib import Path

import numpy as np
import psutil

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(HERE.parent / "real_data"), str(ROOT / "src")]
import run_phase8 as p8  # noqa: E402
import run_phase9 as p9  # noqa: E402
from iidlib import Chain  # noqa: E402
from shiftlab.paper4 import risk_budget_dp_evidence as E  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig, _Evaluator, _Solver  # noqa: E402

DOC = ROOT / "docs/paper4_continuation/rbdp/results"
OUT = DOC / "evidence_work/base_row.jsonl"
OLD = Path(ROOT.parent / "shiftlab-rbdp/docs/paper4_continuation/rbdp/results/evidence_ablation/stageA.jsonl")
T, B, AL, SEED = 32, 4, 0.1, p8.SEED


class R(p8.Setup):
    def __init__(self, sp):
        self.ch = ch = Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B, p8.C_Q, p8.K_SW)
        self.alpha, self.T, self.B, self.c, self.k = AL, T, B, p8.C_Q, p8.K_SW
        self._pc, self._pm, self.sol, self.exact = {}, {}, {}, {}
        sys.setrecursionlimit(200000)
        cfg = RBDPConfig(T=T, B=B, t01=ch.t01, t10=ch.t10, e0=ch.e0, e1=ch.e1, prior1=ch.prior1, c=self.c, k=self.k, alpha=AL,
                         n_beta=201, mode="causal", lattice_exact=True, compute_lower=False)
        s = _Solver(cfg)
        s._build_post()
        s._run_dp(lower=False, keep=True)
        ev = _Evaluator(s)
        lo, _ = s.root_indices()
        self.exact["dense"] = ev.pre(1, B, lo, float(s.beta1))[:3]
        self.sol["dense"] = (s, ev, lo)
        s, ev, lo, _ = E.build(cfg, "U")
        self.exact["sparse"] = ev.pre_z(1, B, lo, float(s.beta1), s.rule.init)[:3]
        self.sol["sparse"] = (s, ev, lo)

    def dec(self, nm, t, n, b):
        ev = self.sol[nm][1]
        return ev._decide(t, n, b) if nm == "dense" else ev._decide_z(t, n, b, 0)

    def step(self, nm, t, n, b, v, x, d):
        """('promote',) or (cost, n, b, j) after executing vertex v on label x."""
        s = self.sol[nm][0]
        if v == s.N and d["promote_n"]:
            return None
        m = d["mp"]
        if d["q"] is not None and bool(d["q"][v]):
            i0 = int(d["w0"][v])
            return (x + self.c, n - 1, float(m.b1[0]) if x else float(m.b0[0]), min(s.N, 2 * v - i0) if x else i0)
        return x, n, float(m.bn[0]), v

    def once(self, nm, xs, rng):
        s, ev, j = self.sol[nm]
        n, b, cst = B, float(s.beta1), 0.0
        for t in range(1, T + 1):
            d = self.dec(nm, t, n, b)
            va, vb = int(d["pv"][j]), int(d["nv"][j])
            v = va if va == vb else (vb if rng.random() < (j - va) / (vb - va) else va)
            o = self.step(nm, t, n, b, v, xs[t - 1], d)
            if o is None:
                return cst + self.promote(ev, t, n, b, xs)
            cst, n, b, j = cst + o[0], o[1], o[2], o[3]
        return cst

    def mean(self, nm, xs):
        s, ev, lo = self.sol[nm]
        live, tot = {(B, float(s.beta1), lo): (1.0, 0.0)}, 0.0  # state -> (probability, probability * cost so far)
        for t in range(1, T + 1):
            new = {}
            for (n, b, j), (p, pc) in live.items():
                d = self.dec(nm, t, n, b)
                va, vb = int(d["pv"][j]), int(d["nv"][j])
                opts = [(va, 1.0)] if va == vb else [(va, (vb - j) / (vb - va)), (vb, (j - va) / (vb - va))]
                for v, q in opts:
                    if q == 0:
                        continue
                    o = self.step(nm, t, n, b, v, xs[t - 1], d)
                    if o is None:
                        tot += q * (pc + p * self.promote(ev, t, n, b, xs))
                    else:
                        k = (o[1], o[2], o[3])
                        a = new.get(k, (0.0, 0.0))
                        new[k] = (a[0] + q * p, a[1] + q * (pc + p * o[0]))
            live = new
        return tot + sum(pc for _, pc in live.values())


def main():
    done = {json.loads(l)["id"] for l in open(OUT)} if OUT.exists() else set()
    paper = {r["id"]: r for r in map(json.loads, open(DOC / "phase13/replay.jsonl")) if r["status"] == "replayed"}
    abl = {r["id"]: r for r in map(json.loads, open(OLD)) if (r["T"], r["B"]) == (T, B) and r["status"] == "replayed"}
    recs = [r for r in p9.census_ok() if r["id"] in paper]
    for rec in recs:
        if rec["id"] in done:
            continue
        while psutil.virtual_memory().available < 3e9 or psutil.swap_memory().used > 16e9:
            time.sleep(20)
        W = [[int(v) for v in w] for w in p9.windows_of(rec["id"])]
        S = R(rec["solver_params"])
        row = dict(id=rec["id"], n=len(W), exact={k: [float(v) for v in x] for k, x in S.exact.items()})
        for nm, ref in (("dense", paper[rec["id"]]["cost"]["P7"]), ("sparse", abl[rec["id"]]["cost"]["RBDP-U"])):
            one = [float(S.once(nm, xs, np.random.default_rng(SEED + w))) for w, xs in enumerate(W)]
            row[nm] = dict(seed=one, mean=[float(S.mean(nm, xs)) for xs in W], match=float(np.abs(np.array(one) - ref).max()))
        with open(OUT, "a") as fh:
            fh.write(json.dumps(row) + "\n")
        print(rec["id"], len(W), row["dense"]["match"], row["sparse"]["match"], flush=True)
        del S
        gc.collect()


if __name__ == "__main__":
    main()
