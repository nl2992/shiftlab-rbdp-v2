"""Exact value of the best *evidence gate* and its gap to RB-DP (symmetric anti-persistent chain, c = k = 0, d = 1).

An m-evidence gate may first promote only at a round where at least m labels have been released and the latest released
label is a challenger win. Everything else (query times, randomisation, behaviour after promotion) is free, so its value
lower-bounds the cost of every gate in the class, in particular the stake-1 e-process gate with threshold 2^m.
`stake1` additionally forbids promotion after any released loss (wealth is zero from then on).
Solved on reachable beliefs with the K-state RB-DP solver. Usage: uv run --no-sync python .../evidence_gap.py [--set=...]
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "kstate"))
from rbdp_kstate import INF, KModel, Solver, key, lower_hull  # noqa: E402

OUT = HERE.parents[3] / "docs/paper4_continuation/rbdp/results/evidence_gap"


class Evidence(Solver):
    """RB-DP programme with first promotion restricted to the m-evidence class (flag 0 = no, 1 = yes, 2 = dead)."""

    def __init__(self, m: KModel, mode: str, need: int, stake1: bool = False):
        super().__init__(m, mode)
        self.need, self.stake1, self.Wf = need, stake1, {}

    def value_f(self, t, b, n, flag):
        m = self.m
        if t > m.T:
            return np.zeros(m.N + 1)
        kk = (t, key(b), n, flag)
        if kk in self.Wf:
            return self.Wf[kk]
        p = m.pos(b)
        CN = p + self.value_f(t + 1, m.prop(b), n, flag)
        f = CN.copy()
        if n:
            after_win = 2 if (self.stake1 and flag == 2) else 1
            after_loss = 2 if self.stake1 else 0
            g0 = (1 - p) * self.value_f(t + 1, m.prop(m.post(b, 0)), n - 1, after_loss)
            g1 = p * self.value_f(t + 1, m.prop(m.post(b, 1)), n - 1, after_win)
            M = g0[None, :] + g1[self.i1]
            M[self.invalid] = INF
            CQ = p + m.c + M.min(axis=1)
            f = np.minimum(CQ, CN)
        if flag == 1 and m.B - n >= self.need:
            f[-1] = min(f[-1], self.promote_cost(t, n, b))
        W, _ = lower_hull(f)
        self.Wf[kk] = W
        return W


def model(eta, e, T, B, alpha):
    P = np.array([[1 - eta, eta], [eta, 1 - eta]])
    return KModel(T, B, P, np.array([e, 1 - e]), np.array([0.5, 0.5]), 0.0, 0.0, alpha)


def cell(eta, e, T, B, needs, alpha=Fraction(1, 10)):
    t0 = time.perf_counter()
    m = model(eta, e, T, B, alpha)
    b1 = m.prop(m.prior)
    full = {md: Solver(m, md) for md in ("causal", "iid")}
    V = {md: float(s.value(1, b1, B)[m.j_alpha]) for md, s in full.items()}
    r, g = 2 * eta - 1, (1 - 2 * e) ** 2
    unit = float(alpha) * g * r
    C0 = T / 2
    rec = dict(eta=eta, e=e, r=r, g=g, T=T, B=B, alpha=str(alpha), unit=unit, VOI=C0 - V["causal"],
               VOI_iid=C0 - V["iid"], gates={})
    for need in needs:
        if need > B:
            continue
        d = {}
        for name, md, st in (("ev_safe", "causal", False), ("ev_iid", "iid", False), ("stake1", "causal", True)):
            # promote_cost / post_value tables are shared with the full solver
            s = Evidence(m, md, need, st)
            s.vpost = full["causal"].vpost
            v = float(s.value_f(1, b1, B, 0)[m.j_alpha])
            d[name] = dict(VOI=C0 - v, gap=v - V["causal"], gap_units=(v - V["causal"]) / unit)
        rec["gates"][need] = d
    rec["secs"] = time.perf_counter() - t0
    return rec


def show(rec):
    print(f"eta={rec['eta']:.6g} T={rec['T']} B={rec['B']}  VOI/unit={rec['VOI']/rec['unit']:.4f}"
          f"  VOI_iid/unit={rec['VOI_iid']/rec['unit']:.4f}  ({rec['secs']:.0f}s)")
    for need, d in rec["gates"].items():
        print("    m=%d  " % need + "  ".join(f"{k}: gap/unit={x['gap_units']:.4f} share={x['gap']/rec['VOI']:.4f}"
                                              for k, x in d.items()), flush=True)


if __name__ == "__main__":
    which = next((a.split("=")[1] for a in sys.argv if a.startswith("--set=")), "moderate")
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / f"{which}.jsonl", "w") as fh:
        if which == "moderate":
            cells = [(eta, 0.1, T, B) for B, T in ((1, 16), (2, 16), (2, 32), (3, 16), (3, 32), (4, 16), (4, 24), (5, 16),
                                                  (6, 18)) for eta in (2 / 3, 3 / 4, 9 / 10)]
            cells = [x for x in cells if x[3] <= 3]
        elif which == "larger":  # larger budgets, one-win bar only, shorter horizons
            cells = [(eta, 0.1, T, B) for B, T in ((4, 14), (5, 15), (6, 18)) for eta in (2 / 3, 3 / 4)]
        else:  # inside the Theorem 3(4) region: r < 1/[16(B+2)(6B^3+3B+2)], 2/5 < g < 1/2
            cells = []
            for B in (1, 2, 3, 4, 5):
                r = 0.9 / (16 * (B + 2) * (6 * B**3 + 3 * B + 2))
                e = (1 - 0.45**0.5) / 2
                cells.append(((1 + r) / 2, e, max(3 * B, 12), B))
        for eta, e, T, B in cells:
            rec = cell(eta, e, T, B, (1,) if which == "larger" else range(1, B + 1))
            show(rec)
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
