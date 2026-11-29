"""Gap between RB-DP and the best exactly calibrated stake-1 e-process gate, against the label budget.

Symmetric anti-persistent chains eta in {2/3, 3/4, 9/10}, e = 1/10, prior 1/2, alpha = 1/10, c = k = 0, d = 1 (the
Table tab:e3 cells). The stake-1 gate promotes only after k queried labels that are all wins (threshold 2^k), so its
pure plans have i.i.d. = adaptive risk 2^-k and the best gate over every query rule, threshold and mixing is the upper
concave envelope of (2^-k, G_k) and (0, 0), where G_k = max over query/promotion times of
P(k wins) * (post-promotion gain with B - k labels left). Post-promotion gain: unconstrained belief DP.
RB-DP: sparse lattice-exact solver (n_beta = 401); cost U of its policy.
Usage: uv run --no-sync python .../stake1_sweep.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "src"))
from shiftlab.paper4 import risk_budget_dp_sparse as SP  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig  # noqa: E402

RES = ROOT / "docs/paper4_continuation/rbdp/results"
ETAS = {"2/3": 2 / 3, "3/4": 3 / 4, "9/10": 9 / 10}
E, ALPHA, GRID = 0.1, 0.1, 8001


def stake1_voi(eta, T, B, e=E, alpha=ALPHA):
    b = np.linspace(0.0, 1.0, GRID)  # P(S = 1)
    prop = lambda x: eta * (1 - x) + (1 - eta) * x  # noqa: E731
    pos = e + (1 - 2 * e) * b
    nxt = prop(b)
    b1 = prop(b * (1 - e) / pos)
    b0 = prop(b * e / (1 - pos))
    at = lambda f, x: np.interp(x, b, f)  # noqa: E731
    # Phi[n][t]: post-promotion gain over never promoting with n labels left
    Phi = [[None] * (T + 2) for _ in range(B + 1)]
    First = [[None] * (T + 2) for _ in range(B + 1)]  # the same when t is the first promotion round
    for n in range(B + 1):
        Phi[n][T + 1] = np.zeros(GRID)
        for t in range(T, 0, -1):
            cont = at(Phi[n][t + 1], nxt)
            if n:
                cont = np.maximum(cont, pos * at(Phi[n - 1][t + 1], b1) + (1 - pos) * at(Phi[n - 1][t + 1], b0))
            Phi[n][t] = np.maximum(2 * pos - 1, 0) + cont
            First[n][t] = 2 * pos - 1 + cont  # promotion round: the challenger is deployed
    start = prop(0.5)
    pts = [(0.0, 0.0)]
    for k in range(1, B + 1):
        H = [np.zeros(GRID) for _ in range(k + 1)]  # H[j] at t + 1: j more wins needed
        for t in range(T, 0, -1):
            new = [np.maximum(First[B - k][t], at(H[0], nxt))]
            for j in range(1, k + 1):
                new.append(np.maximum(at(H[j], nxt), pos * at(H[j - 1], b1)))
            H = new
        pts.append((2.0**-k, float(np.interp(start, b, H[k]))))
    # best mixture: total probability <= 1, risk <= alpha
    best = max(g for x, g in pts if x <= alpha) if any(x <= alpha for x, _ in pts) else 0.0
    for x1, g1 in pts:
        for x2, g2 in pts:
            if x1 < alpha < x2:
                w = (alpha - x1) / (x2 - x1)
                best = max(best, (1 - w) * g1 + w * g2)
    return best, pts


def rbdp_voi(eta, T, B):
    r = SP.solve(RBDPConfig(T=T, B=B, t01=eta, t10=eta, e0=E, e1=1 - E, alpha=ALPHA, n_beta=401, mode="causal",
                            lattice_exact=True))
    return r["C0"] - r["U"], r["C0"] - r["L"], r["risk_causal"]


if __name__ == "__main__":
    big = {}
    for line in open(RES / "premium_largeB_sparse_v1.jsonl"):
        x = json.loads(line)
        big[(x["t"], x["B"], x["T"])] = (x["C0"] - x["causal"]["U"], x["C0"] - x["causal"]["L"],
                                        x["causal"]["risk_causal"])
    out = RES / "evidence_gap/stake1_sweep.jsonl"
    with open(out, "w") as fh:
        for T in (32, 64, 100):
            for name, eta in ETAS.items():
                for B in (1, 2, 3, 4, 5, 6, 8, 10, 12, 16):
                    if (name, B, T) in big:
                        voi, voi_up, risk = big[(name, B, T)]
                    elif B <= 8:
                        voi, voi_up, risk = rbdp_voi(eta, T, B)
                    else:
                        continue
                    s, _ = stake1_voi(eta, T, B)
                    rec = dict(eta=name, B=B, T=T, voi_rbdp=voi, voi_rbdp_upper=voi_up, voi_stake1=s, gap=voi - s,
                               share_lost=(voi - s) / voi, risk_rbdp=risk)
                    fh.write(json.dumps(rec) + "\n")
                    fh.flush()
                    print(f"T={T:>3} eta={name:>4} B={B:>2}  VOI={voi:.5f}  stake1={s:.5f}  gap={voi - s:.5f}"
                          f"  share={(voi - s) / voi:.3f}  (L-U {voi_up - voi:.1e})", flush=True)
