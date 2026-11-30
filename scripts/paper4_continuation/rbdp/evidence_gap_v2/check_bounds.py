"""Assert the bounds of EVIDENCE_SEPARATION_V2.md on certified solver values. Any violation stops the run.

(1) gate gain: every evidence-bar-m strategy with i.i.d. risk <= alpha gains at most alpha * max_{n >= m} A_n, for all T
    (solver value of the i.i.d.-calibrated class; L of the programme is a certified lower bound on cost, so C0 - L bounds gain).
(2) VOI_causal <= alpha B v1 when (B - 1) v1 <= 1 + (1 - r) / (2 (1 + r)).
(3) VOI_causal >= alpha B v1 (1 - r^L)^2 for T >= B L + 1, r^L <= 1 - r.
(4) Theorem A: region, limit alpha g r / (2 (1 + r)).
"""
import json
import numpy as np
from common import *  # noqa: F403


def A_n(n, B, r, g):
    k, v1, F1 = g * r / (1 - r), g * r / (2 * (1 - r)), g * r * r / (1 - r * r)
    if n == 1:
        return (B - 1) * v1 + F1
    return (1 + k) ** (n - 2) * ((1 + k) * (B - n) * v1 + F1 + k * r * r / (1 - r * r))


def B_n(n, B, r, g):  # latest label of either value
    k, v1, F0 = g * r / (1 - r), g * r / (2 * (1 - r)), g * r / (1 - r * r)
    if n == 1:
        return (B - 1) * v1 + F0
    return (1 + k) ** (n - 2) * ((1 + k) * (B - n) * v1 + F0 + k * r / (1 - r * r))


def region(B, r, g):
    return B == 1 or (B - 2) * g * r / (1 - r) <= (1 - 3 * r * r) / (1 - r * r)


if __name__ == "__main__":
    rng = np.random.default_rng(20261130)
    worst = dict(gate=np.inf, gate_nolatest=np.inf, voi_up=np.inf, voi_lo=np.inf, limit=0.0)
    cnt = dict.fromkeys(worst, 0)
    rows = []
    for it in range(240):
        B = int(rng.integers(1, 6))
        r, g = float(rng.choice([rng.uniform(0.005, 0.95), rng.uniform(0.005, 0.5)])), float(rng.uniform(0.03, 0.97))
        alpha = float(rng.choice([0.05, 0.1, 0.25, 0.5, 1.0]))
        T = int(rng.choice([8, 16, 24, 40]))
        v1 = g * r / (2 * (1 - r))
        p = dict(T=T, B=B, r=r, g=g, alpha=alpha)
        u = E.solve(config(p), "U")
        assert u["risk_causal"] <= alpha + 1e-12
        for m in range(1, B + 1):
            for nm, f, kk in ((f"BAR{m}", A_n, "gate"), (f"M{m}", B_n, "gate_nolatest")):
                e = E.solve(config({**p, "mode": "iid"}), rule_of(nm))
                s = alpha * max(f(n, B, r, g) for n in range(m, B + 1)) - (u["C0"] - e["U"])
                worst[kk], cnt[kk] = min(worst[kk], s), cnt[kk] + 1
                assert s >= -1e-10, (kk, p, m, s)
        if (B - 1) * v1 <= 1 + (1 - r) / (2 * (1 + r)):
            s = alpha * B * v1 - (u["C0"] - u["U"])
            worst["voi_up"], cnt["voi_up"] = min(worst["voi_up"], s), cnt["voi_up"] + 1
            assert s >= -1e-10, ("voi_up", p, s)
        L = (T - 1) // B
        if r**L <= 1 - r:
            s = (u["C0"] - u["L"]) - alpha * B * v1 * (1 - r**L) ** 2
            worst["voi_lo"], cnt["voi_lo"] = min(worst["voi_lo"], s), cnt["voi_lo"] + 1
            assert s >= -1e-10, ("voi_lo", p, s)
    # Theorem A at the boundary of the region
    for r in (0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5):
        for g in (0.1, 0.25, 0.5, 0.75, 0.95):
            for alpha in (0.1, 0.5):
                Bs = [B for B in range(1, 8) if region(B, r, g)]
                for B in {Bs[0], Bs[-1]}:
                    o = run(dict(T=48, B=B, r=r, g=g, alpha=alpha), ["BAR1", "S1"])
                    want = alpha * g * r / (2 * (1 + r))
                    d = abs(o["ev"]["BAR1"]["gap"] - want) / want
                    rows.append((B, r, g, alpha, o["ev"]["BAR1"]["gap"] / want, o["ev"]["S1"]["gap"] / want))
                    worst["limit"], cnt["limit"] = max(worst["limit"], d), cnt["limit"] + 1
                    print("thmA", rows[-1], flush=True)
                    assert d < (2e-3 if r <= 0.3 else 2e-2), rows[-1]
    print("ALL PASS", worst, cnt)
    json.dump(dict(worst=worst, count=cnt, theoremA=rows), open(RES / "check_bounds.json", "w"), indent=1)
