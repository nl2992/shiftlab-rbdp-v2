"""Independent checks of the WP2 statements on small cells by exact_lp.py (no shared code), plus elementary inequalities."""
import json
import math
import numpy as np
from common import RES
import exact_lp as X
from check_bounds import A_n, region

rng = np.random.default_rng(7)
out = dict(lp=[], zero_gap=[], D_k=None, worst_gate=math.inf)
BAR = lambda m: (lambda lab: len(lab) >= m and lab[-1] == 1)  # noqa: E731
# (1) gate-saving bound and VOI bound against the LP
for it in range(60):
    B = int(rng.integers(1, 4))
    T = {1: 9, 2: 8, 3: 7}[B]
    r, g = float(rng.uniform(0.02, 0.95)), float(rng.uniform(0.05, 0.95))
    alpha = float(rng.choice([0.05, 0.1, 0.25, 0.5, 1.0]))
    a = g**0.5
    m_ = X.Model(T, B, (1 + r) / 2, (1 + r) / 2, (1 - a) / 2, (1 + a) / 2)
    v = X.solve_lp(m_, alpha, X.ALLOW["U"])
    v1 = g * r / (2 * (1 - r))
    assert T / 2 - v <= alpha * B * v1 + 1e-9 or (B - 1) * v1 > 1 + (1 - r) / (2 * (1 + r))
    for m in range(1, B + 1):
        e = X.solve_lp(m_, alpha, BAR(m), "iid")
        s = alpha * max(A_n(n, B, r, g) for n in range(m, B + 1)) - (T / 2 - e)
        out["worst_gate"] = min(out["worst_gate"], s)
        assert s >= -1e-9, (B, T, r, g, alpha, m, s)
        ec = X.solve_lp(m_, alpha, BAR(m), "causal")
        assert ec >= v - 1e-9
    out["lp"].append((B, T, r, g, alpha))
# (2) cells where the evidence bar costs exactly nothing (counterexamples to a universal separation)
for r, g, B, T, alpha in ((0.8, 0.64, 3, 8, 0.1), (0.9, 0.8, 3, 8, 0.1), (0.9, 0.8, 3, 8, 0.25), (0.95, 0.9, 3, 8, 0.05), (0.9, 0.9, 2, 10, 0.1)):
    a = g**0.5
    m_ = X.Model(T, B, (1 + r) / 2, (1 + r) / 2, (1 - a) / 2, (1 + a) / 2)
    v, e = X.solve_lp(m_, alpha, X.ALLOW["U"]), X.solve_lp(m_, alpha, BAR(1))
    out["zero_gap"].append(dict(r=r, g=g, B=B, T=T, alpha=alpha, gap=e - v, voi=T / 2 - v))
    print("gap", r, g, B, T, alpha, "%.2e" % (e - v), "voi %.4f" % (T / 2 - v), flush=True)
# (3) D_k <= (1 + a r^2)^(k-1) on the all-wins path, random gaps
w = 0.0
for _ in range(200000):
    r, a, k = rng.uniform(0.001, 0.999), rng.uniform(0.001, 0.999), int(rng.integers(1, 12))
    x, D = 0.0, 1.0
    for i in range(k):
        D *= 1 + a * x
        p = (x + a) / (1 + a * x)
        x = (-r) ** int(rng.choice([1, 1, 2, 2, 3, 4])) * p
    w = max(w, D / (1 + a * r * r) ** (k - 1))
out["D_k"] = w
assert w <= 1 + 1e-12
# (4) exhaustive gaps in {1, 2, 3}, k <= 7, on a grid of (r, a)
import itertools
w2 = 0.0
for r in (0.05, 0.3, 0.6, 0.9, 0.99):
    for a in (0.05, 0.3, 0.6, 0.9, 0.99):
        for k in range(1, 8):
            for gaps in itertools.product((1, 2, 3), repeat=k - 1):
                x, D = 0.0, 1.0
                for d in (*gaps, 1):
                    D *= 1 + a * x
                    x = (-r) ** d * (x + a) / (1 + a * x)
                w2 = max(w2, D / (1 + a * r * r) ** (k - 1))
assert w2 <= 1 + 1e-12
out["D_k_exhaustive"] = w2
# (5) posterior bound a|x| <= g r/(1-r) and D_m <= (1+kappa)^(m-1), all sign patterns
w3 = 0.0
for _ in range(200000):
    r, a, k = rng.uniform(0.001, 0.999), rng.uniform(0.001, 0.999), int(rng.integers(1, 12))
    x, D, kap = 0.0, 1.0, a * a * r / (1 - r)
    for i in range(k):
        s = rng.choice([-1, 1])
        assert a * abs(x) <= kap + 1e-12
        D *= 1 + a * s * x
        x = (-r) ** int(rng.choice([1, 1, 2, 3])) * (x + a * s) / (1 + a * s * x)
    w3 = max(w3, D / (1 + kap) ** (k - 1))
assert w3 <= 1 + 1e-12
out["D_m_all_signs"] = w3
json.dump(out, open(RES / "exact_validation.json", "w"), indent=1)
print({k: v for k, v in out.items() if k not in ("lp", "zero_gap")})
