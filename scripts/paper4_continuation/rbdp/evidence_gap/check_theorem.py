"""Assert the evidence-bar gap theorem on solver values (exact on reachable beliefs, float64).

Part 1: B in {1, 2}, one-win bar, T = 32: gap / (alpha g r) -> 1 / (2 (1 + r)).
Part 2: r below r_0(B), T = 3B: alpha g r (m/2 - 1/16) <= gap, both for the safe class and the i.i.d.-calibrated class;
        without the latest-win condition: alpha g r (m/2 - 17/16) <= gap.
Part 3: alpha <= 2^-m: stake-1 gate gap <= alpha g r (m/2 + 1/(2(B+2)) + 1/8).
Usage: uv run --no-sync python .../check_theorem.py
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np

from evidence_gap import Evidence, Solver, model


class NoLatestWin(Evidence):
    """At least `need` released labels before the first promotion; the latest label may be a loss."""

    def value_f(self, t, b, n, flag):
        return super().value_f(t, b, n, 1)


def gap_units(m, V_star, cls, mode, need, stake1=False):
    s = cls(m, mode, need, stake1)
    return (float(s.value_f(1, m.prop(m.prior), m.B, 0)[m.j_alpha]) - V_star)


def setup(eta, e, T, B, alpha):
    m = model(eta, e, T, B, alpha)
    V = float(Solver(m, "causal").value(1, m.prop(m.prior), B)[m.j_alpha])
    r, g = 2 * eta - 1, (1 - 2 * e) ** 2
    return m, V, float(alpha) * g * r, r


n_checks, worst = 0, {"low": np.inf, "low_nolatest": np.inf, "up": np.inf}
for B in (1, 2):
    for eta in (0.6, 2 / 3, 3 / 4, 0.9):
        for alpha in (Fraction(1, 10), Fraction(1, 2)):
            m, V, unit, r = setup(eta, 0.1, 32, B, alpha)
            got, want = gap_units(m, V, Evidence, "causal", 1) / unit, 1 / (2 * (1 + r))
            tol = 1e-3 if eta == 0.9 else 1e-6  # finite horizon, r = 0.8
            print(f"part1 B={B} eta={eta:.4g} alpha={alpha}: gap/unit={got:.6f} formula={want:.6f}")
            assert abs(got - want) < tol
            n_checks += 1

for B in (1, 2, 3, 4):
    r0 = 1 / (16 * (B + 2) * (6 * B**3 + 3 * B + 2))
    for g in (0.04, 0.45, 0.81):
        for alpha in (Fraction(1, 20), Fraction(1, 4), Fraction(1, 1)):
            eta, e = (1 + 0.99 * r0) / 2, (1 - g**0.5) / 2
            m, V, unit, r = setup(eta, e, 3 * B, B, alpha)
            for need in range(1, B + 1):
                low = unit * (need / 2 - 1 / 16)
                for mode in ("causal", "iid"):
                    d = gap_units(m, V, Evidence, mode, need) / unit - (need / 2 - 1 / 16)
                    worst["low"] = min(worst["low"], d)
                    d2 = gap_units(m, V, NoLatestWin, mode, need) / unit - (need / 2 - 17 / 16)
                    worst["low_nolatest"] = min(worst["low_nolatest"], d2)
                    n_checks += 2
                if float(alpha) <= 2**-need:
                    off = abs(gap_units(m, V, Evidence, "causal", need) / unit - need / 2)
                    assert off <= 1e-3, (B, g, alpha, need, off)  # best evidence-bar strategy: alpha g r m / 2
                    n_checks += 1
                    d = (need / 2 + 1 / (2 * (B + 2)) + 1 / 8) - gap_units(m, V, Evidence, "causal", need, True) / unit
                    worst["up"] = min(worst["up"], d)
                    n_checks += 1
        print(f"part2/3 B={B} g={g} done; smallest slack so far (units of alpha g r): {worst}", flush=True)
assert min(worst.values()) > 0, worst
print(f"ALL PASS: {n_checks} checks; smallest slack {worst}")
