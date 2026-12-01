"""3.2c: exact integer test of the e-process gate against the shipped log test with its 1e-12 slack (used <= 64, every win count)."""
import sys
from fractions import Fraction as Fr
from math import log, log1p
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "src"))
from shiftlab.paper4 import risk_budget_dp_evidence as E
tot = bad = ties = tie_bad = noslack_bad = 0
worst = 1e9
for lam in [Fr(i, 24) for i in range(1, 24)] + [Fr(i, 100) for i in (1, 5, 99)]:
    for th in [Fr(2), Fr(10), Fr(20), Fr(3, 2), Fr(4, 3), Fr(1) + lam, (1 + lam) ** 2, (1 + lam) ** 3 * (1 - lam), (1 + lam) ** 7, 1 + lam * lam]:
        if th <= 1:
            continue
        g = E.eprocess_gate(float(th), float(lam))
        for used in range(65):
            for z in range(used + 1):
                e = (1 + lam) ** z * (1 - lam) ** (used - z)
                exact = e >= th
                got = g.allow(z, used)
                tot += 1
                bad += exact != got
                if e == th:
                    ties += 1
                    tie_bad += not got
                else:
                    worst = min(worst, abs(log(float(e)) - log(float(th))))
                noslack_bad += (z * log1p(float(lam)) + (used - z) * log1p(-float(lam)) >= log(float(th))) != exact
print(f"pairs {tot}, shipped test wrong {bad}, exact ties {ties} (wrong {tie_bad}); without the slack wrong {noslack_bad}; closest non-tie {worst:.2e}")
d = E.eprocess_gate()
print("default gate (theta 2, bet 1/2), used <= 64, differs from 3^z >= 2^(used+1):", sum(d.allow(z, u) != (3 ** z >= 2 ** (u + 1)) for u in range(65) for z in range(u + 1)))
