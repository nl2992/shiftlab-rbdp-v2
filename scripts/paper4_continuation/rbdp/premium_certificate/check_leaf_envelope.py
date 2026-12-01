"""Independent checks of the leaf envelope: an HMM forward filter (not the spin expansions), random and exhaustive query gaps, and the solver."""
import itertools
import random
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]
sys.path[:0] = [str(ROOT / "paper/p4_tmlr/supplement/audits"), str(ROOT / "src")]
import leaf_certificate as C

def filt(gaps, signs, r, g):
    """(D_m, spin means after each label) by forward filtering: x_before = rho^gap * x_after; D multiplies (1 + a s x)."""
    a, rho = g ** .5, -r
    x, D, first = 0.0, 1.0, True
    for gap, s in zip(gaps, signs):
        x = x if first else x * rho ** gap
        first = False
        D *= 1 + a * s * x
        x = (x + a * s) / (1 + a * s * x)
    return D, x

def check(gaps, signs, r, g, B):
    m = len(signs)
    D, x = filt(gaps, signs, r, g)
    a, rho = g ** .5, -r
    tail = sum(max(a * rho ** j * x, 0.0) for j in range(1, 400))
    Gy = g * r / (1 - r * r) * (1 if signs[-1] == -1 else r)
    d = abs(D - 1) - float(C.delta(m, r, g))
    e = D * tail - (Gy + float(C.eps(m, r, g)))
    return d, e, D

rng = random.Random(1)
worst_d = worst_e = -1e9
n = 0
for B in (3, 4, 5, 6):
    for _ in range(12000):
        m = rng.randint(1, B)
        r, g = (rng.uniform(.005, .01), rng.uniform(.4, .5)) if rng.random() < .5 else (rng.uniform(.01, .95), rng.uniform(.05, .99))
        gaps = [1] + [rng.choice([1, 1, 2, 3, 5, 9]) for _ in range(m - 1)]
        s = [rng.choice([-1, 1]) for _ in range(m)]
        d, e, _ = check(gaps, s, r, g, B)
        worst_d, worst_e = max(worst_d, d), max(worst_e, e)
        n += 1
print("random cases", n, "max |D-1| - delta_m: %.2e, max D*tail - (G_y + eps_m): %.2e" % (worst_d, worst_e))
# exhaustive over gaps in 1..4 at the corner, and tightness (how much slack the bound has)
best = -1e9
for m in range(2, 6):
    for gaps in itertools.product((1, 2, 3), repeat=m - 1):
        for s in itertools.product((-1, 1), repeat=m):
            d, e, _ = check((1, *gaps), s, .01, .5, m)
            best = max(best, d, e)
print("exhaustive gaps <= 3, m <= 5 at the corner, largest violation: %.2e" % best)
# monotonicity of every normalised leaf bound on a grid of the rectangle
bad = 0
pts = [(.005 + .005 * i / 10, .4 + .1 * j / 10) for i in range(11) for j in range(11)]
for B in (3, 4, 5, 6):
    for m in range(B + 1):
        for y in (0, 1):
            L = {p: float(C.leaf(B, m, y, *p)) for p in pts}
            bad += sum(L[(a, b)] > L[(a2, b2)] + 1e-12 for (a, b) in pts for (a2, b2) in pts if a2 >= a and b2 >= b)
print("monotonicity violations", bad)
