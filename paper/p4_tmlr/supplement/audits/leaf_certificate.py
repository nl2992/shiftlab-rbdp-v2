"""Exact rational certificate for Theorem 3(3), B = 3,...,6: the leaf envelope of the appendix, evaluated at the corner r = 1/100, g = 1/2.

For J = {j_1 < ... < j_k} in [m], p(J) = sum of j_{2l} - j_{2l-1}.
  delta_m = sum over even |J| >= 2 of g^{|J|/2} r^{p(J)}
  eps_m   = sum over odd |J|, J != {m}, of g^{(|J|+1)/2} r^{p(J) + m - max J + 1} / (1 - r)
Leaf bound, for m labels, latest label y and at least z = 1 - y zeros, in units of g r:
  (B+1)/(B+1-m+2z) * [G_y + eps_m + (1 + delta_m)(B - m) v_1]/(g r),  and B v_1/(g r) for m = 0.
The largest one bounds VOI_causal/(alpha g r) on the whole rectangle, because every term increases in r and g.
"""
from fractions import Fraction as F
from itertools import combinations

R, G = F(1, 100), F(1, 2)


def p(J):
    return sum(J[i + 1] - J[i] for i in range(0, len(J) - 1, 2))


def delta(m, r, g):
    return sum(g ** (k // 2) * r ** p(J) for k in range(2, m + 1, 2) for J in combinations(range(1, m + 1), k))


def eps(m, r, g):
    return sum(g ** ((k + 1) // 2) * r ** (p(J) + m - J[-1] + 1) for k in range(1, m + 1, 2) for J in combinations(range(1, m + 1), k) if J != (m,)) / (1 - r)


def leaf(B, m, y, r=R, g=G):
    """Leaf bound / (g r) for m labels with latest label y (y is ignored for m = 0)."""
    v1 = g * r / (2 * (1 - r))
    if m == 0:
        return B * v1 / (g * r)
    Gy = g * r / (1 - r * r) * (1 if y == 0 else r)
    z = 1 - y
    return F(B + 1, B + 1 - m + 2 * z) * (Gy + eps(m, r, g) + (1 + delta(m, r, g)) * (B - m) * v1) / (g * r)


def witness(B, r=R):
    return F(B + 1, 2) - (r**4 + (B - 2) * r**3) / 2


PUBLISHED = {3: (F(5360, 3333), F(19, 101)), 4: (F(62875, 29997), F(13, 84)), 5: (F(60400, 23331), F(40, 303)), 6: (F(41125, 13332), F(13, 118))}

if __name__ == "__main__":
    for B, (c_pub, rho_pub) in PUBLISHED.items():
        rows = [(m, y, leaf(B, m, y)) for m in range(B + 1) for y in ((0,) if m == 0 else (0, 1))]
        best = max(rows, key=lambda t: t[2])
        assert best[:2] == (1, 0) and best[2] == c_pub
        rho = 1 - c_pub / witness(B)
        assert rho > rho_pub
        print(f"B={B}: largest leaf (m,y)=(1,0): {c_pub} = {float(c_pub):.5f}; witness/(gr) >= {float(witness(B)):.6f}; rho >= {float(rho):.4f} > {rho_pub} = {float(rho_pub):.4f}")
        print("   " + "; ".join(f"m={m}" + ("" if m == 0 else f",y={y}") + f": {float(v):.4f}" for m, y, v in rows))
