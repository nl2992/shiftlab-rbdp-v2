"""WP4: each assumption behind the risk lattice is needed. Exact (rational) parametric checks of the counterexamples.

Each programme is max gain(w) over the split of one query (c = k = 0, one label left), solved by enumerating the vertices of
its polytope in exact rationals at a grid of budgets; a breakpoint at w* is certified by a strict change of slope there.
"""
import itertools
import json
from fractions import Fraction as F
from pathlib import Path


def lp_max(obj, A, b):
    """max obj.x s.t. A x <= b over the vertices (exact)."""
    n, best = len(obj), None
    for rows in itertools.combinations(range(len(A)), n):
        M = [list(A[i]) + [b[i]] for i in rows]
        ok = True
        for c in range(n):
            piv = next((r for r in range(c, n) if M[r][c] != 0), None)
            if piv is None:
                ok = False
                break
            M[c], M[piv] = M[piv], M[c]
            M[c] = [v / M[c][c] for v in M[c]]
            for r in range(n):
                if r != c and M[r][c] != 0:
                    M[r] = [x - M[r][c] * y for x, y in zip(M[r], M[c])]
        if not ok:
            continue
        x = [M[r][n] for r in range(n)]
        if all(sum(a * v for a, v in zip(A[i], x)) <= b[i] for i in range(len(A))):
            val = sum(o * v for o, v in zip(obj, x))
            best = val if best is None else max(best, val)
    return best


def box(n):
    A, b = [], []
    for i in range(n):
        e = [F(0)] * n
        e[i] = F(1)
        A += [e, [-v for v in e]]
        b += [F(1), F(0)]
    return A, b


def slopes(G, w, h=F(1, 1000)):
    return (G(w) - G(w - h)) / h, (G(w + h) - G(w)) / h


out = {}

# 0. RB-DP itself (adaptive null, q = 1/2): breakpoints only in {0, 1/2, 1}
def rbdp(p):
    def G(w):
        A, b = box(2)
        A += [[F(1), F(0)], [F(1, 2), F(1, 2)]]
        b += [w, w]
        return lp_max([(1 - p) * F(1, 3), p * F(2, 3)], A, b)
    return G
bad = []
for p in (F(1, 7), F(2, 5), F(5, 9), F(9, 11)):
    G = rbdp(p)
    for i in range(1, 60):
        w = F(i, 60)
        a, c = slopes(G, w)
        if a != c and w != F(1, 2):
            bad.append((str(p), str(w)))
assert not bad
out["rbdp_breakpoints"] = "only 1/2, for every belief tried"

# 1. Constraint under the same law as the objective (C-POMDP / RC-POMDP style split weights P(y | beta)): breakpoint at p
for p in (F(1, 7), F(2, 5), F(5, 9), F(9, 11)):
    def G(w, p=p):
        A, b = box(2)
        A += [[1 - p, p]]
        b += [w]
        return lp_max([-(1 - p), p], A, b)  # promotion gains 1 after a win and loses 1 after a loss
    a, c = slopes(G, p)
    assert a == 1 and c == 0
out["same_law"] = "breakpoint at w = P(win | beta) for each belief: 1/7, 2/5, 5/9, 9/11"

# 2. Objective robust over two laws (gain = min over laws): breakpoint at 2/3
def G2(w):
    A, b = box(2)
    A = [r + [F(0)] for r in A] + [[F(1), F(0), F(0)], [F(1, 2), F(1, 2), F(0)], [F(0), F(-1), F(1)], [F(-3), F(0), F(1)]]
    b = b + [w, w, F(0), F(0)]  # z <= w1 (law 1 gains only after a win), z <= 3 w0 (law 2 only after a loss)
    return lp_max([F(0), F(0), F(1)], A, b)
a, c = slopes(G2, F(2, 3))
assert a == F(3, 2) and c == 0
out["robust_objective"] = "breakpoint at 2/3, slopes 3/2 and 0"

# 3. Three outcomes, null = segment between (1/2,1/4,1/4) and (1/4,0,3/4): breakpoint 5/8, generated points are k/4
P1, P2 = [F(1, 2), F(1, 4), F(1, 4)], [F(1, 4), F(0), F(3, 4)]
gen = {sum(p * x for p, x in zip(P, v)) for P in (P1, P2) for v in itertools.product((0, 1), repeat=3)}
def G3(w):
    A, b = box(3)
    A += [P1, P2]
    b += [w, w]
    return lp_max([F(1), F(1, 10), F(1)], A, b)
a, c = slopes(G3, F(5, 8))
assert F(5, 8) not in gen and a != c
out["three_outcomes"] = f"breakpoint 5/8 (slopes {a}, {c}); one-step averages are {sorted(map(str, gen))}"

# 4. Terminal risk not in {0, 1} (a cost-valued constraint, promotion charges kappa): breakpoint kappa/2
for kap in (F(3, 7), F(5, 11)):
    def G4(w, kap=kap):
        A = [[F(1), F(0)], [-F(1), F(0)], [F(0), F(1)], [F(0), -F(1)], [kap, F(0)], [kap / 2, kap / 2]]
        b = [F(1), F(0), F(1), F(0), w, w]
        return lp_max([F(1, 10), F(1)], A, b)
    a, c = slopes(G4, kap / 2)
    assert a != c
out["terminal_charge"] = "breakpoint kappa/2 for kappa = 3/7, 5/11"

# 5. Null cap depending on the belief through the history's filtered state (cap q(beta)): breakpoint q(beta)
for q in (F(2, 7), F(3, 8), F(4, 9)):
    def G5(w, q=q):
        A, b = box(2)
        A += [[F(1), F(0)], [1 - q, q]]
        b += [w, w]
        return lp_max([F(1, 10), F(1)], A, b)
    a, c = slopes(G5, q)
    assert a != c
out["belief_dependent_cap"] = "breakpoint at q(beta)"
p = Path(__file__).resolve().parents[4] / "docs/paper4_continuation/rbdp/results/lattice_assumptions.json"
json.dump(out, open(p, "w"), indent=1)
print(json.dumps(out, indent=1))
