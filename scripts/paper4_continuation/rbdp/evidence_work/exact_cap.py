"""Item 3.2a: two references for the evidence-constrained programme at any rational cap q, K regimes, d = 1.

ExactDP : the Bellman equation of Theorem evlattice in exact fractions on the reachable beliefs. No lattice is assumed: every
          value function is its list of hull vertices, and the query branch is minimised at every candidate kink.
lp_value: sequence-form LP over the full strategy tree (floats, own belief and post-promotion code, no risk state).
Instances (dict): K, A (row-stochastic), e (P(challenger wins | regime)), prior, c, k, T, B, q, alpha, mode, step[z][y], allow (set of (z, used)).
"""
from bisect import bisect_right
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def at(f, x):
    """Value at x of the piecewise-linear function with vertices f = [(x, y), ...]."""
    xs = [p[0] for p in f]
    i = min(max(bisect_right(xs, x) - 1, 0), len(f) - 2)
    (a, u), (b, v) = f[i], f[i + 1]
    return u + (v - u) * (x - a) / (b - a)


def hull(pts):
    best = {}
    for x, y in pts:
        if x not in best or y < best[x]:
            best[x] = y
    h = []
    for p in sorted(best.items()):
        while len(h) > 1 and (h[-1][1] - h[-2][1]) * (p[0] - h[-2][0]) >= (p[1] - h[-2][1]) * (h[-1][0] - h[-2][0]):
            h.pop()
        h.append(p)
    return h


def split(g0, g1, q, causal):
    """Vertices (not yet a hull) of w -> min g0(w0) + g1(w1) s.t. (1-q) w0 + q w1 <= w and, if causal, w0 <= w."""
    seg = [((v - u) / (b - a) / (1 - q), 0, b - a, i) for i, ((a, u), (b, v)) in enumerate(zip(g0, g0[1:]))]
    seg += [((v - u) / (b - a) / q, 1, b - a, i) for i, ((a, u), (b, v)) in enumerate(zip(g1, g1[1:]))]
    seg.sort(key=lambda s: (s[0], -s[1], s[3]))  # ties: g1 first, so w0 is the smallest minimiser
    w0 = w1 = Fr(0)
    stairs = [(Fr(0), Fr(0))]
    for _, side, ln, _ in seg:
        w0, w1 = (w0 + ln, w1) if side == 0 else (w0, w1 + ln)
        stairs.append((w0, w1))
    cand = {((1 - q) * a + q * b): a for a, b in stairs}  # w -> staircase w0
    ws = sorted(cand)
    if causal:
        extra = {x for x, _ in g0} | {x for x, _ in g1}
        for (a0, a1), (b0, b1) in zip(stairs, stairs[1:]):  # crossings of the diagonal w0 = w1
            da, db = a0 - a1, b0 - b1
            if da * db < 0:
                s = da / (da - db)
                extra.add(a0 + s * (b0 - a0))
        ws = sorted(set(ws) | extra)
    f0 = sorted(cand.items())
    out = []
    for w in ws:
        x0 = at(f0, w)
        if causal:
            x0 = min(x0, w)
        x1 = min(Fr(1), (w - (1 - q) * x0) / q)
        out.append((w, at(g0, x0) + at(g1, x1)))
    return out


class ExactDP:
    def __init__(self, I):
        self.I, self.W, self.Jm, self.rows = I, {}, {}, []

    def prop(self, b):
        A = self.I["A"]
        return tuple(sum(b[i] * A[i][j] for i in range(len(b))) for j in range(len(b)))

    def pos(self, b):
        return sum(x * y for x, y in zip(b, self.I["e"]))

    def post(self, b, y):
        w = [x * (e if y else 1 - e) for x, e in zip(b, self.I["e"])]
        s = sum(w)
        return self.prop(tuple(x / s for x in w)) if s else None

    def J(self, t, a, n, b):
        if t > self.I["T"] or b is None:
            return Fr(0)
        key = (t, a, n, b)
        if key not in self.Jm:
            self.Jm[key] = min(self.stay(t, x, n, b) + self.I["k"] * (x != a) for x in (0, 1))
        return self.Jm[key]

    def stay(self, t, a, n, b):
        p = self.pos(b)
        base = p if a == 0 else 1 - p
        v = base + self.J(t + 1, a, n, self.prop(b))
        if n:
            v = min(v, base + self.I["c"] + (1 - p) * self.J(t + 1, a, n - 1, self.post(b, 0)) + p * self.J(t + 1, a, n - 1, self.post(b, 1)))
        return v

    def V(self, t, n, b, z):
        I = self.I
        if t > I["T"] or b is None:
            return [(Fr(0), Fr(0)), (Fr(1), Fr(0))]
        key = (t, n, b, z)
        if key in self.W:
            return self.W[key]
        p = self.pos(b)
        pts = [(x, p + y) for x, y in self.V(t + 1, n, self.prop(b), z)]
        if n:
            g = []
            for y, py in ((0, 1 - p), (1, p)):
                f = self.V(t + 1, n - 1, self.post(b, y), I["step"][z][y])
                g.append([(x, py * v) for x, v in f])
            pts += [(x, p + I["c"] + v) for x, v in split(g[0], g[1], I["q"], I["mode"] == "causal")]
        if (z, I["B"] - n) in I["allow"]:
            pts.append((Fr(1), I["k"] + self.stay(t, 1, n, b)))
        self.W[key] = h = hull(pts)
        self.rows.append((n, h))
        return h

    def value(self):
        I = self.I
        return at(self.V(1, I["B"], self.prop(tuple(I["prior"])), 0), I["alpha"])


def lattice(q, n):
    L = {Fr(0), Fr(1)}
    for _ in range(n):
        L = {(1 - q) * x + q * y for x in L for y in L}
    return L


def off_lattice(dp):
    """Hull vertices that are true kinks and lie outside L_n."""
    Ls = [lattice(dp.I["q"], n) for n in range(dp.I["B"] + 1)]
    bad = 0
    for n, h in dp.rows:
        for (x0, y0), (x, y), (x2, y2) in zip(h, h[1:], h[2:]):
            if (y - y0) * (x2 - x) != (y2 - y) * (x - x0) and x not in Ls[n]:
                bad += 1
    return bad


def lp_value(I):
    f = lambda v: np.array([[float(x) for x in r] for r in v]) if isinstance(v[0], (list, tuple)) else np.array([float(x) for x in v])  # noqa: E731
    A, e, T, B, c, k, q = f(I["A"]), f(I["e"]), I["T"], I["B"], float(I["c"]), float(I["k"]), float(I["q"])

    def post_cost(t, a, n, m):
        """Optimal cost from round t for unnormalised regime masses m before round t, action a already chosen for round t."""
        lose = (m * e).sum() if a == 0 else (m * (1 - e)).sum()

        def nxt(t2, n2, m2):
            return 0.0 if t2 > T else min(post_cost(t2, x, n2, m2) + k * (x != a) * m2.sum() for x in (0, 1))
        v = lose + nxt(t + 1, n, m @ A)
        if n:
            v = min(v, lose + c * m.sum() + nxt(t + 1, n - 1, (m * (1 - e)) @ A) + nxt(t + 1, n - 1, (m * e) @ A))
        return v

    nodes, stack = [], [(1, B, f(I["prior"]) @ A, 0, None, None)]
    kids = []
    while stack:
        t, n, m, z, par, slot = stack.pop()
        i = len(nodes)
        nodes.append((t, n, m, z, par, slot))
        kids.append([None] * 3)
        if par is not None:
            kids[par][slot] = i
        if t < T:
            stack.append((t + 1, n, m @ A, z, i, 0))
            if n:
                stack.append((t + 1, n - 1, (m * (1 - e)) @ A, I["step"][z][0], i, 1))
                stack.append((t + 1, n - 1, (m * e) @ A, I["step"][z][1], i, 2))
    K = len(nodes)
    cost, ub = np.zeros(5 * K), [None] * (5 * K)
    Eq, Ub, be, bb = [], [], [], []
    for i, (t, n, m, z, par, slot) in enumerate(nodes):
        w, qu, pr, Z, M = range(5 * i, 5 * i + 5)
        cost[w], cost[qu] = (m * e).sum(), (m * e).sum() + c * m.sum()
        ok = (z, B - n) in I["allow"]
        cost[pr] = k * m.sum() + post_cost(t, 1, n, m) if ok else 0.0
        ub[pr] = None if ok else 0.0
        if n == 0:
            ub[qu] = 0.0
        row = [(w, 1.0), (qu, 1.0), (pr, 1.0)]
        if par is not None:
            row.append((5 * par + (0 if slot == 0 else 1), -1.0))
        Eq.append(row), be.append(1.0 if par is None else 0.0)
        row = [(Z, -1.0), (pr, 1.0), (M, 1.0)]
        if kids[i][0] is not None:
            row.append((5 * kids[i][0] + 3, 1.0))
        Ub.append(row), bb.append(0.0)
        if kids[i][1] is not None:
            z0, z1 = 5 * kids[i][1] + 3, 5 * kids[i][2] + 3
            Ub.append([(M, -1.0), (z0, 1 - q), (z1, q)]), bb.append(0.0)
            if I["mode"] == "causal":
                Ub.append([(M, -1.0), (z0, 1.0)]), bb.append(0.0)
    Ub.append([(3, 1.0)]), bb.append(float(I["alpha"]))
    mk = lambda R: coo_matrix(([v for r in R for _, v in r], ([i for i, r in enumerate(R) for _ in r], [j for r in R for j, _ in r])), shape=(len(R), 5 * K))  # noqa: E731
    r = linprog(cost, A_ub=mk(Ub), b_ub=bb, A_eq=mk(Eq), b_eq=be, bounds=[(0, u) for u in ub], method="highs",
                options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
    assert r.status == 0, r.message
    return r.fun
