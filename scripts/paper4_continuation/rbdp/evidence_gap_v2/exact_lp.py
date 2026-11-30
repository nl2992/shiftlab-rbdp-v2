"""Independent exact value of evidence-constrained RB-DP on small cells: one LP over the whole strategy tree.

Shares no code with the solvers. Variables are realisation weights of promote / wait / query at every public history and
the worst-case risk-to-go Z of each history. Beliefs are exact; the post-promotion value is a plain recursion over exact
beliefs. ``brute_risk`` evaluates a strategy's risk under every deterministic adaptive null by enumeration.
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


class Model:
    def __init__(self, T, B, t01, t10, e0, e1, prior1=0.5, c=0.0, k=0.0):
        self.T, self.B, self.t01, self.t10, self.e0, self.e1, self.c, self.k = T, B, t01, t10, e0, e1, c, k
        self.b1 = self.prop(prior1)
        self.memo = {}

    def prop(self, b):
        return (1 - b) * self.t01 + b * (1 - self.t10)

    def pos(self, b):
        return (1 - b) * self.e0 + b * self.e1

    def post(self, b, y):
        num = b * (self.e1 if y else 1 - self.e1)
        den = num + (1 - b) * (self.e0 if y else 1 - self.e0)
        return self.prop(num / den)

    def J(self, t, a, n, b):
        """Optimal post-promotion cost from round t with action a deployed before it."""
        if t > self.T:
            return 0.0
        key = (t, a, n, round(b, 14))
        if key not in self.memo:
            self.memo[key] = min(self._stay(t, a2, n, b) + self.k * (a2 != a) for a2 in (0, 1))
        return self.memo[key]

    def _stay(self, t, a, n, b):
        p = self.pos(b)
        base = p if a == 0 else 1 - p
        v = base + self.J(t + 1, a, n, self.prop(b))
        if n:
            v = min(v, base + self.c + (1 - p) * self.J(t + 1, a, n - 1, self.post(b, 0))
                    + p * self.J(t + 1, a, n - 1, self.post(b, 1)))
        return v

    def P(self, t, n, b):
        return self.k + self._stay(t, 1, n, b)


def solve_lp(m: Model, alpha, allow, mode="causal", sense_value=True):
    """Minimal cost over strategies whose first promotion happens only at histories with allow(labels) true.

    ``allow`` sees the tuple of released labels. Returns the optimal cost."""
    nodes, stack = [], [(1, m.B, m.b1, 1.0, (), None, None)]
    # node: t, n, belief, alternative probability of its labels, labels, parent index, incoming variable (parent, kind)
    while stack:
        t, n, b, pr, lab, par, kind = stack.pop()
        i = len(nodes)
        nodes.append((t, n, b, pr, lab, par, kind))
        if t < m.T:
            stack.append((t + 1, n, m.prop(b), pr, lab, i, 0))
            if n:
                p = m.pos(b)
                stack.append((t + 1, n - 1, m.post(b, 0), pr * (1 - p), (*lab, 0), i, 1))
                stack.append((t + 1, n - 1, m.post(b, 1), pr * p, (*lab, 1), i, 1))
    K = len(nodes)  # variables per node: wait, query, promote, Z, M
    W, Q, PR, Z, M = range(5)
    v = lambda i, a: 5 * i + a  # noqa: E731
    cost = np.zeros(5 * K)
    ub = [None] * (5 * K)
    Er, Ec, Ev, be = [], [], [], []
    Ar, Ac, Av, bb = [], [], [], []
    kids = [[None, None, None] for _ in range(K)]
    for i, (t, n, b, pr, lab, par, kind) in enumerate(nodes):
        if par is not None:
            kids[par][0 if kind == 0 else 1 + lab[-1]] = i
    for i, (t, n, b, pr, lab, par, kind) in enumerate(nodes):
        p = m.pos(b)
        cost[v(i, W)] = pr * p
        cost[v(i, Q)] = pr * (p + m.c)
        cost[v(i, PR)] = pr * m.P(t, n, b)
        if n == 0:
            ub[v(i, Q)] = 0.0
        if not allow(lab):
            ub[v(i, PR)] = 0.0
        row = len(be)
        for a in (W, Q, PR):
            Er.append(row), Ec.append(v(i, a)), Ev.append(1.0)
        if par is None:
            be.append(1.0)
        else:
            Er.append(row), Ec.append(v(par, W if kind == 0 else Q)), Ev.append(-1.0)
            be.append(0.0)
        # Z(i) >= x_promote + Z(wait child) + M(i)
        row = len(bb)
        for col, val in ((v(i, Z), -1.0), (v(i, PR), 1.0), (v(i, M), 1.0)):
            Ar.append(row), Ac.append(col), Av.append(val)
        if kids[i][0] is not None:
            Ar.append(row), Ac.append(v(kids[i][0], Z)), Av.append(1.0)
        bb.append(0.0)
        if kids[i][1] is not None:
            z0, z1 = v(kids[i][1], Z), v(kids[i][2], Z)
            for coef in ([(z0, 1.0)] if mode == "causal" else []), [(z0, 0.5), (z1, 0.5)]:
                if not coef:
                    continue
                row = len(bb)
                Ar.append(row), Ac.append(v(i, M)), Av.append(-1.0)
                for col, val in coef:
                    Ar.append(row), Ac.append(col), Av.append(val)
                bb.append(0.0)
    row = len(bb)
    Ar.append(row), Ac.append(v(0, Z)), Av.append(1.0)
    bb.append(alpha)
    A = coo_matrix((Av, (Ar, Ac)), shape=(len(bb), 5 * K))
    E = coo_matrix((Ev, (Er, Ec)), shape=(len(be), 5 * K))
    r = linprog(cost, A_ub=A, b_ub=bb, A_eq=E, b_eq=be, bounds=[(0, u) for u in ub], method="highs")
    assert r.status == 0, r.message
    return (r.fun, r.x, nodes) if not sense_value else r.fun


def brute_risk(m: Model, x, nodes):
    """Largest promotion probability of the LP strategy over all deterministic adaptive nulls p(h) in {0, 1/2}."""
    q_nodes = [i for i, nd in enumerate(nodes) if x[5 * i + 1] > 1e-12]
    idx = {i: j for j, i in enumerate(q_nodes)}
    par = [(nd[5], nd[6], nd[4]) for nd in nodes]
    best = 0.0
    for ps in itertools.product((0.0, 0.5), repeat=len(q_nodes)):
        reach = np.zeros(len(nodes))
        tot = 0.0
        for i in range(len(nodes)):  # parents precede children
            pi, kind, lab = par[i]
            if pi is None:
                reach[i] = 1.0
            elif kind == 0:
                reach[i] = reach[pi]
            elif pi in idx:
                reach[i] = reach[pi] * (ps[idx[pi]] if lab[-1] else 1 - ps[idx[pi]])
            tot += reach[i] * x[5 * i + 2]
        best = max(best, tot)
    return best


ALLOW = {
    "U": lambda lab: True,
    "E1": lambda lab: len(lab) >= 1,
    "W1": lambda lab: 1 in lab,
    "M2": lambda lab: len(lab) >= 2,
    "LW": lambda lab: bool(lab) and lab[-1] == 1,
    "G": lambda lab: 1.5 ** sum(lab) * 0.5 ** (len(lab) - sum(lab)) >= 2.0 - 1e-12,
    "NONE": lambda lab: False,
}
