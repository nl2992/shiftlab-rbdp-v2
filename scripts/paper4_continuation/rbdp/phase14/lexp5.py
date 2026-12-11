"""P5 with lexicographic tie-breaking: among the cost-optimal IID policies, the one with the lowest adaptive risk.

The IID programme often has many optimal policies with equal cost and different adaptive risk, and the sparse solver executes an arbitrary
one (it never plays a budget that lies on a straight piece of the value function, it mixes the two end vertices). P5r's repair uses the
adaptive risk of that policy, so an arbitrary choice can weaken P5r. LexP5 re-solves the execution by a forward recursion: at every reachable
(t, n, budget, belief) it considers all choices whose one-step value is within TOL of the optimum (query or not, every lattice split w0,
every lattice budget on the straight piece containing the current budget) and keeps the one with the lowest adaptive risk. The cost is
unchanged up to T * TOL. Only P5 / P5r use this; RB-DP is untouched.
"""
import numpy as np

from p14lib import _Maps
from shiftlab.paper4.risk_budget_dp_sparse import _eval

TOL = 1e-9


class TooLarge(Exception):
    pass


class LexP5:
    def __init__(self, sol, cap=400000):
        self.s, self.evl, self.lo = sol["s"], sol["evl"], sol["lo"]
        self.cfg, self.N, self.B, self.T = self.s.cfg, self.s.N, self.s.cfg.B, self.s.cfg.T
        self.cap, self.nodes, self.memo, self.dir = cap, {}, {}, {}

    def node(self, t, n, b):
        key = (t, n, round(b, 12))
        h = self.nodes.get(key)
        if h is None:
            s = self.s
            mp = _Maps(s, np.array([b]))
            P, pq = s._promote_cost(n, mp, s.J[t + 1])
            V, dec = s._step_sparse(n, mp, P, s.Vup[t + 1][n], s.Vup[t + 1][n - 1] if n else None, decisions=True)
            h = self.nodes[key] = dict(mp=mp, P=float(P[0]), pq=bool(pq[0]), V=V, Vnq=dec["Vnq"], Qc=dec["Qc"], sp=dec["split"],
                                       promote_n=bool(dec["promote_n"][0]))
        return h

    @staticmethod
    def _e(F, x, W):
        x = np.atleast_1d(np.asarray(x, np.int64))
        return _eval(F, np.zeros(len(x), np.int64), x, W)

    def direct(self, t, n, x, b):
        """Lowest adaptive risk among the cost-optimal one-step choices at exactly budget x: (cost, rc, ri, action, w0)."""
        key = (t, n, x, round(b, 12))
        h = self.dir.get(key)
        if h is not None:
            return h
        if len(self.dir) > self.cap:
            raise TooLarge
        N, W = self.N, self.N + 1
        d = self.node(t, n, b)
        mp = d["mp"]
        pos = float(mp.pos[0])
        if x == N and d["promote_n"]:
            h = (self.evl._promote_exact(t, n, dict(mp=mp, pq=d["pq"])), 1.0, 1.0, "promote", None)
            self.dir[key] = h
            return h
        vn = float(self._e(d["Vnq"], x, W)[0])
        vq = self.cfg.c + float(self._e(d["Qc"], x, W)[0]) if d["Qc"] is not None else np.inf
        best = None
        if vn <= min(vn, vq) + TOL:
            c, rc, ri, _ = self.pre(t + 1, n, x, float(mp.bn[0]))
            best = (pos + c, rc, ri, "n", None)
        if vq <= min(vn, vq) + TOL:
            sp = d["sp"]
            g = max(1, N // 2 ** (n - 1))
            base = int(sp.w0(np.zeros(1, np.int64), np.array([x]))[0])
            w0 = np.arange(0, min(N, 2 * x) + 1)
            val = self._e(sp.A, w0, W) + self._e(sp.Bm, np.minimum(N, 2 * x - w0), W)
            tied = w0[val <= val.min() + TOL]
            keep = {int(tied[0]), int(tied[-1]), int(tied[np.argmin(np.abs(tied - x))]), base} | {int(v) for v in tied if v % g == 0}
            w0 = np.array(sorted(v for v in keep if val[v] <= val.min() + TOL))
            val = val[w0]
            p0, p1 = float(mp.p0[0]), float(mp.p1[0])
            for v in w0:
                i1 = min(N, 2 * x - int(v))
                c0, r0, q0, _ = self.pre(t + 1, n - 1, int(v), float(mp.b0[0]))
                c1, r1, q1, _ = self.pre(t + 1, n - 1, i1, float(mp.b1[0]))
                r = max(r0, 0.5 * (r0 + r1))
                if best is None or r < best[1] - 1e-13:
                    best = (pos + self.cfg.c + p0 * c0 + p1 * c1, r, 0.5 * (q0 + q1), "q", int(v))
        self.dir[key] = best
        return best

    def support(self, t, n, j0, j1, b):
        """Lattice budgets on the straight hull pieces meeting [j0, j1] that are themselves optimal one-step points."""
        N, W = self.N, self.N + 1
        d = self.node(t, n, b)
        vx = d["V"].x
        a, z = int(vx[max(0, np.searchsorted(vx, j0, side="right") - 1)]), int(vx[min(len(vx) - 1, np.searchsorted(vx, j1))])
        g = max(1, N // 2 ** n)
        xs = np.array(sorted({a, z} | {v for v in range(0, N + 1, g) if a < v < z} | {int(v) for v in vx if a < v < z}
                             | {int(j) for j in (j0, j1) if a < j < z and int(j) == j}))
        f = float(d["mp"].pos[0]) + np.minimum(self._e(d["Vnq"], xs, W), (self.cfg.c + self._e(d["Qc"], xs, W)) if d["Qc"] is not None else np.inf)
        if xs[-1] == N:
            f[-1] = min(f[-1], d["P"])
        return [int(x) for x, ok in zip(xs, f <= self._e(d["V"], xs, W) + TOL) if ok or x in (a, z)]

    def pre(self, t, n, j, b):
        """(cost, rc, ri, mixture) at budget j: mixture = [(probability, x)] over optimal points; minimises rc."""
        if t > self.T:
            return (0.0, 0.0, 0.0, None)
        key = (t, n, j, round(b, 12))
        h = self.memo.get(key)
        if h is None:
            pts = self.support(t, n, j, j, b)
            vals = {x: self.direct(t, n, x, b) for x in pts}
            best = None
            for x in pts:
                for y in pts:
                    if x <= j <= y and (x < y or x == j):
                        lam = 0.0 if x == y else (j - x) / (y - x)
                        r = (1 - lam) * vals[x][1] + lam * vals[y][1]
                        if best is None or r < best[0] - 1e-13:
                            best = (r, x, y, lam)
            r, x, y, lam = best
            h = self.memo[key] = ((1 - lam) * vals[x][0] + lam * vals[y][0], r, (1 - lam) * vals[x][2] + lam * vals[y][2], (x, y, lam))
        return h

    def root_points(self):
        """Root budgets (lattice index, cost, rc, ri) up to alpha, lower hull in rc on each straight piece not needed: interpolated."""
        b = float(self.s.beta1)
        pts = self.support(1, self.B, 0, self.lo, b)
        return [(x,) + self.direct(1, self.B, x, b)[:3] for x in pts]

    def at(self, j):
        return self.pre(1, self.B, j, float(self.s.beta1))[:3]


def plan(sol, ch, alpha, C0, refine=1, cap=400000):
    """Strongest P5r: mixing from the lowest-risk optimal P5, and the largest alpha' (over all lattice budgets and the segments between them)
    whose lowest-risk optimal IID policy has adaptive risk <= alpha. `sol` is solved on a lattice `refine` times finer (solve(ch, alpha / refine))."""
    L = LexP5(sol, cap)
    top = sol["lo"] * refine
    b = float(sol["s"].beta1)
    c5, r5, i5, _ = L.pre(1, ch.B, top, b)
    a = min(1.0, alpha / r5) if r5 > 0 else 1.0
    mix = (a * c5 + (1 - a) * C0, a * r5)
    # feasible set: lower-risk envelope over the root lattice; scan down from alpha
    xs = np.arange(0, top + 1)
    v = {top: (c5, r5)}
    best = (0, C0, 0.0, None)  # (j, cost, rc, mixture)
    get = lambda j: v.setdefault(j, L.pre(1, ch.B, int(j), b)[:2])  # noqa: E731
    if r5 <= alpha + 1e-12:
        best = (top, c5, r5, (top, top, 0.0))
    else:
        for j in xs[::-1][1:]:
            c, r = get(int(j))
            if r <= alpha + 1e-12:
                cu, ru = get(int(j) + 1)
                lam = max(0.0, (alpha - r) / (ru - r)) if ru > alpha else 1.0
                best = (j + lam, (1 - lam) * c + lam * cu, (1 - lam) * r + lam * ru, (int(j), int(j) + 1, lam))
                break
    d = best[1]
    choice = "deflated" if d <= mix[0] else "mixing"
    return L, dict(choice=choice, alpha_prime=float(best[0]) / sol["s"].N, a=a, cost=min(d, mix[0]), risk_causal=best[2] if choice == "deflated" else mix[1],
                   cost_deflated=d, cost_mixing=mix[0], risk_causal_p5=r5, cost_p5=c5, mixture=best[3])


def run_lex(ex, L, plan, alpha, xs, seed):
    """Held-out execution of the plan (executor and post-promotion controller of p14lib.Exec)."""
    rng = np.random.default_rng(seed)
    never = (float(sum(xs[: ex.T])), False, 0)
    if plan["choice"] == "mixing":
        if rng.random() >= plan["a"]:
            return never
        j = L.lo
    else:
        if plan["mixture"] is None or plan["cost_deflated"] >= plan["cost_mixing"] + 1e-15 and plan["alpha_prime"] <= 0:
            return never
        x, y, lam = plan["mixture"]
        j = x if x == y or rng.random() >= lam else y
    evl, t, n, b, cst, used = L.evl, 1, ex.B, float(L.s.beta1), 0.0, 0
    while t <= ex.T:
        x, y, lam = L.pre(t, n, j, b)[3]
        v = x if x == y else (y if rng.random() < lam else x)
        _, _, _, act, w0 = L.direct(t, n, v, b)
        d = L.node(t, n, b)["mp"]
        o = xs[t - 1]
        if act == "promote":
            pc, used = ex._promote(evl, t, n, b, xs, used)
            return cst + pc, True, used
        if act == "q":
            cst += o + ex.c
            n -= 1
            used += 1
            b, j = (float(d.b1[0]), min(L.N, 2 * v - w0)) if o else (float(d.b0[0]), w0)
        else:
            cst += o
            b, j = float(d.bn[0]), v
        t += 1
    return cst, False, used
