"""Phase 13 comparators: published sequential tests as promotion gates, evaluated exactly in the fitted model.

Statistics (z, larger = more evidence that the challenger wins more than q = 1/2 of disagreements), computed from the
queried labels only (delay 1: a label queried at t is seen before the decision at t + 1):

  HZ      Henzi & Ziegel (2022), binary specialisation of the growth-optimal e-value: per label the e-value
          (1 - y - alt) / (1 - y - q) with boundary q = 1/2 and alternative alt = max(p_hat, q), p_hat = P(Y_t = 1 | beta_t)
          the fitted HMM's prediction (eprob::evalue); z = log E. Textbook: E >= 1/alpha.
  CR-EB, CR-EB2, CR-E, WSR-aG, WSR-PE   from stat_tables.json (computed with comparecast / confseq; see
          make_stat_tables.py). Textbook: LCB > 0 (CR-EB, CR-EB2), E >= 1/alpha (CR-E, WSR-*).
  SMT     Sethi et al. (2026), Algorithm 1 for a binary chain on the queried labels: L = sum_x N_x KL(Q_hat_x || P_x)
          minimised over the null {P(1 | x) <= q for x = 0, 1} (closed form: N_x kl(q_hat_x, q) when q_hat_x > q), threshold
          beta = log(1/alpha) + sum_x log(e (1 + N_x)); z = L - sum_x log(e (1 + N_x)). Textbook: z >= log(1/alpha).

Query schedules: 'front' (query every round until the budget is spent), 'hmm' (query iff p_hat > q and labels remain),
'opt' (cost-optimal controller over (t, n, beta, statistic state); promotion allowed only when z >= tau).
Policy interface and exact evaluators: iid_failure/iidlib.py (risks = exact worst-case adaptive and IID risk; cost =
expected cost under the fitted alternative, same post-promotion controller as RB-DP).
"""
from __future__ import annotations

import json
import math
import sys
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "iid_failure"))
from iidlib import EPS, Chain, Post, cost, risks, walk_states  # noqa: E402

ROOT = HERE.parents[3]
TABLES = ROOT / "docs/paper4_continuation/rbdp/results/phase13/stat_tables.json"
Q = 0.5
RL = 12  # rounding of log-wealth in states
TABLE_METHODS = ("CR-EB", "CR-EB2", "CR-E", "WSR-aG", "WSR-PE")
METHODS = ("HZ",) + TABLE_METHODS + ("SMT",)
SCHEDULES = ("front", "hmm", "opt")


@lru_cache(maxsize=1)
def _tables():
    return json.load(open(TABLES))["tables"]


def smt_counts(labels: str):
    N = [0, 0]
    N1 = [0, 0]
    for a, b in zip(labels, labels[1:]):
        x = int(a)
        N[x] += 1
        N1[x] += int(b)
    return (N[0], N1[0], N[1], N1[1], labels[-1] if labels else "")


def smt_z_counts(u) -> float:
    N, N1 = [u[0], u[2]], [u[1], u[3]]
    L = 0.0
    for x in (0, 1):
        if N[x] and N1[x] / N[x] > Q:
            p = N1[x] / N[x]
            L += N[x] * (p * math.log(p / Q) + ((1 - p) * math.log((1 - p) / (1 - Q)) if p < 1 else 0.0))
    return L - sum(math.log(math.e * (1 + n)) for n in N)


def smt_z(labels: str) -> float:
    return smt_z_counts(smt_counts(labels))


def init_state(method):
    return {"HZ": 0.0, "SMT": (0, 0, 0, 0, "")}.get(method, "")


def update_state(method, u, y, p_hat):
    """Statistic state after a queried label y (p_hat = the HMM prediction for that round)."""
    if method == "HZ":
        return round(u + hz_log_lr(p_hat, y), RL)
    if method == "SMT":
        n0, n01, n1, n11, last = u
        if last == "0":
            n0, n01 = n0 + 1, n01 + y
        elif last == "1":
            n1, n11 = n1 + 1, n11 + y
        return (n0, n01, n1, n11, str(y))
    return u + str(y)


def hz_log_lr(p_hat: float, y: int) -> float:
    alt = max(p_hat, Q)
    return math.log(alt / Q) if y == 1 else math.log((1 - alt) / (1 - Q))


def z_value(method: str, alpha: float, u) -> float:
    """Statistic from the method's state u (log-wealth for HZ, transition counts for SMT, label string otherwise)."""
    if method == "HZ":
        return u
    if method == "SMT":
        return smt_z_counts(u) if u[4] else -math.inf
    if not u:
        return -math.inf
    return _tables()[str(alpha)][u][method]


def textbook_tau(method: str, alpha: float) -> tuple[float, bool]:
    """(tau, strict): promote iff z > tau (strict) or z >= tau."""
    if method in ("CR-EB", "CR-EB2"):
        return 0.0, True
    return math.log(1 / alpha), False


class StatGate:
    """Front-loaded or HMM-informed query rule; promote iff z > tau (+ tie w.p. theta)."""

    def __init__(self, ch: Chain, method: str, alpha: float, sched: str, tau: float, theta: float = 0.0, strict=False):
        assert sched in ("front", "hmm")
        self.ch, self.method, self.alpha, self.sched, self.tau, self.theta = ch, method, alpha, sched, tau, theta
        self.strict = strict
        self.s0 = (ch.beta1(), init_state(method))
        self.name = f"{method}/{sched}"

    def z(self, s):
        return z_value(self.method, self.alpha, s[1])

    def act(self, t, n, s):
        b = s[0]
        kap = 1.0 if n > 0 and (self.sched == "front" or self.ch.pos(b) > Q + EPS) else 0.0
        z = self.z(s)
        if z > self.tau + EPS:
            return 1.0, kap
        if abs(z - self.tau) <= EPS and not self.strict:
            return (1.0 if self.theta is None else self.theta), kap
        return 0.0, kap

    def step(self, s, t, n, ev):
        b, u = s
        _, _, b0, b1, bn = self.ch.branches(b)
        if ev == "n":
            return (bn, u)
        y = int(ev)
        return ((b1 if y else b0), update_state(self.method, u, y, self.ch.pos(b)))


class OptGate:
    """Cost-optimal query/no-query controller; promotion allowed only when z >= tau (gate)."""

    def __init__(self, ch: Chain, post: Post, method: str, alpha: float, tau: float):
        self.ch, self.post, self.method, self.alpha, self.tau = ch, post, method, alpha, tau
        self.s0 = (ch.beta1(), init_state(method))
        self.name = f"{method}/opt"
        self.dec, self.val = {}, {}
        self.value = self._V(1, ch.B, self.s0)

    def z(self, s):
        return z_value(self.method, self.alpha, s[1])

    def step(self, s, t, n, ev):
        return StatGate.step(self, s, t, n, ev)

    def _V(self, t, n, s):
        ch = self.ch
        if t > ch.T:
            return 0.0
        key = (t, n, s)
        hit = self.val.get(key)
        if hit is not None:
            return hit
        b = s[0]
        p0, p1, *_ = ch.branches(b)
        best, choice = None, None
        for q in ((0, 1) if (n > 0 and t < ch.T) else (0,)):
            v = ch.pos(b) + ch.c * q
            if t < ch.T:
                if q:
                    v += p0 * self._V(t + 1, n - 1, self.step(s, t, n, 0)) + p1 * self._V(t + 1, n - 1, self.step(s, t, n, 1))
                else:
                    v += self._V(t + 1, n, self.step(s, t, n, "n"))
            if best is None or v < best - 1e-15:
                best, choice = v, (0, q)
        if self.z(s) >= self.tau - EPS:
            v = self.post.P(t, n, b)
            if v < best - 1e-15:
                best, choice = v, (1, 0)
        self.val[key] = best
        self.dec[key] = choice
        return best

    def act(self, t, n, s):
        a, q = self.dec[(t, n, s)]
        return (1.0, 0.0) if a else (0.0, float(q))


class Activated:
    """Run `pol` with probability a, otherwise never promote (and never query): exact risk a * risk, cost a*c + (1-a)*C0."""

    def __init__(self, pol, a):
        self.pol, self.a = pol, a


def metrics(pol, ch: Chain):
    """Under the fitted alternative: P(promote), E[promotion round; promoted], E[labels used], E[switches]."""
    memo = {}

    def M(t, n, s, b):
        if t > ch.T:
            return (0.0, 0.0, 0.0)
        key = (t, n, s, b)
        hit = memo.get(key)
        if hit is not None:
            return hit
        pi, kap = pol.act(t, n, s)
        pr, tm, lb = pi, pi * t, 0.0
        if pi < 1:
            p0, p1, b0, b1, bn = ch.branches(b)
            r_pr = r_tm = r_lb = 0.0
            if kap < 1:
                a = M(t + 1, n, pol.step(s, t, n, "n"), bn)
                r_pr += (1 - kap) * a[0]
                r_tm += (1 - kap) * a[1]
                r_lb += (1 - kap) * a[2]
            if kap > 0:
                a0 = M(t + 1, n - 1, pol.step(s, t, n, 0), b0)
                a1 = M(t + 1, n - 1, pol.step(s, t, n, 1), b1)
                r_pr += kap * (p0 * a0[0] + p1 * a1[0])
                r_tm += kap * (p0 * a0[1] + p1 * a1[1])
                r_lb += kap * (1 + p0 * a0[2] + p1 * a1[2])
            pr += (1 - pi) * r_pr
            tm += (1 - pi) * r_tm
            lb += (1 - pi) * r_lb
        memo[key] = (pr, tm, lb)
        return memo[key]

    pr, tm, lb = M(1, ch.B, pol.s0, ch.beta1())
    return dict(p_promote=pr, mean_delay=(tm / pr if pr > 1e-12 else None), labels=lb)


def z_levels(pol, ch: Chain):
    return sorted({round(pol.z(s), 10) for (_, _, s) in walk_states(pol, ch) if math.isfinite(pol.z(s))})


def evaluate(pol, ch, post, a=1.0, C0=None):
    ri, rc = risks(pol, ch)
    c = cost(pol, ch, post)
    m = metrics(pol, ch)
    if a < 1:
        c = a * c + (1 - a) * C0
        ri, rc = a * ri, a * rc
        m = dict(p_promote=a * m["p_promote"], mean_delay=m["mean_delay"], labels=a * m["labels"])
    return dict(cost=c, risk_causal=rc, risk_iid=ri, activation=a, **m)


def calibrate_threshold_path(ch, post, method, alpha, sched, C0):
    """Exact adaptive-risk calibration for 'front'/'hmm': for every level tau, the largest tie probability theta with
    risk <= alpha (levels from the top down until even theta = 0 is infeasible), and activation mixing of 'promote iff
    z >= tau'; returns the cheapest candidate (fit-model cost only)."""
    proto = StatGate(ch, method, alpha, sched, math.inf)
    lv = z_levels(proto, ch)
    best = None
    tol = 1e-12
    for tau in reversed(lv):
        mk = lambda th: StatGate(ch, method, alpha, sched, tau, th)  # noqa: E731
        r0 = risks(mk(0.0), ch)[1]
        r1 = risks(mk(1.0), ch)[1]
        cands = []
        if r1 <= alpha + tol:
            cands.append((mk(1.0), 1.0, 1.0))
        elif r0 <= alpha + tol:
            lo, hi = 0.0, 1.0
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                if risks(mk(mid), ch)[1] <= alpha + tol:
                    lo = mid
                else:
                    hi = mid
            cands.append((mk(lo), lo, 1.0))
        if r1 > 0:
            cands.append((mk(1.0), 1.0, min(1.0, alpha / r1)))
        for pol, th, a in cands:
            c = a * cost(pol, ch, post) + (1 - a) * C0
            if best is None or c < best[0] - 1e-13:
                best = (c, pol, th, a, tau)
    if best is None:
        return None
    c, pol, th, a, tau = best
    out = evaluate(pol, ch, post, a, C0)
    out.update(tau=tau, theta=th, n_levels=len(lv))
    return out


def calibrate_opt(ch, post, method, alpha, C0, taus):
    """'opt' schedule: cost-optimal controller per gate level tau, mixed with never-promote at a = min(1, alpha / risk)."""
    best = None
    for tau in taus:
        g = OptGate(ch, post, method, alpha, tau)
        rc = risks(g, ch)[1]
        a = 1.0 if rc <= alpha + 1e-12 else alpha / rc
        c = a * cost(g, ch, post) + (1 - a) * C0
        if best is None or c < best[0] - 1e-13:
            best = (c, g, a, tau)
    c, g, a, tau = best
    out = evaluate(g, ch, post, a, C0)
    out.update(tau=tau, n_levels=len(taus))
    return out


def opt_levels(ch, method, alpha):
    """Gate levels for 'opt': all z values reachable under the front and HMM schedules (and, for HZ, under every
    query pattern is too many; the union of front/hmm levels plus the textbook level is used)."""
    lv = set()
    for sched in ("front", "hmm"):
        lv |= set(z_levels(StatGate(ch, method, alpha, sched, math.inf), ch))
    if method != "HZ":
        for k in range(1, ch.B + 1):
            for i in range(2 ** k):
                lab = format(i, f"0{k}b")
                u = smt_counts(lab) if method == "SMT" else lab
                lv.add(round(z_value(method, alpha, u), 10))
    lv.add(round(textbook_tau(method, alpha)[0], 10))
    return sorted(lv)


def textbook(ch, post, method, alpha, sched, C0):
    tau, strict = textbook_tau(method, alpha)
    if sched == "opt":
        g = OptGate(ch, post, method, alpha, tau + (1e-9 if strict else 0.0))
        out = evaluate(g, ch, post)
    else:
        out = evaluate(StatGate(ch, method, alpha, sched, tau, 1.0, strict=strict), ch, post)
    out.update(tau=tau)
    return out


# ------------------------------------------------------------------------------ grid controller for the 'opt' schedule
import numpy as np  # noqa: E402


def _lerp_cols(tab, loc):
    lo, wt = loc
    return tab[:, lo] * (1.0 - wt) + tab[:, lo + 1] * wt


class GridOptGate:
    """'opt' schedule solved like RB-DP: the cost-optimal query controller under the gate z >= tau is computed on RB-DP's
    belief grid (linear interpolation; post-promotion costs from the same solver tables), and the executed policy decides
    at the exact belief by one-step lookahead against the next-stage grid tables. Its cost and adaptive risk are then
    evaluated exactly on its own forward tree (iidlib.cost / iidlib.risks), as RB-DP's upper bound is.
    Statistic states: label strings (CR-*, WSR-*), transition counts (SMT), or a log-wealth grid with interpolation (HZ)."""

    def __init__(self, ch: Chain, post: Post, method: str, alpha: float, tau: float, hz_grid=(-8.0, 8.0, 801)):
        self.ch, self.post, self.method, self.alpha, self.tau = ch, post, method, alpha, tau
        self.s0 = (ch.beta1(), init_state(method))
        self.name = f"{method}/opt"
        s = post.s
        self.sv = s
        self.mp = s.gmaps
        G = s.G
        T, B = ch.T, ch.B
        if method == "HZ":
            lo, hi, K = hz_grid
            self.L = np.unique(np.concatenate([np.linspace(lo, hi, K), [tau - 1e-9, tau]]))  # sharp gate step
            self.U = None
            gate = self.L >= tau - EPS
            d1 = np.array([hz_log_lr(p, 1) for p in self.mp.pos])
            d0 = np.array([hz_log_lr(p, 0) for p in self.mp.pos])
            self.d = (d0, d1)
        else:
            strs = [""] + [format(i, f"0{k}b") for k in range(1, B + 1) for i in range(2 ** k)]
            us = {}
            for lab in strs:
                u = smt_counts(lab) if method == "SMT" else lab
                us.setdefault(u, len(us))
            self.U = list(us)
            self.uidx = us
            gate = np.array([z_value(method, alpha, u) >= tau - EPS for u in self.U])
            succ = [[0] * len(self.U), [0] * len(self.U)]
            for u, i in us.items():
                for y in (0, 1):
                    v = update_state(method, u, y, 0.5)
                    succ[y][i] = us.get(v, i)  # states beyond B labels are never used
            self.succ = (np.array(succ[0]), np.array(succ[1]))
        self.gate = gate
        R = len(self.L) if method == "HZ" else len(self.U)
        V = {T + 1: [np.zeros((R, G)) for _ in range(B + 1)]}
        for t in range(T, 0, -1):
            Vt = []
            for n in range(B + 1):
                nxt = V[t + 1]
                cont = self.mp.pos[None, :] + _lerp_cols(nxt[n], self.mp.nq)
                if n > 0 and t < T:
                    a0 = _lerp_cols(nxt[n - 1], self.mp.y0)
                    a1 = _lerp_cols(nxt[n - 1], self.mp.y1)
                    if method == "HZ":
                        a0 = self._shift(a0, self.d[0])
                        a1 = self._shift(a1, self.d[1])
                    else:
                        a0, a1 = a0[self.succ[0]], a1[self.succ[1]]
                    cq = self.mp.pos[None, :] + ch.c + self.mp.p0[None, :] * a0 + self.mp.p1[None, :] * a1
                    cont = np.minimum(cont, cq)
                Pt = s.P[t][n][None, :]
                cont = np.where(gate[:, None], np.minimum(cont, Pt), cont)
                Vt.append(cont)
            V[t] = Vt
        self.V = V
        self.dec = {}

    def _shift(self, M, d):
        """M[i, g] = value at log-wealth L[i] (and belief successor of grid point g); return value at L[i] + d[g]."""
        out = np.empty_like(M)
        for g in range(M.shape[1]):
            out[:, g] = np.interp(self.L + d[g], self.L, M[:, g])
        return out

    def z(self, s):
        return z_value(self.method, self.alpha, s[1])

    def step(self, s, t, n, ev):
        return StatGate.step(self, s, t, n, ev)

    def _vnext(self, t, n, b, u):
        """Grid value of (t, n, belief b, statistic state u) by interpolation."""
        if t > self.ch.T:
            return 0.0
        lo, wt = self.sv.locate(np.array([b]))
        tab = self.V[t][n]
        col = tab[:, lo[0]] * (1 - wt[0]) + tab[:, lo[0] + 1] * wt[0]
        if self.method == "HZ":
            return float(np.interp(u, self.L, col))
        return float(col[self.uidx[u]])

    def act(self, t, n, s):
        key = (t, n, s)
        hit = self.dec.get(key)
        if hit is None:
            ch = self.ch
            b, u = s
            p0, p1, b0, b1, bn = ch.branches(b)
            best = ch.pos(b) + self._vnext(t + 1, n, bn, u)
            choice = (0.0, 0.0)
            if n > 0 and t < ch.T:
                y0 = update_state(self.method, u, 0, ch.pos(b))
                y1 = update_state(self.method, u, 1, ch.pos(b))
                v = ch.pos(b) + ch.c + p0 * self._vnext(t + 1, n - 1, b0, y0) + p1 * self._vnext(t + 1, n - 1, b1, y1)
                if v < best - 1e-15:
                    best, choice = v, (0.0, 1.0)
            if self.z(s) >= self.tau - EPS and self.post.P(t, n, b) < best - 1e-15:
                choice = (1.0, 0.0)
            self.dec[key] = hit = choice
        return hit
