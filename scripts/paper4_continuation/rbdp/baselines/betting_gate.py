"""Strong adaptive betting baseline (P9): an HMM-informed e-process gate with a cost-optimal controller.

Wealth E_0 = 1; on a queried label y, E <- E * (1 + lam * (y - q)) with the predictable Kelly stake
lam = clip(f * (p_hat - q) / (q (1 - q)), 0, 1/q), p_hat = pos(beta) the fitted HMM's predicted win probability and
f in {1/2, 1, 2}, or the stake-1 bet lam = 1/q of P6. E is a nonnegative supermartingale under every adaptive null with cap q, so the gate is valid.
Given a threshold theta, a cost-optimal controller over (t, n, beta, E) chooses query / no query and may promote only
when E >= theta (same controller as P6, with the adaptive bet in place of the stake-1 bet). The gate is mixed with
never-promote with activation a = min(1, alpha / exact adaptive risk), so its exact worst-case risk is alpha
(not Ville's bound); theta and f are chosen to minimise cost. P6x is P6 (stake-1 gate) with the same exact-risk
activation. Same Chain / Post / exact risk and cost evaluators as iid_failure/iidlib.py (q = 1/2).
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "iid_failure"))
from iidlib import Chain, GatePolicy, Post, cost, risks  # noqa: E402

Q = 0.5
BETS = (0.5, 1.0, 2.0, "allin")  # Kelly multiples, and the stake-1 bet (so P9 contains P6x)
THETAS = [1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 16, 24, 32]
RW = 12


class BetGate:
    name = "P9_hmm_betting_gate"

    def __init__(self, ch: Chain, post: Post, theta: float, frac: float):
        self.ch, self.post, self.theta, self.frac = ch, post, theta, frac
        self.s0 = (ch.beta1(), 1.0)
        self.dec, self.val = {}, {}
        self._G(1, ch.B, ch.beta1(), 1.0)

    def lam(self, b):
        if self.frac == "allin":  # stake-1 bet of P6, whatever the prediction
            return 1.0 / Q
        ph = self.ch.pos(b)
        return min(self.frac * max((ph - Q) / (Q * (1 - Q)), 0.0), 1.0 / Q)

    def upd(self, b, E, y):
        return round(E * (1.0 + self.lam(b) * (y - Q)), RW)

    def _G(self, t, n, b, E):
        ch = self.ch
        if t > ch.T:
            return 0.0
        key = (t, n, b, E)
        if key in self.val:
            return self.val[key]
        p0, p1, b0, b1, bn = ch.branches(b)
        best, choice = None, None
        for qy in ((0, 1) if (n > 0 and t < ch.T) else (0,)):
            v = ch.pos(b) + ch.c * qy
            if t < ch.T:
                if qy:
                    v += p0 * self._G(t + 1, n - 1, b0, self.upd(b, E, 0)) + p1 * self._G(t + 1, n - 1, b1, self.upd(b, E, 1))
                else:
                    v += self._G(t + 1, n, bn, E)
            if best is None or v < best:
                best, choice = v, (0, qy)
        if E >= self.theta - 1e-12:
            v = self.post.P(t, n, b)
            if v < best:
                best, choice = v, (1, 0)
        self.val[key], self.dec[key] = best, choice
        return best

    def act(self, t, n, s):
        b, E = s
        a, qy = self.dec[(t, n, b, E)]
        return (1.0, 0.0) if a else (0.0, float(qy))

    def step(self, s, t, n, ev):
        b, E = s
        p0, p1, b0, b1, bn = self.ch.branches(b)
        if ev == "n":
            return (bn, E)
        return (b1, self.upd(b, E, 1)) if ev == 1 else (b0, self.upd(b, E, 0))


def _activate(gate, ch, post, alpha, C0):
    ri, rc = risks(gate, ch)
    cg = cost(gate, ch, post)
    a = 1.0 if rc <= alpha else alpha / rc
    return dict(activation=a, risk_causal=a * rc, risk_iid=a * ri, cost=a * cg + (1 - a) * C0, cost_gate=cg)


def p9(ch: Chain, post: Post, alpha: float):
    C0, best = ch.C0(), None
    for frac in BETS:
        for th in THETAS:
            g = BetGate(ch, post, th, frac)
            rec = dict(theta=th, frac=frac, **_activate(g, ch, post, alpha, C0))
            if best is None or rec["cost"] < best["cost"]:
                best = rec
    return best


def p6x(ch: Chain, post: Post, alpha: float):
    C0, best = ch.C0(), None
    for m in range(1, ch.B + 1):
        g = GatePolicy(ch, post, 2 ** m)
        rec = dict(th=2 ** m, **_activate(g, ch, post, alpha, C0))
        if best is None or rec["cost"] < best["cost"]:
            best = rec
    return best
