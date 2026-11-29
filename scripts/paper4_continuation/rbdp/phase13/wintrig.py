"""Exact value of the best win-triggered gate: RB-DP's programme with first promotion forbidden at any round whose last
released label is an incumbent win (Y = 0).

Every threshold gate z >= tau on a statistic with z(y + '0') <= z(y) (HZ, CR-E, WSR-aG, WSR-PE, SMT; checked by
enumeration), run with the front-loaded or HMM-informed query rule and possibly mixed with never-promote, never first
promotes right after an incumbent win (if z(y0) >= tau then z(y) >= tau, so it promoted at y already). So
V_wt = min over such strategies is at most every such gate's cost, and V_wt - V*_causal lower-bounds their gap to RB-DP.
Solved exactly on the reachable beliefs (K-state solver, same lattice), with the flag 'last released label was 0' added
to the state.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "kstate"))
from rbdp_kstate import INF, KModel, Solver, key, lower_hull  # noqa: E402


class WinTriggered(Solver):
    """Adaptive-null programme; promotion allowed only when the last released label (if any) was a challenger win."""

    def __init__(self, m: KModel):
        super().__init__(m, "causal")
        self.Wf = {}

    def value_f(self, t, b, n, flag):
        m = self.m
        if t > m.T:
            return np.zeros(m.N + 1)
        kk = (t, key(b), n, flag)
        if kk in self.Wf:
            return self.Wf[kk]
        p = m.pos(b)
        CN = p + self.value_f(t + 1, m.prop(b), n, flag)
        f = CN.copy()
        if n:
            g0 = (1 - p) * self.value_f(t + 1, m.prop(m.post(b, 0)), n - 1, 1)
            g1 = p * self.value_f(t + 1, m.prop(m.post(b, 1)), n - 1, 0)
            M = g0[None, :] + g1[self.i1]
            M[self.invalid] = INF
            CQ = p + m.c + M.min(axis=1)
            f = np.minimum(CQ, CN)
        if not flag:
            P = self.promote_cost(t, n, b)
            f[-1] = min(f[-1], P)
        W, _ = lower_hull(f)
        self.Wf[kk] = W
        return W


def gap(m: KModel):
    b1 = m.prop(m.prior)
    full = Solver(m, "causal")
    v_star = float(full.value(1, b1, m.B)[m.j_alpha])
    v_wt = float(WinTriggered(m).value_f(1, b1, m.B, 0)[m.j_alpha])
    b, C0 = b1, 0.0
    for _ in range(m.T):
        C0 += m.pos(b)
        b = m.prop(b)
    return dict(V_star=v_star, V_wt=v_wt, C0=C0, gap=v_wt - v_star,
                share_lost=(v_wt - v_star) / (C0 - v_star) if C0 - v_star > 1e-12 else 0.0)


class ScheduleRestricted(Solver):
    """Adaptive-null programme with the query rule fixed: 'front' queries every round while labels remain; 'hmm' queries
    iff labels remain and pos(beta) > 1/2. Promotion (and its randomisation) is otherwise free, so V_rule lower-bounds the
    cost of every safe gate that uses that query rule, whatever its statistic or calibration."""

    def __init__(self, m: KModel, rule: str):
        super().__init__(m, "causal")
        self.rule = rule

    def value(self, t, b, n):
        m = self.m
        if t > m.T:
            return np.zeros(m.N + 1)
        kk = (t, key(b), n)
        if kk in self.W:
            return self.W[kk]
        p = m.pos(b)
        must_query = n > 0 and (self.rule == "front" or p > 0.5 + 1e-12)
        if must_query:
            g0 = (1 - p) * self.value(t + 1, m.prop(m.post(b, 0)), n - 1)
            g1 = p * self.value(t + 1, m.prop(m.post(b, 1)), n - 1)
            M = g0[None, :] + g1[self.i1]
            M[self.invalid] = INF
            f = p + m.c + M.min(axis=1)
        else:
            f = p + self.value(t + 1, m.prop(b), n)
        P = self.promote_cost(t, n, b)
        f = f.copy()
        f[-1] = min(f[-1], P)
        W, _ = lower_hull(f)
        self.W[kk] = W
        return W


def gap_rule(m: KModel, rule: str):
    b1 = m.prop(m.prior)
    v_star = float(Solver(m, "causal").value(1, b1, m.B)[m.j_alpha])
    v_r = float(ScheduleRestricted(m, rule).value(1, b1, m.B)[m.j_alpha])
    b, C0 = b1, 0.0
    for _ in range(m.T):
        C0 += m.pos(b)
        b = m.prop(b)
    return dict(V_star=v_star, V_rule=v_r, C0=C0, gap=v_r - v_star,
                share_lost=(v_r - v_star) / (C0 - v_star) if C0 - v_star > 1e-12 else 0.0)
