"""Evidence-constrained RB-DP (delay d = 1): the sparse lattice-exact programme with a finite evidence state.

State before acting (not yet promoted): (t, beta, n, w, z). z is the state of a finite automaton that reads the released
labels; the first promotion is allowed only where ``rule.allow(z, used)`` holds, with ``used = B - n`` the number of
labels released so far. Everything else (cost, query rule, risk recursion, post-promotion play) is as in
``risk_budget_dp_sparse``. Where promotion is not allowed the promotion branch is +infinity.

At d = 1 a label queried at t is released before the decision at t + 1, so at every decision all queried labels are
released and none is pending. A label queried in the very round of the promotion is not evidence: the promotion decision
at t reads z as of the labels released before t.

Exactness (docs/paper4_continuation/rbdp/EVIDENCE_LATTICE_THEOREM.md): for every z, W(t, beta, n, ., z) is convex,
nonincreasing and piecewise linear in w with vertices on the same lattice as without the constraint, and concave in beta.
So the lattice DP is exact in w, its belief-interpolated value is a lower bound L, and the extracted policy, evaluated
exactly on its own forward tree, gives an upper bound U.
"""

from __future__ import annotations

import sys
import time
from collections.abc import Callable, Hashable
from dataclasses import dataclass
from typing import Any

import numpy as np

from .risk_budget_dp_fast import RBDPConfig, _Maps
from .risk_budget_dp_sparse import (
    Rows,
    _eval,
    _from_points,
    _hull,
    _LazyAt,
    _lerp,
    _scale,
    _SparseEvaluator,
    _SparseSolver,
    _Split,
    _VertexLookup,
)


@dataclass(frozen=True)
class EvidenceRule:
    """Finite automaton on released labels: ``step(z, y)``; promotion allowed iff ``allow(z, used)``."""

    name: str
    init: Hashable
    step: Callable[[Any, int], Hashable]
    allow: Callable[[Any, int], bool]


def _stay(z: Any, y: int) -> Any:
    return z


def unrestricted() -> EvidenceRule:
    return EvidenceRule("U", 0, _stay, lambda z, used: True)


def min_labels(m: int, name: str | None = None) -> EvidenceRule:
    """At least m released labels (E1: m = 1, M2: m = 2)."""
    return EvidenceRule(name or f"M{m}", 0, _stay, lambda z, used: used >= m)


def some_win() -> EvidenceRule:
    """W1: at least one released challenger win, at any time."""
    return EvidenceRule("W1", 0, lambda z, y: 1 if (z or y) else 0, lambda z, used: z == 1)


def latest_win(m: int = 1, name: str | None = None) -> EvidenceRule:
    """LW (m = 1): the latest released label is a win; with m > 1 also at least m released labels (evidence bar m)."""
    return EvidenceRule(name or ("LW" if m == 1 else f"BAR{m}"), 0, lambda z, y: int(y), lambda z, used: z == 1 and used >= m)


def eprocess_gate(theta: float = 2.0, lam: float = 0.5, name: str = "G") -> EvidenceRule:
    """G: the fixed-bet e-process (1 + lam)^wins (1 - lam)^losses of the released labels is at least theta now."""
    up, dn = np.log1p(lam), np.log1p(-lam)
    lt = np.log(theta) - 1e-12
    return EvidenceRule(name, 0, lambda z, y: z + int(y), lambda z, used: bool(z * up + (used - z) * dn >= lt))


def stake1(k: int) -> EvidenceRule:
    """Stake-1 e-process with threshold 2^k: no released loss and at least k wins (2 = dead state)."""
    return EvidenceRule(f"S{k}", 0, lambda z, y: 2 if (z == 2 or not y) else 0, lambda z, used: z == 0 and used >= k)


def impossible() -> EvidenceRule:
    return EvidenceRule("NONE", 0, _stay, lambda z, used: False)


RULES: dict[str, Callable[[], EvidenceRule]] = {
    "U": unrestricted,
    "E1": lambda: min_labels(1, "E1"),
    "W1": some_win,
    "M2": lambda: min_labels(2, "M2"),
    "LW": latest_win,
    "G": eprocess_gate,
}


class EvidenceSolver(_SparseSolver):
    def __init__(self, cfg: RBDPConfig, rule: EvidenceRule) -> None:
        super().__init__(cfg)
        self.rule = rule
        self.Z: list[list[Hashable]] = [[rule.init]]  # evidence states reachable with u released labels
        for _ in range(cfg.B):
            nxt: list[Hashable] = []
            for z in self.Z[-1]:
                for y in (0, 1):
                    zz = rule.step(z, y)
                    if zz not in nxt:
                        nxt.append(zz)
            self.Z.append(nxt)

    def _step_ev(self, n: int, mp: _Maps, P: np.ndarray, Vn: Rows, V0: Rows | None, V1: Rows | None, allow: bool,
                 decisions: bool = False):
        """``_step_sparse`` with separate continuation tables after a loss (V0) and a win (V1)."""
        cfg, N, W = self.cfg, self.N, self.N + 1
        R = len(mp.b)
        Vnq = _lerp(Vn, mp.nq, W)
        sp = Qc = None
        if n > 0 and V0 is not None and V1 is not None:
            sp = _Split(_scale(_lerp(V0, mp.y0, W), mp.p0), _scale(_lerp(V1, mp.y1, W), mp.p1), N, cfg.mode == "causal")
            Qc = sp.rows(W)
            r, x, ptr = _from_points(np.concatenate([Vnq.rowid(), Qc.rowid()]), np.concatenate([Vnq.x, Qc.x]), R, W)
            C = mp.pos[r] + np.minimum(_eval(Vnq, r, x, W), cfg.c + _eval(Qc, r, x, W))
        else:
            r, x, ptr = Vnq.rowid(), Vnq.x, Vnq.ptr
            C = mp.pos[r] + Vnq.y
        last = ptr[1:] - 1
        CN = C[last].copy()
        if allow:
            C[last] = np.minimum(CN, P)
        V = _hull(x, C, ptr)
        if not decisions:
            return V, None
        return V, {"Vnq": Vnq, "Qc": Qc, "split": sp, "promote_n": (P < CN) if allow else np.zeros(R, dtype=bool)}

    def _children(self, tab: list[dict[Hashable, Rows]], n: int, z: Hashable):
        if n == 0:
            return None, None
        return tab[n - 1][self.rule.step(z, 0)], tab[n - 1][self.rule.step(z, 1)]

    def _run_dp(self, lower: bool = False, keep: bool = True) -> Rows:  # noqa: ARG002
        cfg = self.cfg
        T, B, G, N = cfg.T, cfg.B, self.G, self.N
        zero = Rows(np.tile(np.array([0, N], dtype=np.int64), G), np.zeros(2 * G), np.arange(G + 1, dtype=np.int64) * 2)
        Vnext: list[dict[Hashable, Rows]] = [{z: zero for z in self.Z[B - n]} for n in range(B + 1)]
        self.Vz = [[] for _ in range(T + 2)]
        self.Vz[T + 1] = Vnext
        self.max_vertices = 0
        for t in range(T, 0, -1):
            Vcur: list[dict[Hashable, Rows]] = []
            for n in range(B + 1):
                row = {}
                for z in self.Z[B - n]:
                    v0, v1 = self._children(Vnext, n, z)
                    V, _ = self._step_ev(n, self.gmaps, self.P[t][n], Vnext[n][z], v0, v1, self.rule.allow(z, B - n))
                    self.max_vertices = max(self.max_vertices, int(np.diff(V.ptr).max()))
                    row[z] = V
                Vcur.append(row)
            Vnext = Vcur
            self.Vz[t] = Vcur
        return Vnext[B][self.rule.init]


class EvidenceEvaluator(_SparseEvaluator):
    """Exact cost, adaptive risk and i.i.d. risk of the extracted policy on its forward tree, with the evidence state.

    ``pre`` returns (cost, adaptive risk, i.i.d. risk, P_alt(first promotion with no released label)).
    """

    def _decide_z(self, t: int, n: int, b: float, z: Hashable) -> dict[str, Any]:
        key = (t, n, round(b, 12), z)
        hit = self.dec_cache.get(key)
        if hit is not None:
            return hit
        s: EvidenceSolver = self.s  # type: ignore[assignment]
        W = s.N + 1
        mp = _Maps(s, np.array([b]))
        P, pq = s._promote_cost(n, mp, s.J[t + 1])
        v0, v1 = s._children(s.Vz[t + 1], n, z)
        V, dec = s._step_ev(n, mp, P, s.Vz[t + 1][n][z], v0, v1, s.rule.allow(z, s.cfg.B - n), decisions=True)
        o = np.zeros(1, dtype=np.int64)
        q = w0 = None
        if dec["Qc"] is not None:
            Vnq, Qc, sp, c = dec["Vnq"], dec["Qc"], dec["split"], self.cfg.c
            q = _LazyAt(lambda j: bool(c + _eval(Qc, o, np.array([j]), W)[0] < _eval(Vnq, o, np.array([j]), W)[0]))
            w0 = _LazyAt(lambda j: int(sp.w0(o, np.array([j]))[0]))
        out = {"mp": mp, "pq": bool(pq[0]), "pv": _VertexLookup(V.x, right=False), "nv": _VertexLookup(V.x, right=True),
               "promote_n": bool(dec["promote_n"][0]), "q": q, "w0": w0}
        self.dec_cache[key] = out
        return out

    def pre_z(self, t: int, n: int, j: int, b: float, z: Hashable) -> tuple[float, float, float, float]:
        if t > self.cfg.T:
            return 0.0, 0.0, 0.0, 0.0
        key = (t, n, j, round(b, 12), z)
        hit = self.pre_cache.get(key)
        if hit is not None:
            return hit
        dec = self._decide_z(t, n, b, z)
        va, vb = int(dec["pv"][j]), int(dec["nv"][j])
        out = self._vertex_z(t, n, va, b, z, dec)
        if va != vb:
            lam = (j - va) / (vb - va)
            xb = self._vertex_z(t, n, vb, b, z, dec)
            out = tuple((1.0 - lam) * u + lam * v for u, v in zip(out, xb, strict=True))
        self.pre_cache[key] = out
        return out

    def _vertex_z(self, t: int, n: int, v: int, b: float, z: Hashable, dec: dict[str, Any]):
        s: EvidenceSolver = self.s  # type: ignore[assignment]
        cfg, N, mp = self.cfg, s.N, dec["mp"]
        if v == N and dec["promote_n"]:
            assert s.rule.allow(z, cfg.B - n)
            return self._promote_exact(t, n, dec), 1.0, 1.0, float(n == cfg.B)
        pos = float(mp.pos[0])
        if dec["q"] is not None and bool(dec["q"][v]):
            i0 = int(dec["w0"][v])
            i1 = min(N, 2 * v - i0)
            p0, p1 = float(mp.p0[0]), float(mp.p1[0])
            c0, r0c, r0i, f0 = self.pre_z(t + 1, n - 1, i0, float(mp.b0[0]), s.rule.step(z, 0))
            c1, r1c, r1i, f1 = self.pre_z(t + 1, n - 1, i1, float(mp.b1[0]), s.rule.step(z, 1))
            return pos + cfg.c + p0 * c0 + p1 * c1, max(r0c, 0.5 * (r0c + r1c)), 0.5 * (r0i + r1i), p0 * f0 + p1 * f1
        c0, r0c, r0i, f0 = self.pre_z(t + 1, n, v, float(mp.bn[0]), z)
        return pos + c0, r0c, r0i, f0

    def action(self, t: int, n: int, j: int, b: float, z: Hashable, u: float):
        """One executed decision with uniform draw u: ('promote',), ('query', i0, i1) or ('wait', v)."""
        dec = self._decide_z(t, n, b, z)
        va, vb = int(dec["pv"][j]), int(dec["nv"][j])
        v = va if va == vb else (vb if u < (j - va) / (vb - va) else va)
        N = self.s.N
        if v == N and dec["promote_n"]:
            return ("promote",)
        if dec["q"] is not None and bool(dec["q"][v]):
            i0 = int(dec["w0"][v])
            return ("query", i0, min(N, 2 * v - i0))
        return ("wait", v)


def build(config: RBDPConfig, rule: EvidenceRule | str = "U") -> tuple[EvidenceSolver, EvidenceEvaluator, int, Rows]:
    """Solved programme: (solver, evaluator, index of alpha on the lattice, root table)."""
    if not config.lattice_exact:
        raise ValueError("the evidence solver implements the lattice-exact program only")
    if isinstance(rule, str):
        rule = RULES[rule]()
    s = EvidenceSolver(config, rule)
    s._build_post()
    tab = s._run_dp()
    sys.setrecursionlimit(max(100_000, sys.getrecursionlimit()))
    return s, EvidenceEvaluator(s), s.root_indices()[0], tab


def solve(config: RBDPConfig, rule: EvidenceRule | str = "U") -> dict[str, Any]:
    """Certified bounds for the evidence-constrained programme; ``rule = "U"`` is unrestricted RB-DP."""
    t0 = time.perf_counter()
    s, ev, lo, tab = build(config, rule)
    L = s.root_value_sparse(tab, lo)
    U = rc = ri = free = float("nan")
    if config.compute_upper:
        U, rc, ri, free = ev.pre_z(1, config.B, lo, float(s.beta1), s.rule.init)
    return {"L": L, "U": U, "risk_causal": rc, "risk_iid": ri, "p_evidence_free": free, "C0": s.never_promote_cost(),
            "rule": s.rule.name, "n_states_z": [len(z) for z in s.Z], "max_vertices": s.max_vertices,
            "time_total": time.perf_counter() - t0}
