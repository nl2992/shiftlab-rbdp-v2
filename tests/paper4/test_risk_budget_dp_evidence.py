"""Tests for the evidence-constrained RB-DP solver (WP3)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from shiftlab.paper4 import risk_budget_dp_evidence as E
from shiftlab.paper4 import risk_budget_dp_sparse as S
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/paper4_continuation/rbdp/evidence_gap_v2"))
import exact_lp as X  # noqa: E402

TOL = 1e-9
ORDER = [("U", "E1"), ("E1", "M2"), ("E1", "W1"), ("W1", "LW"), ("W1", "G")]


def cfg(T=8, B=3, t01=0.75, t10=0.75, e0=0.1, e1=0.9, **kw):
    kw = {"alpha": 0.1, "n_beta": 101, "lattice_exact": True, **kw}
    return RBDPConfig(T=T, B=B, t01=t01, t10=t10, e0=e0, e1=e1, **kw)


def random_cell(rng, T, B):
    e0, e1 = rng.uniform(0.05, 0.45), rng.uniform(0.55, 0.95)
    return dict(T=T, B=B, t01=rng.uniform(0.05, 0.95), t10=rng.uniform(0.05, 0.95), e0=e0, e1=e1, prior1=rng.uniform(0.1, 0.9),
                c=float(rng.choice([0.0, 0.01, 0.05])), k=float(rng.choice([0.0, 0.02, 0.1])))


@pytest.mark.parametrize("mode", ["causal", "iid"])
@pytest.mark.parametrize("cell", [dict(), dict(T=16, B=4, c=0.01, k=0.02), dict(T=12, B=2, t01=0.2, t10=0.3, e0=0.3, e1=0.8)])
def test_disabled_constraint_is_unrestricted_rbdp(cell, mode):
    c = cfg(mode=mode, **cell)
    a, b = S.solve(c), E.solve(c, "U")
    assert a["L"] == pytest.approx(b["L"], abs=1e-12)
    assert a["U"] == pytest.approx(b["U"], abs=1e-12)
    assert a["risk_causal"] == pytest.approx(b["risk_causal"], abs=1e-12)


@pytest.mark.parametrize("rule", ["E1", "W1", "M2", "LW", "G"])
def test_zero_labels_never_promotes(rule):
    r = E.solve(cfg(B=0, e0=0.4, e1=0.95, prior1=0.9, t01=0.9, t10=0.05), rule)
    assert r["U"] == pytest.approx(r["C0"], abs=1e-12)
    assert r["risk_causal"] == 0.0
    free = E.solve(cfg(B=0, e0=0.4, e1=0.95, prior1=0.9, t01=0.9, t10=0.05), "U")
    assert free["U"] < free["C0"] - 1e-3  # the unrestricted policy does promote here


def test_impossible_evidence_never_promotes():
    r = E.solve(cfg(), E.impossible())
    assert r["U"] == pytest.approx(r["C0"], abs=1e-12) and r["risk_causal"] == 0.0


def _walk(ev, s, t, n, j, b, z, labels, hits):
    """Visit every executed decision; record the released labels at each first promotion."""
    if t > s.cfg.T:
        return
    dec = ev._decide_z(t, n, b, z)
    for v in {int(dec["pv"][j]), int(dec["nv"][j])}:
        if v == s.N and dec["promote_n"]:
            hits.append((t, labels))
            continue
        mp = dec["mp"]
        if dec["q"] is not None and bool(dec["q"][v]):
            i0 = int(dec["w0"][v])
            _walk(ev, s, t + 1, n - 1, i0, float(mp.b0[0]), s.rule.step(z, 0), (*labels, 0), hits)
            _walk(ev, s, t + 1, n - 1, min(s.N, 2 * v - i0), float(mp.b1[0]), s.rule.step(z, 1), (*labels, 1), hits)
        else:
            _walk(ev, s, t + 1, n, v, float(mp.bn[0]), z, labels, hits)


@pytest.mark.parametrize("rule", list(E.RULES))
def test_risk_and_evidence_on_every_executed_path(rule):
    rng = np.random.default_rng(3)
    for _ in range(4):
        c = RBDPConfig(**random_cell(rng, 7, 3), alpha=0.1, n_beta=101, lattice_exact=True)
        s, ev, lo, _ = E.build(c, rule)
        cost, rc, ri, _ = ev.pre_z(1, c.B, lo, float(s.beta1), s.rule.init)
        assert rc <= c.alpha + 1e-12 and ri <= rc + 1e-12
        hits = []
        _walk(ev, s, 1, c.B, lo, float(s.beta1), s.rule.init, (), hits)
        assert all(X.ALLOW[rule](lab) for _, lab in hits)


@pytest.mark.parametrize("weak,strong", ORDER)
def test_stronger_evidence_cannot_lower_cost(weak, strong):
    rng = np.random.default_rng(11)
    for _ in range(5):
        c = RBDPConfig(**random_cell(rng, 10, 3), alpha=0.1, n_beta=201, lattice_exact=True)
        assert E.solve(c, weak)["L"] <= E.solve(c, strong)["L"] + TOL


def test_win_at_some_time_differs_from_latest_win():
    lw, w1 = E.latest_win(), E.some_win()
    z_lw, z_w1 = lw.init, w1.init
    for y in (1, 0):
        z_lw, z_w1 = lw.step(z_lw, y), w1.step(z_w1, y)
    assert w1.allow(z_w1, 2) and not lw.allow(z_lw, 2)
    # and the two programmes differ on a persistent chain with a costly bad start
    c = cfg(T=10, B=3, t01=0.3, t10=0.02, e0=0.3, e1=0.95, alpha=0.5)
    assert E.solve(c, "LW")["L"] >= E.solve(c, "W1")["L"] - TOL


@pytest.mark.parametrize("mode", ["causal", "iid"])
@pytest.mark.parametrize("rule", list(E.RULES))
def test_agreement_with_independent_lp(rule, mode):
    rng = np.random.default_rng(list(E.RULES).index(rule))
    for i in range(5):
        cell = random_cell(rng, 5, 2 if i % 2 else 3)
        alpha = [0.1, 0.05, 0.25, 0.5, 1.0][i]
        r = E.solve(RBDPConfig(**cell, alpha=alpha, n_beta=401, mode=mode, lattice_exact=True), rule)
        v = X.solve_lp(X.Model(**cell), alpha, X.ALLOW[rule], mode)
        assert r["L"] <= v + 1e-8 and v <= r["U"] + 1e-8
        assert r["U"] - v < 2e-4


def test_lp_risk_is_the_true_worst_case():
    """The LP's risk variable equals brute-force enumeration over deterministic adaptive nulls."""
    m = X.Model(T=4, B=2, t01=0.8, t10=0.7, e0=0.1, e1=0.85)
    for rule in ("U", "LW", "M2"):
        val, x, nodes = X.solve_lp(m, 0.2, X.ALLOW[rule], sense_value=False)
        assert X.brute_risk(m, x, nodes) <= 0.2 + 1e-9


def test_pending_label_is_not_evidence():
    """A label queried at t is released before t + 1: with T = 1 no evidence-based promotion exists, and a label queried
    in the promotion round itself does not count."""
    base = dict(t01=0.9, t10=0.05, e0=0.4, e1=0.95, prior1=0.9, alpha=1.0)
    assert E.solve(cfg(T=1, B=1, **base), "E1")["U"] == pytest.approx(E.solve(cfg(T=1, B=1, **base), "U")["C0"], abs=1e-12)
    s, ev, lo, _ = E.build(cfg(T=4, B=2, **base), "E1")
    hits = []
    _walk(ev, s, 1, 2, lo, float(s.beta1), s.rule.init, (), hits)
    assert hits and min(t for t, _ in hits) == 2 and all(len(lab) >= 1 for _, lab in hits)


def test_vertices_stay_on_the_lattice():
    """Every stored hull vertex for budget n is a multiple of d 2^(B-n), i.e. lies in D_n (scaled by the alpha denominator)."""
    for rule in E.RULES:
        c = cfg(T=8, B=4)
        s, _, _, _ = E.build(c, rule)
        for t in range(1, c.T + 1):
            for n in range(c.B + 1):
                step = c.alpha_denominator * 2 ** (c.B - n)
                for rows in s.Vz[t][n].values():
                    assert np.all(rows.x % step == 0), (rule, t, n)


def test_backward_compatible_default_rule():
    c = cfg()
    assert E.solve(c)["rule"] == "U"
    with pytest.raises(ValueError):
        E.solve(RBDPConfig(T=4, B=1, t01=0.5, t10=0.5, e0=0.1, e1=0.9), "U")
