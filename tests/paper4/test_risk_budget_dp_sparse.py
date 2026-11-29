"""Sparse (vertex-list) RB-DP against the dense lattice-exact solver: same tables, values and policy risks."""

from __future__ import annotations

import numpy as np
import pytest

from shiftlab.paper4 import risk_budget_dp_fast as dense
from shiftlab.paper4 import risk_budget_dp_sparse as sparse

CELLS = [
    dict(T=10, B=3, t01=0.75, t10=0.75, e0=0.1, e1=0.9),
    dict(T=10, B=4, t01=0.9, t10=0.9, e0=0.1, e1=0.9, c=0.01),
    dict(T=10, B=2, t01=0.25, t10=0.25, e0=0.1, e1=0.9, mode="iid"),
    dict(T=12, B=3, t01=0.9, t10=2 / 3, e0=0.15, e1=0.85, k=0.05, alpha=0.05),
]


@pytest.mark.parametrize("kw", CELLS)
def test_sparse_matches_dense(kw):
    cfg = dense.RBDPConfig(n_beta=101, lattice_exact=True, **kw)
    d, s = dense.solve(cfg), sparse.solve(cfg)
    for key in ("dp_upper_value", "U", "risk_causal", "risk_iid"):
        assert abs(d[key] - s[key]) < 1e-12, key
    ds, ss = dense._Solver(cfg), sparse._SparseSolver(cfg)
    ds._build_post()
    ss._build_post()
    ds._run_dp(lower=False)
    ss._run_dp()
    for t in range(1, cfg.T + 1):
        for n in range(cfg.B + 1):
            assert np.abs(ds.Vup[t][n] - ss.dense(ss.Vup[t][n])).max() < 1e-12
