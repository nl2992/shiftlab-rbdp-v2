"""Finite-T check of the strengthened WP2 limit: under (E.9) VOI_causal <= alpha B v_1 for every T and alpha, and it approaches it."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "src"))
from shiftlab.paper4 import risk_budget_dp_evidence as E
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig
for g, r, B in [(.5, .6, 4), (.3, .5, 3), (.6, .3, 4), (.8, .8, 3), (.9, .9, 2), (.9, .8, 5)]:
    v = g * r / (2 * (1 - r))
    e9 = (B - 2) * v <= 1 + (1 - r) / (2 * (1 + r)) + 1e-12
    for al in (.1, .5, .9):
        a, out = g ** .5, []
        for T in (12, 40):
            x = E.solve(RBDPConfig(T=T, B=B, t01=(1 + r) / 2, t10=(1 + r) / 2, e0=(1 - a) / 2, e1=(1 + a) / 2, prior1=.5, c=0., k=0., alpha=al, n_beta=401, lattice_exact=True, compute_lower=False), "U")
            out += [(x["C0"] - x["U"]) / (al * B * v), (x["C0"] - x["L"]) / (al * B * v)]
        print(f"g={g} r={r} B={B} al={al} E9={e9} VOI/limit: T=12 [{out[0]:.4f},{out[1]:.4f}] T=40 [{out[2]:.4f},{out[3]:.4f}]", flush=True)
