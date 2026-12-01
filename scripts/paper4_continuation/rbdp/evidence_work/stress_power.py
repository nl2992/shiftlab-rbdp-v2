"""Item 3.2b: planted errors in the solver itself must be caught by the S-cell checks (first 60 S cells)."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE)]
import stress as S  # noqa: E402
from exact_cap import ExactDP, lattice  # noqa: E402, F401
from shiftlab.paper4 import risk_budget_dp_evidence as E  # noqa: E402

ORIG_C, ORIG_S = E.EvidenceSolver._children, E.EvidenceSolver._step_ev


def swapped(self, tab, n, z):
    a, b = ORIG_C(self, tab, n, z)
    return b, a


def always(self, n, mp, P, Vn, V0, V1, allow, decisions=False):
    return ORIG_S(self, n, mp, P, Vn, V0, V1, True, decisions)


def loose(self, n, mp, P, Vn, V0, V1, allow, decisions=False):
    cfg = self.cfg
    object.__setattr__(cfg, "mode", "iid")  # drop the adaptive cap in the programme only
    try:
        return ORIG_S(self, n, mp, P, Vn, V0, V1, allow, decisions)
    finally:
        object.__setattr__(cfg, "mode", "causal")


def caught(I, v):
    try:
        s = S.run_solver(I, 201)
    except (AssertionError, KeyError):
        return True
    al = float(I["alpha"])
    return s["L"] > v + 1e-9 or s["U"] < v - 1e-9 or max(s["risk"], s["walk_risk"]) > al + 1e-9 or s["violations"] > 0 or s["U"] - s["L"] > 0.01 or s["U"] < s["walk_cost"] - 1e-9


res = {k: [0, 0] for k in ("none", "children swapped", "rule ignored", "cap dropped")}
for seed in range(60):
    I = S.informative(seed, True)
    if I["mode"] != "causal":
        continue
    v = float(ExactDP(I).value())
    for name, C, St in (("none", ORIG_C, ORIG_S), ("children swapped", swapped, ORIG_S), ("rule ignored", ORIG_C, always), ("cap dropped", ORIG_C, loose)):
        E.EvidenceSolver._children, E.EvidenceSolver._step_ev = C, St
        res[name][0] += caught(I, v)
        res[name][1] += 1
        E.EvidenceSolver._children, E.EvidenceSolver._step_ev = ORIG_C, ORIG_S
print({k: f"{a} of {b}" for k, (a, b) in res.items()})
