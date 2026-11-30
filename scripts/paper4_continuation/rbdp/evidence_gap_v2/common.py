from __future__ import annotations
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "src"))
from shiftlab.paper4 import risk_budget_dp_evidence as E  # noqa: E402
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig  # noqa: E402
RES = HERE / "results"


def config(p, n_beta=201):
    if "r" in p:
        a = p["g"] ** 0.5
        p = {**p, "t01": (1 + p["r"]) / 2, "t10": (1 + p["r"]) / 2, "e0": (1 - a) / 2, "e1": (1 + a) / 2}
    return RBDPConfig(T=p["T"], B=p["B"], t01=p["t01"], t10=p["t10"], e0=p["e0"], e1=p["e1"], prior1=p.get("prior1", 0.5),
                      c=p.get("c", 0.0), k=p.get("k", 0.0), alpha=p["alpha"], n_beta=n_beta, mode=p.get("mode", "causal"),
                      lattice_exact=True)


def rule_of(name):
    if name.startswith("BAR"):
        return E.latest_win(int(name[3:]), name)
    if name.startswith("S"):
        return E.stake1(int(name[1:]))
    if name.startswith("M"):
        return E.min_labels(int(name[1:]), name)
    return E.RULES[name]()


def run(p, rules, n_beta=201):
    t0 = time.perf_counter()
    out = dict(p)
    u = E.solve(config(p, n_beta), "U")
    out["U"] = {k: u[k] for k in ("L", "U", "risk_causal", "p_evidence_free")}
    out["C0"], voi = u["C0"], u["C0"] - u["U"]
    out["voi"] = voi
    out["ev"] = {}
    for nm in rules:
        v = E.solve(config(p, n_beta), rule_of(nm))
        out["ev"][nm] = dict(L=v["L"], U=v["U"], risk_causal=v["risk_causal"], gap=v["U"] - u["U"], gap_lo=v["L"] - u["U"],
                             gap_hi=v["U"] - u["L"], share=(v["U"] - u["U"]) / voi if voi > 1e-9 else None)
    out["secs"] = time.perf_counter() - t0
    return out
