"""Phase 13 Stage 5b: RB-DP with robust dependence shrinkage, on the Stage 5 cases.

The RB-DP algorithm is unchanged; only the chain it plans on is. Given the planning chain (eigenvalue
rho = 1 - t01 - t10, stationary law pi), RB-DP plans on the chain with rho scaled by s (stationary law kept), where
s in {1, 3/4, 1/2, 1/4} minimises the worst-case regret over the dependence-uncertainty set {rho / 2, rho, 2 rho} of the
planning chain (rho capped at +-0.96), and alternatively over {tanh(atanh(rho) + d): d in {-1/2, 0, 1/2}}: regret(s, scenario) = exact cost of the s-plan on the scenario chain minus the
optimal cost on that chain. Ties go to the largest s. The rule uses the planning chain only (never the true chain) and
is applied identically to every Stage 5 condition. The chosen policy is then evaluated exactly on the true chain.
Output: results/phase13/stage5_robust.jsonl (resume-safe).
Usage: uv run --no-sync python scripts/paper4_continuation/rbdp/phase13/stage5_robust.py [--workers=7]
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stage5 as S5  # noqa: E402

OUT = S5.R.RES / "stage5_robust.jsonl"
SHRINK = (1.0, 0.75, 0.5, 0.25)
SCEN = (0.5, 1.0, 2.0)
ATANH = (-0.5, 0.0, 0.5)  # dependence uncertainty symmetric in atanh(rho) (stretches rho near +-1)


def scale_dep(sp, f):
    sp = dict(sp)
    clip = lambda v: float(min(0.98, max(0.02, v)))  # noqa: E731
    rho = 1.0 - sp["t01"] - sp["t10"]
    pi1 = sp["t01"] / (sp["t01"] + sp["t10"])
    rho = max(-0.96, min(0.96, rho * f))
    sp["t01"], sp["t10"] = clip(pi1 * (1.0 - rho)), clip((1.0 - pi1) * (1.0 - rho))
    return sp


def atanh_shift(sp, d):
    import math
    rho = 1.0 - sp["t01"] - sp["t10"]
    rho2 = math.tanh(math.atanh(max(-0.96, min(0.96, rho))) + d)
    return scale_dep(sp, rho2 / rho if abs(rho) > 1e-9 else 1.0)


def true_cost(pol, true_sp, oracle):
    return S5.MisEval(pol, true_sp).pre(1, S5.B, pol["lo"], float(pol["s"].beta1), float(oracle["s"].beta1))


def one(task):
    chain, mis, k = task
    t0 = time.perf_counter()
    tsp = chain["solver_params"]
    psp = tsp if mis == "none" else S5.perturb(tsp, mis)
    plans = {s: S5.p7_policy(scale_dep(psp, s), k) for s in SHRINK}
    out = dict(chain_id=chain["id"], mis=mis, k=k)
    for fam, chains in (("rho", {f: scale_dep(psp, f) for f in SCEN}),
                        ("atanh", {d: atanh_shift(psp, d) for d in ATANH})):
        orc = {f: S5.p7_policy(sp, k) for f, sp in chains.items()}
        regret = {s: max(true_cost(plans[s], chains[f], orc[f]) - orc[f]["cost_plan"] for f in chains) for s in SHRINK}
        best = min(regret.values())
        s_star = max(s for s in SHRINK if regret[s] <= best + 1e-12)  # ties -> least shrinkage
        out[f"regret_{fam}"] = {str(s): v for s, v in regret.items()}
        out[f"s_star_{fam}"] = s_star
    truth = S5.p7_policy(tsp, k)
    out["cost_true"] = {str(s): true_cost(plans[s], tsp, truth) for s in SHRINK}
    out.update(oracle_true=truth["cost_plan"], risk_causal={str(s): plans[s]["risk_causal"] for s in SHRINK},
               wall_s=time.perf_counter() - t0)
    return out


if __name__ == "__main__":
    w = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 7))
    done = {(r["chain_id"], r["mis"], r["k"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    tasks = [(c, m, k) for c in S5.R.all_chains() for m, k in S5.CONDS if (c["id"], m, k) not in done]
    S5.R.log("stage5_robust:", len(tasks), "tasks")
    with mp.Pool(w, maxtasksperchild=4) as pool, open(OUT, "a") as fh:
        for n, r in enumerate(pool.imap_unordered(one, tasks), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            S5.R.log("stage5_robust", n, "/", len(tasks), r["chain_id"], r["mis"], "s*", r["s_star_rho"], r["s_star_atanh"], "%.0fs" % r["wall_s"])
