"""Stage 5 / 5b summary: RB-DP (plain and with robust dependence shrinkage) against the best safe comparator.

Rules: s = 1 (plain RB-DP), fixed s in {3/4, 1/2, 1/4}, and the two minimax-regret rules (rho-scaled and atanh-scaled
dependence uncertainty), which use the planning chain only. Writes results/phase13/stage5_summary.md.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_phase13 import RES  # noqa: E402

TIE = 1e-9
base = {(r["chain_id"], r["mis"], r["k"]): r for r in map(json.loads, open(RES / "stage5.jsonl"))}
rob = {(r["chain_id"], r["mis"], r["k"]): r for r in map(json.loads, open(RES / "stage5_robust.jsonl"))}
rules = {"plain (s=1)": lambda r: "1.0", "s=3/4": lambda r: "0.75", "s=1/2": lambda r: "0.5", "s=1/4": lambda r: "0.25",
         "minimax rho": lambda r: str(r["s_star_rho"]), "minimax atanh": lambda r: str(r["s_star_atanh"])}
L = ["# Stage 5: misspecified planning chain and switching cost (T = 32, B = 4, alpha = 0.1)", "",
     f"cases: {len(rob)} of {len(base)}. Entry: RB-DP cheaper / tie / best safe comparator cheaper (tie 1e-9); "
     "then median and minimum of (comparator cost - RB-DP cost) on the true chain.", ""]
conds = sorted({(m, k) for (_, m, k) in rob})
L.append("| rule | " + " | ".join(f"{m}, k={k}" for m, k in conds) + " | all |")
L.append("|---" * (len(conds) + 2) + "|")
for nm, fn in rules.items():
    row, alld = [], []
    for c in conds:
        d = np.array([base[key]["best_cost_true"] - r["cost_true"][fn(r)] for key, r in rob.items() if (key[1], key[2]) == c])
        alld.append(d)
        row.append(f"{(d > TIE).sum()}/{(np.abs(d) <= TIE).sum()}/{(d < -TIE).sum()} ({np.median(d):+.3f}, {d.min():+.3f})")
    d = np.concatenate(alld)
    row.append(f"{(d > TIE).sum()}/{(np.abs(d) <= TIE).sum()}/{(d < -TIE).sum()}")
    L.append(f"| {nm} | " + " | ".join(row) + " |")
L += ["", "Chosen shrinkage counts: " + ", ".join(
    f"{fam}: {dict(sorted(defaultdict(int, {s: sum(r[f's_star_{fam}'] == s for r in rob.values()) for s in (1.0, 0.75, 0.5, 0.25)}).items()))}"
    for fam in ("rho", "atanh"))]
L.append("All policies keep exact adaptive risk alpha (max |risk - alpha| = "
         f"{max(abs(v - 0.1) for r in rob.values() for v in r['risk_causal'].values()):.1e}).")
(RES / "stage5_summary.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
