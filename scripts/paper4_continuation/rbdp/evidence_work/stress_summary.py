"""Summary of stress.jsonl (item 3.2b)."""
import json
from collections import Counter
from pathlib import Path

D = Path(__file__).resolve().parents[4] / "docs/paper4_continuation/rbdp/results/evidence_work"
R = [json.loads(l) for l in open(D / "stress.jsonl")]
for k in "RISD":
    X = [r for r in R if r["kind"] == k]
    print(k, "cells", len(X), "| max |DP-LP|", max(abs(r["diff"]) for r in X), "| off-lattice", sum(r["off"] for r in X), "of", sum(r["rows"] for r in X), "rows,", sum(r["kinks"] for r in X), "kinks | saves",
          sum(r["saves"] for r in X), "cap binds (causal mode)", sum(r["cap_binds"] and r["mode"] == "causal" for r in X), "rule binds", sum(r["rule_binds"] for r in X),
          "both bind", sum(r["cap_binds"] and r["rule_binds"] and r["mode"] == "causal" for r in X), "| several states", sum(r["states"] > 1 for r in X))
print("by cap", sorted(Counter((r["q"], r["mode"]) for r in R).items()))
print("by cap, cells with kinks", sorted(Counter(r["q"] for r in R if r["kinks"]).items()))
S = [r for r in R if "solver" in r]
for G in (5, 201):
    X = [(r, r["solver"]) for r in S if r["solver"]["G"] == G]
    al = lambda r: int(r["alpha"].split("/")[0]) / int((r["alpha"].split("/") + ["1"])[1])  # noqa: E731
    print("solver G", G, "cells", len(X), "| max L-V", max(s["L"] - r["value"] for r, s in X), "| max V-U", max(r["value"] - s["U"] for r, s in X), "| max U-L", max(s["U"] - s["L"] for r, s in X),
          "| cells U-L>1e-9", sum(s["U"] - s["L"] > 1e-9 for r, s in X), "| max risk-alpha", max(max(s["risk"], s["walk_risk"]) - al(r) for r, s in X), "| max |risk - walk|",
          max(abs(s["risk"] - s["walk_risk"]) for r, s in X), "| max |U - walk cost|", max(abs(s["U"] - s["walk_cost"]) for r, s in X), "| violations", sum(s["violations"] for r, s in X), "of",
          sum(s["promotions"] for r, s in X), "promotion nodes | V-walk max", max(r["value"] - s["walk_cost"] for r, s in X))
