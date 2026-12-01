import json
from collections import defaultdict
from pathlib import Path
P = Path(__file__).resolve().parents[4] / "docs/paper4_continuation/rbdp/results/evidence_work/edges.jsonl"
G = defaultdict(list)
for r in map(json.loads, open(P)):
    G[r["fam"]].append(r)
    G["all"].append(r)
for f, R in G.items():
    ok = [r for r in R if not r.get("big")]
    m = lambda k: max((k(r) for r in ok), default=0)  # noqa: E731
    print(f, "cells", len(R), "too big", len(R) - len(ok), "nodes", sum(r["nodes"] for r in ok), "| decision diffs 12:", sum(r["dec_diff_12"] for r in ok), "in", sum(r["dec_diff_12"] > 0 for r in ok),
          "cells, 14:", sum(r["dec_diff_14"] for r in ok), "in", sum(r["dec_diff_14"] > 0 for r in ok), "planted:", sum(r["dec_diff_planted"] > 0 for r in ok), "cells",
          "| max|U12-Ux| %.1e |U14-Ux| %.1e planted dU cells>1e-9 %d" % (m(lambda r: abs(r["U12"] - r["Ux"])), m(lambda r: abs(r["U14"] - r["Ux"])), sum(abs(r["planted_dU"]) > 1e-9 for r in ok)),
          "| collisions", sum(r["collisions"] for r in ok), "in", sum(r["collisions"] > 0 for r in ok), "max gap %.1e" % m(lambda r: r["max_gap"]),
          "| risk over", sum(not r["risk_ok"] for r in ok), "alpha not exact", sum(not r["alpha_exact"] for r in R), "float risk err %.1e" % m(lambda r: abs(r["risk12"] - float(__import__("fractions").Fraction(r["riskx_fraction"])))),
          "| hull tol dL: 0 %.1e, 1e-14 %.1e" % (max(abs(r["dL_tol0"]) for r in R), max(abs(r["dL_tol14"]) for r in R)), "| L>Ux by %.1e" % m(lambda r: r["L"] - r["Ux"]))
for r in G["all"]:
    if not r.get("big") and (r["dec_diff_12"] or r["dec_diff_14"] or not r["risk_ok"]):
        print({k: r[k] for k in ("fam", "id", "rule", "T", "mode", "dec_diff_12", "dec_diff_14", "U12", "U14", "Ux", "L", "collisions", "max_gap", "risk12", "riskx_fraction", "nodes")})
