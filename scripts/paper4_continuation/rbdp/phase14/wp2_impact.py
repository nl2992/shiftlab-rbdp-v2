"""Does the coarse-to-fine miss change a method's fit-selected variant? Compares the fitted cost of each method group (as in Table tab:sota64)
with and without the exhaustively tuned 'opt' variants. Stage 4 rows are read for CONFIGS only. Writes results/phase14/wp2_impact.json."""
import re

from p14lib import *  # noqa: F401,F403

GROUPS = {"HZ": ("HZ",), "CR": ("CR-EB", "CR-EB2", "CR-E"), "WSR": ("WSR-aG", "WSR-PE"), "SMT": ("SMT",), "ALL": None}
rx = re.compile(r'"T": (\d+), "B": (\d+), "alpha": ([\d.]+)')
S4 = {}
for line in open(RES13 / "stage4.jsonl"):
    m = rx.search(line[:300])
    key = (int(m[1]), int(m[2]), float(m[3]))
    if key in CONFIGS:
        r = json.loads(line)
        if r["status"] == "replayed":
            S4[(r["id"],) + key] = r["exact"]
W2 = {}
for r in map(json.loads, open(RES / "wp2_thresholds.jsonl")):
    k = (r["id"], r["T"], r["B"], r["alpha"])
    if k in S4:
        W2.setdefault(k, {})[r["method"]] = r
out, maxdiff = [], 0.0
for k, meth in sorted(W2.items()):
    ex, al = S4[k], k[3]
    for m, r in meth.items():
        maxdiff = max(maxdiff, abs(r["cost_c2f"] - ex[f"{m}/opt/cal"]["cost"]))
    for g, grp in GROUPS.items():
        ms = [m for m in meth if grp is None or m in grp]
        full = all(m in meth for m in (grp or [x for x in ("HZ", "CR-EB", "CR-EB2", "CR-E", "WSR-aG", "WSR-PE", "SMT")]))
        rec = min(v["cost"] for n, v in ex.items() if "/" in n and v["risk_causal"] <= al + 1e-12 and (grp is None or n.split("/")[0] in grp))
        new = min([rec] + [min(meth[m]["cost_exhaustive"], meth[m].get("cost_extra", 9e9)) for m in ms])
        out.append(dict(id=k[0], T=k[1], alpha=al, group=g, complete=full, recorded=rec, tuned=new, gain=rec - new, p7=ex["P7"]["cost"], p7_lead_before=rec - ex["P7"]["cost"],
                        p7_lead_after=new - ex["P7"]["cost"]))
print("max |c2f replay - recorded opt/cal|", maxdiff)
for T, _, al in CONFIGS:
    for g in GROUPS:
        R = [r for r in out if (r["T"], r["alpha"], r["group"]) == (T, al, g)]
        if R:
            print(T, al, g, "cells", len(R), "complete", sum(r["complete"] for r in R), "group best improved", sum(r["gain"] > 1e-9 for r in R), "max gain %.4f" % max(r["gain"] for r in R),
                  "mean RB-DP lead %.4f -> %.4f" % (np.mean([r["p7_lead_before"] for r in R]), np.mean([r["p7_lead_after"] for r in R])), "min lead after %.1e" % min(r["p7_lead_after"] for r in R))
json.dump(out, open(RES / "wp2_impact.json", "w"), indent=1)
