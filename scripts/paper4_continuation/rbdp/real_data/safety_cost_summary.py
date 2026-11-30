"""WP5: how often adaptive-null safety is nearly free, and how much adaptive risk it avoids (reads existing records only).

Promotion census: the 102 evaluated datasets (phase 8 census; T in {16, 32}, B <= 4, alpha = 0.1). Cross-domain panel: the 528
settings on 44 chains. Price of safety = (RB-DP cost - i.i.d.-optimal cost) / VOI_iid. Writes results/safety_cost_summary.json.
"""
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[4] / "docs/paper4_continuation/rbdp/real_data/results"
out = {}
ev = [r for r in map(json.loads, open(next(R.glob("phase8*census*.jsonl")))) if r["status"] == "evaluated"]
cells = [[c for c in r["cells"] if c["status"] == "ok"] for r in ev]
best = [max(cs, key=lambda c: c["rho_Gamma"]) for cs in cells]
rho, Gam = np.array([c["rho_Gamma"] for c in best]), np.array([max(c["Gamma"] for c in cs) for cs in cells])
risk = np.array([max(c["risk_causal_of_iid_policy"] for c in cs) for cs in cells]) / 0.1
bad = risk > 1 + 1e-9
allc = [c for cs in cells for c in cs]
out["census"] = dict(n=len(ev), rho_le_1e3=int((rho <= 1e-3).sum()), Gamma_max=float(Gam.max()), unsafe=int(bad.sum()),
                     risk_max=float(risk.max()), unsafe_rho_median=float(np.median(rho[bad])), unsafe_Gamma_max=float(Gam[bad].max()),
                     unsafe_Gamma_median=float(np.median(Gam[bad])), unsafe_risk=sorted(map(float, np.round(risk[bad], 3))),
                     unsafe_rho=sorted(map(float, np.round(rho[bad], 5))),
                     safe_and_free=int(((~bad) & (rho <= 1e-3)).sum()), cells=len(allc),
                     cells_rho_le_1e3=int(sum(c["rho_Gamma"] <= 1e-3 for c in allc)))
rows = defaultdict(dict)
for f in ("phase7_baselines_T16_32/settings.jsonl", "phase10_baselines/settings.jsonl", "phase10c_baselines/settings.jsonl"):
    for line in open(R / f):
        r = json.loads(line)
        if "policy" in r:
            rows[(r["chain_id"], r["alpha"], r["B"], r["T"])][r["policy"].split("_")[0]] = r
P = []
for k, d in rows.items():
    c5, c7, C0 = d["P5"]["cost"], d["P7"]["cost"], d["P7"]["C0"]
    voi = C0 - c5
    P.append((k[0], d["P5"]["risk_causal"] / k[1], (c7 - c5) / voi if voi > 1e-9 else 0.0, c7 - c5,
              max(d[p]["risk_causal"] for p in ("P3", "P4", "P5")) / k[1]))
rk, pr, ga = (np.array([p[i] for p in P]) for i in (1, 2, 3))
b = rk > 1 + 1e-9
out["panel"] = dict(n=len(P), chains=len({p[0] for p in P}), iid_opt_unsafe=int(b.sum()), price_le_1pct=int((pr <= 0.01).sum()),
                    price_le_5pct=int((pr <= 0.05).sum()), unsafe_price_le_5pct=int((b & (pr <= 0.05)).sum()),
                    unsafe_price_le_1pct=int((b & (pr <= 0.01)).sum()), unsafe_price_median=float(np.median(pr[b])),
                    unsafe_price_q=list(map(float, np.percentile(pr[b], [10, 25, 50, 75, 90]))), price_max=float(pr.max()),
                    unsafe_risk_median=float(np.median(rk[b])), risk_max=float(rk.max()))
json.dump(out, open(R / "safety_cost_summary.json", "w"), indent=1)
print(json.dumps(out, indent=1))
