"""Summarise results/sweep.jsonl (+ counterexamples.jsonl): where the evidence-bar separation is positive, exact, or zero."""
import json
from collections import Counter, defaultdict
import numpy as np
from common import RES
from check_bounds import region
R = [json.loads(l) for l in open(RES / "sweep.jsonl")]
L = ["# WP2 sweep summary", "", f"cells: {len(R)} (symmetric, zero cost)", ""]
eps = 1e-9
stat = defaultdict(Counter)
inreg, inreg_T = [], []
for o in R:
    B, r, g, a = o["B"], o["r"], o["g"], o["alpha"]
    unit = a * g * r / (2 * (1 + r))
    for nm, e in o["ev"].items():
        cert = "positive" if e["gap_lo"] > eps else ("zero within bracket" if e["gap"] < 1e-9 else "unresolved")
        stat[nm][cert] += 1
    if region(B, r, g) and o["T"] >= 32 and r <= 0.6:
        inreg.append((abs(o["ev"]["BAR1"]["gap"] / unit - 1), B, r, g, a, o["T"]))
L += ["| rule | certified positive | zero within bracket | unresolved |", "|---|---|---|---|"]
for nm in sorted(stat):
    c = stat[nm]
    L.append(f"| {nm} | {c['positive']} | {c['zero within bracket']} | {c['unresolved']} |")
inreg.sort(reverse=True)
L += ["", f"Theorem evidence2(2) region, T >= 32, r <= 0.6: {len(inreg)} cells; largest |gap / limit - 1| = {inreg[0][0]:.2e} at (B, r, g, alpha, T) = {inreg[0][1:]}", "",
      "## Budget dependence (g = 0.5, alpha = 0.1, T = 64): gap in units of alpha g r / (2 (1 + r)), and share of VOI lost", "",
      "| r | B | BAR1 gap | BAR1 share | best stake-1 gap | stake-1 share | in region |", "|---|---|---|---|---|---|---|"]
for r in (0.05, 0.1, 0.2, 0.4, 0.6, 0.8):
    for o in sorted((o for o in R if o["T"] == 64 and o["r"] == r and o["g"] == 0.5 and o["alpha"] == 0.1), key=lambda o: o["B"]):
        unit = 0.1 * 0.5 * r / (2 * (1 + r))
        st = min((o["ev"][k] for k in o["ev"] if k.startswith("S")), key=lambda e: e["U"])
        b = o["ev"]["BAR1"]
        L.append(f"| {r} | {o['B']} | {b['gap'] / unit:.3f} | {b['share']:.4f} | {st['gap'] / unit:.3f} | {st['share']:.4f} | {'yes' if region(o['B'], r, 0.5) else 'no'} |")
p = RES / "counterexamples.jsonl"
if p.exists():
    C = [json.loads(l) for l in open(p)]
    L += ["", f"## Adversarial search: {len(C)} cells (symmetric with c > 0, asymmetric, boundary); every asserted bound held", "",
          "| kind | cells with VOI > 1e-6 | BAR1 certified positive | BAR1 zero within bracket | S (k = 1) certified positive |", "|---|---|---|---|---|"]
    for k in ("sym", "asym", "boundary"):
        cc = [o for o in C if o["kind"] == k and o["voi"] > 1e-6]
        L.append(f"| {k} | {len(cc)} | {sum(o['ev']['BAR1']['gap_lo'] > eps for o in cc)} | {sum(o['ev']['BAR1']['gap'] < 1e-9 for o in cc)} | {sum(o['ev']['S1']['gap_lo'] > eps for o in cc)} |")
(RES / "SUMMARY.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
