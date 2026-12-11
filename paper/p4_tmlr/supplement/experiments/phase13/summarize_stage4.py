"""Stage 4 summary: held-out replay at larger horizons / budgets, per configuration (T, B, alpha).

For each published method, its fit-selected variant per dataset (lowest exact fitted-model cost among its safe
variants), and 'best' over all variants; RB-DP - method with dataset-clustered bootstrap CI; per-dataset counts;
coverage (datasets run of those with at least one window). Writes results/phase13/stage4_summary.md / .json.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from paper_numbers import GROUPS, TIE, pick  # noqa: E402
from run_phase13 import RES  # noqa: E402
from summarize import boot  # noqa: E402

rows = [json.loads(line) for line in open(RES / "stage4.jsonl")] if (RES / "stage4.jsonl").exists() else []
by = defaultdict(list)
for r in rows:
    by[(r["T"], r["B"], r["alpha"])].append(r)
L, J = ["# Stage 4: held-out replay at larger horizons and budgets", ""], {}
for cfg in sorted(by):
    T, B, alpha = cfg
    rp = [r for r in by[cfg] if r["status"] == "replayed"]
    if not rp:
        continue
    p7 = np.concatenate([np.array(r["cost"]["P7"]) for r in rp])
    L += [f"## T = {T}, B = {B}, alpha = {alpha}", "",
          f"datasets replayed: {len(rp)} (of {len(by[cfg])} attempted); windows: {sum(r['n_windows'] for r in rp)}; "
          f"RB-DP mean realised cost {p7.mean():.4f}; max exact RB-DP risk / alpha "
          f"{max(r['exact']['P7']['risk_causal'] for r in rp) / alpha:.4f}", "",
          "| method | mean cost | RB-DP - method [95% CI] | RB-DP lower / tie / higher | max risk/alpha |", "|---|---|---|---|---|"]
    J[str(cfg)] = {"n": len(rp), "p7_mean": float(p7.mean())}
    for g, grp in GROUPS.items():
        if (cfg == (64, 8, 0.05) and g == "CR") or (cfg == (128, 8, 0.05) and g in {"CR", "WSR", "ALL"}):
            continue
        vals, diffs, w, t, l, mr = [], [], 0, 0, 0, 0.0
        for r in rp:
            nm = pick(r["exact"], grp, alpha)
            v, q = np.array(r["cost"][nm]), np.array(r["cost"]["P7"])
            vals.append(v)
            diffs.append(q - v)
            dd = q.mean() - v.mean()
            w += dd < -TIE
            t += abs(dd) <= TIE
            l += dd > TIE
            mr = max(mr, r["exact"][nm]["risk_causal"] / alpha)
        allv, alld = np.concatenate(vals), np.concatenate(diffs)
        ci = boot(diffs)
        J[str(cfg)][g] = dict(mean=float(allv.mean()), diff=float(alld.mean()), ci=list(map(float, ci)), wtl=[int(w), int(t), int(l)])
        L.append(f"| {g} | {allv.mean():.4f} | {alld.mean():+.4f} [{ci[0]:+.4f}, {ci[1]:+.4f}] | {w}/{t}/{l} | {mr:.4f} |")
    sec = [np.mean([r["p7_solve_s"] for r in rp]), np.mean([r["comparators_s"] for r in rp])]
    L += ["", f"mean time per dataset: RB-DP solve {sec[0]:.1f}s; calibrating and replaying the 42 comparator variants {sec[1]:.1f}s; "
          f"peak RSS {max(r['peak_rss_mb'] for r in rp):.0f} MB", ""]
(RES / "stage4_summary.md").write_text("\n".join(L) + "\n")
json.dump(J, open(RES / "stage4_summary.json", "w"), indent=1)
print("\n".join(L))
