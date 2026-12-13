"""Primary comparison and Holm correction for the Stage 4 held-out replay (finalisation item 2).

Primary (declared after Stage 4 was run; see FINALISATION_CHECKLIST.md 2.1): T = 128, B = 6, alpha = 0.1, RB-DP minus
the best fit-selected safe comparator ('ALL'). Secondary family: the same contrast at every Stage 4 configuration
where 'ALL' is defined, Holm-corrected. Inference: dataset-clustered paired bootstrap of the window-pooled mean
difference (10,000 draws, fixed seed), two-sided percentile p-value. Writes results/phase13/primary_stats.json / .md.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from paper_numbers import GROUPS, pick  # noqa: E402
from run_phase13 import RES  # noqa: E402

PRIMARY = (128, 6, 0.1)
N_BOOT = 10_000
rng = np.random.default_rng(20261211)

rows = [json.loads(line) for line in open(RES / "stage4.jsonl")]
by = defaultdict(list)
for r in rows:
    if r["status"] == "replayed":
        by[(r["T"], r["B"], r["alpha"])].append(r)


def contrast(rp, alpha, grp):
    q = [np.array(r["cost"]["P7"]) for r in rp]
    v = [np.array(r["cost"][pick(r["exact"], grp, alpha)]) for r in rp]
    k = len(rp)
    d_sum = np.array([(a - b).sum() for a, b in zip(q, v)])
    c_sum = np.array([b.sum() for b in v])
    n = np.array([len(a) for a in q])
    idx = rng.integers(0, k, (N_BOOT, k))
    bd = d_sum[idx].sum(1) / n[idx].sum(1)
    brel = d_sum[idx].sum(1) / c_sum[idx].sum(1)
    diff = d_sum.sum() / n.sum()
    rel = d_sum.sum() / c_sum.sum()
    p = min(1.0, 2 * min((bd >= 0).mean(), (bd <= 0).mean()))
    p = max(p, 1 / N_BOOT)
    return dict(n_datasets=k, n_windows=int(n.sum()), diff=float(diff), ci=list(map(float, np.percentile(bd, [2.5, 97.5]))),
                rel=float(rel), rel_ci=list(map(float, np.percentile(brel, [2.5, 97.5]))), p=float(p))


out = {"primary_config": list(PRIMARY), "n_boot": N_BOOT, "primary": {}, "family": {}}
rp = by[PRIMARY]
for g, grp in GROUPS.items():
    out["primary"][g] = contrast(rp, PRIMARY[2], grp)

fam = {}
for cfg in sorted(by):
    if cfg == (128, 8, 0.05):  # 'ALL' undefined there (CR / WSR not run; see summarize_stage4.py)
        continue
    fam[str(cfg)] = contrast(by[cfg], cfg[2], None)
order = sorted(fam, key=lambda c: fam[c]["p"])
m, running = len(order), 0.0
for i, c in enumerate(order):
    running = max(running, min(1.0, (m - i) * fam[c]["p"]))
    fam[c]["p_holm"] = running
out["family"] = fam

# Pooled single test across the family: per dataset, relative difference summed over configurations; bootstrap on
# datasets (one cluster per dataset across configurations), so no multiplicity adjustment is needed.
dsum, csum = defaultdict(float), defaultdict(float)
for cfg in sorted(by):
    if str(cfg) not in fam:
        continue
    for r in by[cfg]:
        q, v = np.array(r["cost"]["P7"]), np.array(r["cost"][pick(r["exact"], None, cfg[2])])
        dsum[r["id"]] += (q - v).sum()
        csum[r["id"]] += v.sum()
ids = sorted(dsum)
D, C = np.array([dsum[i] for i in ids]), np.array([csum[i] for i in ids])
idx = rng.integers(0, len(ids), (N_BOOT, len(ids)))
brel = D[idx].sum(1) / C[idx].sum(1)
out["pooled"] = dict(n_datasets=len(ids), rel=float(D.sum() / C.sum()), rel_ci=list(map(float, np.percentile(brel, [2.5, 97.5]))),
                     p=float(max(1 / N_BOOT, min(1.0, 2 * min((brel >= 0).mean(), (brel <= 0).mean())))),
                     negative_point_estimates=int(sum(fam[c]["diff"] < 0 for c in fam)), configurations=len(fam))

L = ["# Stage 4 primary comparison and Holm-corrected family", "",
     f"Primary: T, B, alpha = {PRIMARY}; dataset-clustered paired bootstrap, {N_BOOT} draws. Negative favours RB-DP.", "",
     "| comparator | datasets | windows | RB-DP - comparator [95% CI] | relative [95% CI] | p |", "|---|---|---|---|---|---|"]
for g, s in out["primary"].items():
    L.append(f"| {g} | {s['n_datasets']} | {s['n_windows']} | {s['diff']:+.3f} [{s['ci'][0]:+.3f}, {s['ci'][1]:+.3f}] | "
             f"{100*s['rel']:+.2f}% [{100*s['rel_ci'][0]:+.2f}, {100*s['rel_ci'][1]:+.2f}] | {s['p']:.4f} |")
L += ["", f"Family: RB-DP minus best fit-selected comparator, {m} configurations, Holm over the family.", "",
      "| (T, B, alpha) | datasets | RB-DP - best [95% CI] | relative | p | Holm p |", "|---|---|---|---|---|---|"]
for c in sorted(fam):
    s = fam[c]
    L.append(f"| {c} | {s['n_datasets']} | {s['diff']:+.3f} [{s['ci'][0]:+.3f}, {s['ci'][1]:+.3f}] | {100*s['rel']:+.2f}% | "
             f"{s['p']:.4f} | {s['p_holm']:.4f} |")
# Value-of-information framing at the primary configuration: savings over never promoting, and the held-out price of
# safety on the same windows (RB-DP minus the unrepaired i.i.d.-optimal gate P5, from Phase 14 at G = 201).
p7 = np.concatenate([np.array(r["cost"]["P7"]) for r in rp])
nev = np.concatenate([np.array(r["cost"]["never"]) for r in rp])
best = np.concatenate([np.array(r["cost"][pick(r["exact"], None, PRIMARY[2])]) for r in rp])
voi = {"never": float(nev.mean()), "rbdp": float(p7.mean()), "savings_rbdp": float((nev - p7).mean())}
for g, grp in GROUPS.items():
    c = np.concatenate([np.array(r["cost"][pick(r["exact"], grp, PRIMARY[2])]) for r in rp])
    voi[g] = dict(savings=float((nev - c).mean()), extra_savings_rel=float((nev - p7).mean() / (nev - c).mean() - 1))
P14 = RES.parent / "phase14" / "wp1_p5r.jsonl"
if P14.exists():
    q = {r["id"]: r for r in map(json.loads, open(P14))
         if (r["T"], r["B"], r["alpha"]) == PRIMARY and r["status"] == "replayed"}
    common = [r for r in rp if r["id"] in q]
    a7 = np.concatenate([np.array(q[r["id"]]["res"]["P7"]["cost"]) for r in common])
    a5 = np.concatenate([np.array(q[r["id"]]["res"]["P5"]["cost"]) for r in common])
    prem = float((a7 - a5).mean())
    voi["phase14_rbdp_mean"] = float(a7.mean())
    voi["safety_price"] = dict(n_datasets=len(common), per_window=prem, gain_over_best=float((best - p7).mean()),
                              ratio=float((best - p7).mean() / prem) if prem > 0 else None)
out["voi_primary"] = voi
s = out["pooled"]
L += ["", f"Pooled over the {s['configurations']} configurations ({s['n_datasets']} datasets, clustered by dataset): relative "
      f"difference {100*s['rel']:+.2f}% [{100*s['rel_ci'][0]:+.2f}, {100*s['rel_ci'][1]:+.2f}], p = {s['p']:.4f}; "
      f"point estimate favours RB-DP in {s['negative_point_estimates']} of {s['configurations']} configurations."]
v = out["voi_primary"]
L += ["", f"Savings over never promoting at {PRIMARY}: RB-DP {v['savings_rbdp']:.3f}; extra savings relative to each comparator: "
      + ", ".join(f"{g} {100*v[g]['extra_savings_rel']:+.1f}%" for g in GROUPS)]
if "safety_price" in v:
    sp = v["safety_price"]
    L.append(f"Held-out price of safety (RB-DP - unrepaired i.i.d.-optimal P5, {sp['n_datasets']} datasets): {sp['per_window']:.4f} "
             f"per window; gain over best comparator {sp['gain_over_best']:.4f}; ratio {sp['ratio']:.1f}x")
(RES / "primary_stats.md").write_text("\n".join(L) + "\n")
json.dump(out, open(RES / "primary_stats.json", "w"), indent=1)
print("\n".join(L))
