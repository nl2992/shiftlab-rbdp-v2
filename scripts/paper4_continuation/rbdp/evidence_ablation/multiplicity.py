"""Multiplicity check for the same-rule (E1) comparisons of Table tab:evsame.

Bonferroni over the 35 cells (5 configurations x 7 comparators): dataset-clustered percentile bootstrap at level
1 - 0.05/35, 40000 resamples. Reads stageA.jsonl, stageB.jsonl and the stored Phase 13 rows exactly as summarize.py does
(read only; nothing in Stage 4 is rerun). Output: results/evidence_ablation/multiplicity.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "phase13"))
from paper_numbers import GROUPS, pick  # noqa: E402

DOC = HERE.parents[3] / "docs/paper4_continuation/rbdp/results"
RES = DOC / "evidence_ablation"
CFG = [(32, 4, 0.1), (64, 6, 0.1), (64, 6, 0.05), (128, 6, 0.1), (128, 6, 0.05)]
K, NB, SEED = 35, 40000, 20261201
key = lambda r: (r["T"], r["B"], r["alpha"])  # noqa: E731
load = lambda p: [json.loads(l) for l in open(p)]  # noqa: E731

stored = {}
for r in load(DOC / "phase13/stage4.jsonl") + [dict(x, T=32, B=4, alpha=0.1) for x in load(DOC / "phase13/replay.jsonl")]:
    if r["status"] == "replayed":
        stored.setdefault(key(r), {})[r["id"]] = r
A, HZ = {}, {}
for r in load(RES / "stageA.jsonl"):
    if r["status"] == "replayed":
        A.setdefault(key(r), {})[r["id"]] = r
for r in load(RES / "stageB.jsonl"):
    if r["status"] == "replayed" and r["rule"] == "E1":
        d = HZ.setdefault(key(r), {}).setdefault(r["id"], {"exact": {}, "cost": {}})
        d["exact"].update(r["exact"]); d["cost"].update(r["cost"])

rng = np.random.default_rng(SEED)
out = {}
for cfg in CFG:
    ids = sorted(i for i in A[cfg] if i in stored[cfg] and i in HZ.get(cfg, {}) and "HZ/front/tb" in HZ[cfg][i]["exact"])
    W = rng.multinomial(len(ids), np.full(len(ids), 1 / len(ids)), size=NB)  # dataset weights, shared across the cells of a configuration
    for g, grp in list(GROUPS.items()) + [("mSPRT", None), ("P5r", None)]:
        sums, cnt = [], []
        for i in ids:
            mine = np.array(A[cfg][i]["cost"]["RBDP-E1"])
            if g == "mSPRT":
                y = A[cfg][i]["cost"]["P8c-E1"]
            elif g == "P5r":
                y = A[cfg][i]["cost"]["P5r-E1"]
            else:
                st = stored[cfg][i]
                ex = {k: v for k, v in st["exact"].items() if not k.startswith("HZ/")} | HZ[cfg][i]["exact"]
                co = {k: v for k, v in st["cost"].items() if not k.startswith("HZ/")} | HZ[cfg][i]["cost"]
                y = co[pick(ex, grp, cfg[2])]
            d = mine - np.array(y)
            sums.append(d.sum()); cnt.append(len(d))
        sums, cnt = np.array(sums), np.array(cnt)
        bs = (W @ sums) / (W @ cnt)
        lo, hi = np.percentile(bs, [100 * 0.025 / K, 100 * (1 - 0.025 / K)])
        out[f"{cfg}|{g}"] = dict(n=len(ids), mean=float(sums.sum() / cnt.sum()), lo=float(lo), hi=float(hi), excludes_zero=bool(hi < 0 or lo > 0))
json.dump(out, open(RES / "multiplicity.json", "w"), indent=1)
for k, v in out.items():
    print(k, v["n"], f"{v['mean']:+.3f} [{v['lo']:+.3f}, {v['hi']:+.3f}]", "*" if v["excludes_zero"] else "")
print("cells excluding zero after Bonferroni:", sum(v["excludes_zero"] for v in out.values()), "of", len(out))
