"""Item 6.0 summary: single-draw against exactly averaged cost, dense against sparse (T = 32, B = 4, alpha = 0.1)."""
import json
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parents[4] / "docs/paper4_continuation/rbdp/results/evidence_work"
R = [json.loads(l) for l in open(D / "base_row.jsonl")]
g = lambda s, k: [np.array(r[s][k]) for r in R]  # noqa: E731
cat = np.concatenate
rng = np.random.default_rng(20261119)
IDX = [rng.integers(0, len(R), len(R)) for _ in range(4000)]


def ci(d):
    s, n = np.array([x.sum() for x in d]), np.array([len(x) for x in d])
    b = [s[i].sum() / n[i].sum() for i in IDX]
    return f"{s.sum() / n.sum():+.4f} [{np.quantile(b, .025):+.4f}, {np.quantile(b, .975):+.4f}]"


print("datasets", len(R), "windows", sum(r["n"] for r in R), "| stored rows reproduced:", max(r["dense"]["match"] for r in R), max(r["sparse"]["match"] for r in R))
for s in ("dense", "sparse"):
    print(s, "single draw", round(cat(g(s, "seed")).mean(), 4), "averaged", round(cat(g(s, "mean")).mean(), 4), "draw - averaged", ci([a - b for a, b in zip(g(s, "seed"), g(s, "mean"))]))
for k in ("seed", "mean"):
    d = [a - b for a, b in zip(g("sparse", k), g("dense", k))]
    print("sparse - dense,", k, ci(d), "| windows differing", int((np.abs(cat(d)) > 1e-9).sum()), "| max", np.abs(cat(d)).max(), "| datasets differing", sum(np.abs(x).max() > 1e-9 for x in d))
    top = sorted(((x.sum(), r["id"], r["n"]) for x, r in zip(d, R)), key=lambda t: -abs(t[0]))[:5]
    print("   largest:", [(round(v, 2), i, n) for v, i, n in top])
d = [np.abs(a - b).max() > 1e-9 for a, b in zip(g("sparse", "mean"), g("dense", "mean"))]
print("datasets whose averaged costs differ: exact-cost gap max", max((abs(r["exact"]["dense"][0] - r["exact"]["sparse"][0]) for r, f in zip(R, d) if f), default=0),
      "| over all", max(abs(r["exact"]["dense"][0] - r["exact"]["sparse"][0]) for r in R), "| risk gap max", max(abs(r["exact"]["dense"][1] - r["exact"]["sparse"][1]) for r in R))
rand = [np.abs(a - b).max() > 1e-9 for a, b in zip(g("dense", "seed"), g("dense", "mean"))]
print("datasets where the dense policy randomises on some window:", sum(rand))
