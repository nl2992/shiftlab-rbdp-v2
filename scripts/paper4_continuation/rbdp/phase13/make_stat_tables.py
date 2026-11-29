"""Phase 13: statistic tables computed with the authors' reference packages (comparecast 1.0.0, confseq 0.0.11).

Every comparator statistic used here depends only on the ordered sequence of queried labels y in {0, 1} (the score
difference is D = 2y - 1), so for label budgets B <= BMAX it is tabulated exactly for all 2^(BMAX+1) - 1 sequences by
calling the packages themselves. The planning code (comparators.py, project venv) only looks values up.

  CR-EB   Choe & Ramdas (2024), Thm 2 / Prop 1: one-sided empirical Bernstein CS, confseq_eb(D, alpha, lo=-1,
          lcb_only=True, c=2) (gamma-exponential mixture boundary, v_opt=10); statistic = lower confidence bound.
  CR-EB2  the package's default two-sided EB CS, confseq_eb(D, alpha, lo=-1, hi=1); statistic = LCB.
  CR-E    Choe & Ramdas e-process for the weak null mean(D) <= 0: eprocess_expm(D, c=2, alpha_opt=alpha/2), the
          defaults of compare_forecasts; statistic = log E_t.
  WSR-aG  Waudby-Smith & Ramdas (2024) aGRAPA bets lambda_aKelly(y, 1/2), one-sided (clipped to [0, trunc/m] with
          trunc = 1/2, as betting_mart's default truncation); statistic = log K_t, K_t = prod (1 + lambda_i (y_i - 1/2)).
  WSR-PE  predictable plug-in EB bets lambda_predmix_eb(y, alpha), same one-sided clipping; statistic = log K_t.

Run (system Python 3.9 venv with comparecast installed, see PROTOCOL):
    <venv39>/bin/python scripts/paper4_continuation/rbdp/phase13/make_stat_tables.py
"""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from comparecast.confseq import confseq_eb
from comparecast.eprocess import eprocess_expm
from confseq.betting_strategies import lambda_aKelly, lambda_predmix_eb

ROOT = Path(__file__).resolve().parents[4]
OUT = ROOT / "docs/paper4_continuation/rbdp/results/phase13/stat_tables.json"
BMAX = 8
ALPHAS = (0.05, 0.1)
M, TRUNC = 0.5, 0.5


def kprocess(y, lam):
    lam = np.clip(lam, 0.0, TRUNC / M)
    return float(np.sum(np.log1p(lam * (y - M))))


def stats(y, alpha):
    y = np.asarray(y, float)
    d = 2 * y - 1
    out = {}
    out["CR-EB"] = float(confseq_eb(d, alpha=alpha, lo=-1.0, lcb_only=True, c=2.0).lcbs[-1])
    out["CR-EB2"] = float(confseq_eb(d, alpha=alpha, lo=-1.0, hi=1.0).lcbs[-1])
    out["CR-E"] = float(np.log(eprocess_expm(d, c=2.0, alpha_opt=alpha / 2)[-1]))
    out["WSR-aG"] = kprocess(y, lambda_aKelly(y, M))
    out["WSR-PE"] = kprocess(y, lambda_predmix_eb(y, alpha=alpha))
    return out


if __name__ == "__main__":
    OUT.parent.mkdir(parents=True, exist_ok=True)
    tab = {}
    for alpha in ALPHAS:
        rows = {}
        for k in range(1, BMAX + 1):
            for y in itertools.product((0, 1), repeat=k):
                rows["".join(map(str, y))] = stats(list(y), alpha)
        tab[str(alpha)] = rows
    meta = dict(bmax=BMAX, alphas=ALPHAS, python=sys.version.split()[0],
                packages={"comparecast": __import__("comparecast").__version__ if hasattr(__import__("comparecast"), "__version__") else "1.0.0",
                          "confseq": "0.0.11"})
    json.dump({"meta": meta, "tables": tab}, open(OUT, "w"))
    n = sum(len(v) for v in tab.values())
    print("wrote", OUT, n, "rows")
    ex = tab["0.1"]
    for s in ("1", "11", "111", "1111", "11111111", "10101010"):
        print(s, {k: round(v, 4) for k, v in ex[s].items()})
    assert all(math.isfinite(v) for r in ex.values() for v in r.values())
