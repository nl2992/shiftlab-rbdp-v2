"""Large-budget behaviour (T -> infinity limits): the betting gate of Theorem evidence3 by simulation, its closed-form bound,
and the stake-1 power bound. Writes results/asymptotics.json."""
import json, math
import numpy as np
from common import RES

rng = np.random.default_rng(5)
rows = []
for r in (0.2, 0.4, 0.6, 0.8):
    for g in (0.25, 0.5, 0.75):
        for alpha in (0.05, 0.1):
            a, lam = math.sqrt(g), g * r * r
            v1 = g * r / (2 * (1 - r))
            N_bound = 4 * math.log(2 / alpha) / lam**2
            s = 1 - math.log2(1 + a * r * r)
            pib = min(0.5, 2 ** (s - 1) * alpha**s)
            rec = dict(r=r, g=g, alpha=alpha, v1=v1, lam=lam, N_alpha_bound=N_bound, pibar=pib)
            if N_bound < 2e4:
                n = 4000
                logM, used, alive = np.full(n, math.log(alpha)), np.zeros(n), np.ones(n, bool)
                while alive.any():
                    m = int(alive.sum())
                    first = rng.random(m) < 0.5
                    p = np.where(first, (1 + g * r * r) / 2, (1 + g * r) / 2)
                    win = rng.random(m) < p
                    logM[alive] += np.where(win, math.log1p(lam), math.log1p(-lam))
                    used[alive] += 2
                    alive &= logM < -1e-12
                rec["labels_mean"], rec["labels_se"] = float(used.mean()), float(used.std() / n**0.5)
                assert rec["labels_mean"] <= N_bound + 3 * rec["labels_se"]
            # budget beyond which the proved stake-1 gap is positive
            rec["B_positive_bound"] = (N_bound * v1 + a * r / (1 - r * r)) / ((1 - pib) * v1)
            rows.append(rec)
            print({k: round(v, 4) for k, v in rec.items()}, flush=True)
json.dump(rows, open(RES / "asymptotics.json", "w"), indent=1)
