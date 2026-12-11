"""(a) Room to improve on held-out data: RB-DP against never-promote, always-challenger and the better of the two in hindsight, per dataset.
(b) Can the fit half alone flag the datasets whose fit fails on held-out data? Fit-half-only features: early-vs-late drift and held-in
log-likelihood loss from a 50/50 refit. Four B = 6 configurations, G = 201 records. Writes results/phase14/recoverable.json."""
from p14lib import *  # noqa: F401,F403
from scipy.stats import mannwhitneyu

import fit as ft

rows = [r for r in map(json.loads, open(RES / "promotion_diag.jsonl")) if r["status"] == "ok"]
rng = np.random.default_rng(SEED)
J = {}
# misfit labels: BH 5% worse than the fit predicts, per configuration
for cfg in CONFIGS:
    Q = [r for r in rows if (r["T"], r["B"], r["alpha"]) == cfg]
    tot = dict(n=0, p7=0.0, orc=0.0, never=0.0)
    wrong, missed = 0.0, 0.0
    for r in Q:
        W = [[int(v) for v in w] for w in windows(r["id"], cfg[0])]
        n = len(W)
        x = np.array([sum(w) for w in W], float)  # never-promote cost per window = wins of the challenger
        alw = cfg[0] - x
        p7 = x + np.array(r["real"]["diff"])
        best = min(x.mean(), alw.mean())
        tot["n"] += n
        tot["p7"] += p7.sum()
        tot["never"] += x.sum()
        tot["orc"] += best * n
        d = (p7.mean() - best) * n
        if x.mean() <= alw.mean():
            wrong += d  # staying was right in hindsight: regret is wrong promotion
        else:
            missed += d  # the challenger was right: regret is late or missing promotion
    J[str(cfg)] = dict(pooled_rbdp=tot["p7"] / tot["n"], pooled_never=tot["never"] / tot["n"], pooled_best_static=tot["orc"] / tot["n"], regret=(tot["p7"] - tot["orc"]) / tot["n"],
                       regret_wrong=wrong / tot["n"], regret_missed=missed / tot["n"], saved_vs_never=(tot["never"] - tot["p7"]) / tot["n"])
    print(cfg, {k: round(v, 3) for k, v in J[str(cfg)].items()})

print("\nfit-half features against misfit (worse than the fit predicts, BH 5%, worse-than-fit at T=128 alpha=0.1)")
ep = {}
for rec in datasets():
    d, n = next((dd, nn) for c, dd, nn in p8.dataset_list() if c == rec["id"])
    fit_eps, _ = p8.split_episodes(p8.episodes_of(d, n))
    z = np.concatenate([np.asarray(e, int) for e in fit_eps if len(e)])
    h = len(z) // 2
    a, b = z[:h], z[h:]
    blk = [z[i:i + 200].mean() for i in range(0, len(z) - 199, 200)]
    ep[rec["id"]] = dict(early_late=float(a.mean() - b.mean()), abs_early_late=float(abs(a.mean() - b.mean())), block_sd=float(np.std(blk)) if len(blk) > 1 else 0.0, trend=float(np.polyfit(np.arange(len(blk)), blk, 1)[0]) if len(blk) > 2 else 0.0,
                          late=float(b.mean()), n=len(z))
for cfg in CONFIGS:
    Q = [r for r in rows if (r["T"], r["B"], r["alpha"]) == cfg]
    lo = []
    for r in Q:
        s, n, o = np.array(r["sim"]["diff"]), r["n_windows"], np.mean(r["real"]["diff"])
        m = s[rng.integers(0, len(s), (20000, n))].mean(1)
        lo.append(((m >= o - 1e-9).sum() + 1) / 20001)
    p = np.array(lo)
    k = (np.sort(p) <= 0.05 * np.arange(1, len(p) + 1) / len(p))
    mis = np.zeros(len(p), bool)
    if k.any():
        mis[np.argsort(p)[: k.nonzero()[0].max() + 1]] = True
    shift = np.array([np.mean([sum(w) for w in windows(r["id"], cfg[0])]) / cfg[0] - ep[r["id"]]["late"] for r in Q])
    out = {}
    for f in ("abs_early_late", "block_sd", "trend", "early_late"):
        x = np.array([ep[r["id"]][f] for r in Q])
        y = np.abs(x) if f == "trend" else x
        u = mannwhitneyu(y[mis], y[~mis], alternative="two-sided")
        out[f] = (float(u.statistic / (mis.sum() * (~mis).sum())), float(u.pvalue))
    J.setdefault("features", {})[str(cfg)] = {f: dict(auc=v[0], p=v[1]) for f, v in out.items()}
    print(cfg, "misfit", mis.sum(), {f: "AUC %.2f p %.3f" % v for f, v in out.items()}, "| median held-out minus late-fit win rate: misfit %+.3f, rest %+.3f" % (np.median(shift[mis]), np.median(shift[~mis])))
json.dump(J, open(RES / "recoverable.json", "w"), indent=1, default=float)
