"""Where does RB-DP fail? Saved WP1 records (G = 201) plus the held-out label windows of the four B = 6 configurations. Diagnosis only.
Failure A: RB-DP dearer than never promoting on a dataset. Failure B: dearer than P5r_lex. Writes results/phase14/failure_point.json."""
from p14lib import *  # noqa: F401,F403
from scipy.stats import mannwhitneyu

rows = [r for r in map(json.loads, open(RES / "wp1_p5r_G201.jsonl")) if r["status"] == "replayed"]
info = {r["id"]: r for r in datasets()}
m = lambda r, p: float(np.mean(r["res"][p]["cost"]))  # noqa: E731


def feats(r):
    sp = info[r["id"]]["solver_params"]
    T = r["T"]
    W = np.array([[int(v) for v in w] for w in windows(r["id"], T)])
    real = W.mean()
    fit_mean = r["C0"] / T
    wm = W.mean(axis=1)
    half = np.abs(W[:, : T // 2].mean(1) - W[:, T // 2:].mean(1)).mean()
    return dict(
        # after the fact
        shift=real - fit_mean, abs_shift=abs(real - fit_mean), window_sd=float(wm.std()), within_shift=float(half), held_win_rate=float(real),
        share_windows_win_le_half=float((wm <= 0.5).mean()), n_windows=len(W),
        # available before deployment
        fit_mean=fit_mean, pred_saving=(r["C0"] - r["P7"]["cost"]) / T, pred_saving_share=(r["C0"] - r["P7"]["cost"]) / r["C0"],
        persistence=1 - sp["t01"] - sp["t10"], gap_e=sp["e1"] - sp["e0"], e1=sp["e1"], stationary=sp["t01"] / (sp["t01"] + sp["t10"]),
        mean_regime_length=1 / (sp["t01"] + sp["t10"]), n_fit=info[r["id"]]["n_fit_rounds"], premium_vs_p5=(r["P7"]["cost"] - r["P5"]["cost"]), p5_risk_ratio=r["P5"]["risk_causal"] / r["alpha"])


def auc(x, y):
    """AUC of feature x for label y, and the two-sided Mann-Whitney p value."""
    a, b = x[y], x[~y]
    if len(a) < 3 or len(b) < 3:
        return None
    u = mannwhitneyu(a, b, alternative="two-sided")
    return float(u.statistic / (len(a) * len(b))), float(u.pvalue)


def stump(x, y):
    """Best single threshold and its leave-one-out balanced accuracy (a threshold tuned and tested on the same data overstates itself)."""
    def best(X, Y):
        if not (Y.any() and (~Y).any()):
            return 0.5, 0.0, 1
        u = np.unique(X)
        cut = (u[1:] + u[:-1]) / 2 if len(u) > 1 else u
        out = []
        for t in cut:
            hi = X > t
            b = (hi[Y].mean() + (~hi)[~Y].mean()) / 2
            out += [(b, t, 1), (1 - b, t, -1)]
        return max(out)

    full = best(x, y)
    hit = []
    for i in range(len(x)):
        k = np.arange(len(x)) != i
        if not (y[k].any() and (~y[k]).any()):
            continue
        _, t, s = best(x[k], y[k])
        hit.append((((x[i] > t) if s > 0 else (x[i] <= t)) == y[i], y[i]))
    h = np.array([a for a, _ in hit]), np.array([b for _, b in hit])
    loo = (h[0][h[1]].mean() + h[0][~h[1]].mean()) / 2
    return float(full[0]), float(full[1]), int(full[2]), float(loo)


OUT = {}
for cfg in CONFIGS:
    R = [r for r in rows if (r["T"], r["B"], r["alpha"]) == cfg]
    F = [feats(r) for r in R]
    dn = np.array([m(r, "P7") - m(r, "never") for r in R])
    dp = np.array([m(r, "P7") - m(r, "P5r_lex") for r in R])
    OUT[str(cfg)] = {}
    for nm, y, sel in (("A_vs_never", dn > 1e-9, np.ones(len(R), bool)), ("B_vs_P5r_unsafe", dp > 1e-9, np.array([r["P5"]["risk_causal"] > cfg[2] + 1e-9 for r in R]))):
        Y, X = y[sel], [f for f, s in zip(F, sel) if s]
        print(f"\n## {cfg} {nm}: {int(Y.sum())} fail of {len(Y)}; non-fail mean diff {(dn if nm[0] == 'A' else dp)[sel][~Y].mean():+.2f}, fail mean diff {(dn if nm[0] == 'A' else dp)[sel][Y].mean():+.3f}")
        res = {}
        for k in F[0]:
            x = np.array([f[k] for f in X], float)
            a = auc(x, Y)
            if a:
                res[k] = dict(auc=a[0], p=a[1], stump=stump(x, Y))
        for k, v in sorted(res.items(), key=lambda kv: -abs(kv[1]["auc"] - 0.5))[:7]:
            print(f"   {k:24s} AUC {v['auc']:.2f} p {v['p']:.4f} | best threshold {v['stump'][1]:+.4g} ({'above' if v['stump'][2] > 0 else 'below'} = fail) in-sample bal.acc {v['stump'][0]:.2f}, leave-one-out {v['stump'][3]:.2f}")
        OUT[str(cfg)][nm] = res
json.dump(OUT, open(RES / "failure_point.json", "w"), indent=1, default=float)
