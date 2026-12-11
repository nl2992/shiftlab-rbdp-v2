"""Concentration of RB-DP's held-out gain over P5r_lex (saved WP1 records only; diagnosis, nothing is tuned).
Differences are RB-DP minus P5r_lex per window (negative: RB-DP cheaper). Writes results/phase14/concentration.json."""
import re
from collections import defaultdict

from p14lib import *  # noqa: F401,F403
from scipy.stats import binomtest, wilcoxon

rd = lambda g: [r for r in map(json.loads, open(RES / f"wp1_p5r_G{g}.jsonl")) if r["status"] == "replayed"]  # noqa: E731


def family(i):
    n = i.split("/")[1]
    return re.match(r"[A-Za-z]+", n)[0] if i.startswith("screen100") else n


def boot_groups(groups, n=4000, seed=SEED):
    """Bootstrap of the window-pooled mean, resampling whole groups of (sum, count)."""
    rng = np.random.default_rng(seed)
    s, m = np.array([g[0] for g in groups]), np.array([g[1] for g in groups])
    ix = rng.integers(0, len(groups), (n, len(groups)))
    return np.percentile(s[ix].sum(1) / m[ix].sum(1), [2.5, 97.5])


OUT = {}
for G in (201, 401):
    for cfg in CONFIGS:
        R = [r for r in rd(G) if (r["T"], r["B"], r["alpha"]) == cfg]
        al = cfg[2]
        D = {r["id"]: np.array(r["res"]["P7"]["cost"]) - np.array(r["res"]["P5r_lex"]["cost"]) for r in R}
        S = {k: (v.sum(), len(v)) for k, v in D.items()}
        N, tot = sum(c for _, c in S.values()), sum(s for s, _ in S.values())
        pooled = tot / N
        loo = {k: (tot - s) / (N - c) for k, (s, c) in S.items()}
        order = sorted(S, key=lambda k: S[k][0])  # most negative total first
        trim = {}
        for k in (1, 2, 3):
            drop = set(order[:k]) | set(order[-k:])
            trim[k] = sum(S[j][0] for j in S if j not in drop) / sum(S[j][1] for j in S if j not in drop)
        lo = order[:3]
        one = {k: (tot - sum(S[j][0] for j in order[:k])) / (N - sum(S[j][1] for j in order[:k])) for k in (1, 3)}
        means = {k: s / c for k, (s, c) in S.items()}
        nz = [v for v in means.values() if abs(v) > 1e-9]
        neg, pos = sum(v < 0 for v in nz), sum(v > 0 for v in nz)
        fam = defaultdict(lambda: [0.0, 0])
        for k, (s, c) in S.items():
            fam[family(k)][0] += s
            fam[family(k)][1] += c
        loo_f = {f: (tot - v[0]) / (N - v[1]) for f, v in fam.items()}
        un = [r["id"] for r in R if r["P5"]["risk_causal"] > al + 1e-9]
        su = sum(S[k][0] for k in un)
        cu = sum(S[k][1] for k in un)
        q = dict(pooled=pooled, ci_dataset=list(boot_groups(list(S.values()))), ci_family=list(boot_groups([tuple(v) for v in fam.values()])), n_families=len(fam),
                 loo_min=min(loo.values()), loo_max=max(loo.values()), loo_worst=max(loo, key=loo.get), trim2=trim, drop_best=one, wins=neg, losses=pos,
                 sign_p=binomtest(neg, neg + pos).pvalue if neg + pos else 1.0, wilcoxon_p=float(wilcoxon(nz).pvalue) if len(nz) > 5 else None,
                 loo_family_max=max(loo_f.values()), loo_family_worst=max(loo_f, key=loo_f.get), unsafe_n=len(un), unsafe_pooled=su / cu if cu else 0.0,
                 unsafe_ci=list(boot_groups([S[k] for k in un])), unsafe_windows=cu, safe_pooled=(tot - su) / (N - cu), top=[(k, S[k][0] / N) for k in order[:4]],
                 bottom=[(k, S[k][0] / N) for k in order[::-1][:3]], hhi=float(sum((s / sum(abs(x) for x, _ in S.values())) ** 2 for s, _ in S.values())))
        OUT[f"G{G},{cfg}"] = q
        print(f"\n## G={G} {cfg}: pooled {pooled:+.4f}  dataset CI [{q['ci_dataset'][0]:+.3f},{q['ci_dataset'][1]:+.3f}]  family CI [{q['ci_family'][0]:+.3f},{q['ci_family'][1]:+.3f}] ({len(fam)} families)")
        print(f"   leave-one-dataset-out {q['loo_min']:+.4f}..{q['loo_max']:+.4f} (most affected without {q['loo_worst'][:30]}); leave-one-family-out worst {q['loo_family_max']:+.4f} ({q['loo_family_worst']})")
        print(f"   drop k best AND k worst: {[f'{k}:{v:+.4f}' for k, v in trim.items()]}; drop best only 1/3: {one[1]:+.4f}/{one[3]:+.4f}")
        print(f"   wins/losses {neg}/{pos} sign p {q['sign_p']:.3f} wilcoxon p {q['wilcoxon_p']}; P5-unsafe subset ({len(un)} ds, {cu} windows): {q['unsafe_pooled']:+.3f} [{q['unsafe_ci'][0]:+.3f},{q['unsafe_ci'][1]:+.3f}]; P5-safe rest {q['safe_pooled']:+.5f}")
        print("   top", [(k[:26], round(v, 4)) for k, v in q["top"]], "bottom", [(k[:26], round(v, 4)) for k, v in q["bottom"]])
json.dump(OUT, open(RES / "concentration.json", "w"), indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x))
