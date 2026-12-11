"""Post-mortem on saved WP1 records (G = 201): where RB-DP loses on held-out data and what goes with it. Diagnosis only, nothing is tuned."""
from p14lib import *  # noqa: F401,F403
from summarize14 import boot  # noqa: E402
from scipy.stats import spearmanr

rows = [r for r in map(json.loads, open(RES / "wp1_p5r_G201.jsonl")) if r["status"] == "replayed"]
cen = {r["id"]: r for r in datasets()}
m = lambda r, p: float(np.mean(r["res"][p]["cost"]))  # noqa: E731
for cfg in CONFIGS:
    R = [r for r in rows if (r["T"], r["B"], r["alpha"]) == cfg]
    n = sum(r["n_windows"] for r in R)
    d = {r["id"]: (m(r, "P7") - m(r, "P5r_lex")) * r["n_windows"] / n for r in R}
    s = sorted(d.items(), key=lambda kv: kv[1])
    tot = sum(d.values())
    print("\n##", cfg, "datasets", len(R), "windows per dataset median", np.median([r["n_windows"] for r in R]), "min", min(r["n_windows"] for r in R))
    nz = [x for x in d.values() if abs(x) > 1e-12]
    print("(1) pooled vs P5r %.4f from %d non-tied datasets; top gains" % (tot, len(nz)), [(k, round(v, 4)) for k, v in s[:4]], "top losses", [(k, round(v, 4)) for k, v in s[::-1][:4] if v > 1e-12])
    print("    without top 1 / top 3 gains: %.4f / %.4f" % (tot - s[0][1], tot - sum(v for _, v in s[:3])))
    # loss against never promoting
    nv = [(r, m(r, "P7") - m(r, "never")) for r in R]
    bad = [(r, x) for r, x in nv if x > 1e-9]
    print("(2) worse than never promoting on", len(bad), "; pooled RB-DP-never %.3f; sum of those losses per window %.3f" % (sum(x * r["n_windows"] for r, x in nv) / n, sum(x * r["n_windows"] for r, x in bad) / n))
    for r, x in sorted(bad, key=lambda z: -z[1] * z[0]["n_windows"])[:5]:
        print("     ", r["id"][:34], "loss/window %.2f windows %d predicted saving %.2f promoted %.2f" % (x, r["n_windows"], r["C0"] - r["P7"]["cost"], np.mean(r["res"]["P7"]["promoted"])))
    # fit vs held-out: predicted cost against realised cost
    gap = np.array([m(r, "P7") - r["P7"]["cost"] for r in R])
    ng = np.array([m(r, "never") - r["C0"] for r in R])
    sv_p = np.array([r["C0"] - r["P7"]["cost"] for r in R])
    sv_r = np.array([m(r, "never") - m(r, "P7") for r in R])
    print("(3) realised - predicted cost: RB-DP median %.2f mean %.2f; never: median %.2f mean %.2f; |gap|>5 on %d" % (np.median(gap), gap.mean(), np.median(ng), ng.mean(), (abs(gap) > 5).sum()))
    print("    predicted saving mean %.2f, realised saving mean %.2f; spearman %.2f" % (sv_p.mean(), sv_r.mean(), spearmanr(sv_p, sv_r)[0]))
    # does drift explain? realised challenger-win rate held out vs stationary fitted
    sh = np.array([ng[i] / cfg[0] for i in range(len(R))])
    loss = np.array([sv_r[i] < -1e-9 for i in range(len(R))])
    print("    win-rate shift held-out minus fit (per round): datasets where RB-DP loses to never mean %+.3f, others %+.3f" % (sh[loss].mean() if loss.any() else 0, sh[~loss].mean()))
    print("(4) same two-regime fit: P5 unsafe datasets", sum(r["P5"]["risk_causal"] > cfg[2] + 1e-9 for r in R), "; mean premium (fitted) RB-DP vs P5 on those %.3f; on the rest %.4f" % (
        np.mean([r["P7"]["cost"] - r["P5"]["cost"] for r in R if r["P5"]["risk_causal"] > cfg[2] + 1e-9]), np.mean([r["P7"]["cost"] - r["P5"]["cost"] for r in R if r["P5"]["risk_causal"] <= cfg[2] + 1e-9])))
