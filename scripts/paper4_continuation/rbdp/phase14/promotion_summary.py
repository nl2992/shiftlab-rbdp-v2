"""Summary of promotion_diag.jsonl -> results/phase14/promotion_summary.json."""
from p14lib import *  # noqa: F401,F403

rng = np.random.default_rng(SEED)
R = [r for r in map(json.loads, open(RES / "promotion_diag.jsonl")) if r["status"] == "ok"]
J = {}
for cfg in CONFIGS:
    Q = [r for r in R if (r["T"], r["B"], r["alpha"]) == cfg]
    if not Q:
        continue
    # (1) chance: probability that the mean of n windows simulated from the fit exceeds 0
    p = []
    for r in Q:
        s, n = np.array(r["sim"]["diff"]), r["n_windows"]
        p.append(float((s[rng.integers(0, len(s), (2000, n))].mean(1) > 1e-9).mean()))
    p = np.array(p)
    lost = np.array([np.mean(r["real"]["diff"]) > 1e-9 for r in Q])
    sims = (rng.random((5000, len(p))) < p).sum(1)
    # losses in units of the simulated spread
    z = np.array([(np.mean(r["real"]["diff"]) - np.mean(r["sim"]["diff"])) / (np.std(r["sim"]["diff"]) / np.sqrt(r["n_windows"]) + 1e-12) if np.std(r["sim"]["diff"]) > 1e-9 else 0.0 for r in Q])
    # (2) calibration over all promotions; datasets weighted equally in the bootstrap (clusters)
    cal = {}
    for k in ("real", "sim"):
        E = [[e for e in r[k]["ev"] if e] for r in Q]
        E = [x for x in E if x]
        sp, sr, n = np.array([sum(e["pred"] for e in x) for x in E]), np.array([sum(e["real"] for e in x) for x in E]), np.array([len(x) for x in E])
        ix = rng.integers(0, len(E), (2000, len(E)))
        cal[k] = dict(datasets=len(E), promotions=int(n.sum()), pred=float(sp.sum() / n.sum()), real=float(sr.sum() / n.sum()), gap=float((sr - sp).sum() / n.sum()),
                      gap_ci=list(np.percentile((sr - sp)[ix].sum(1) / n[ix].sum(1), [2.5, 97.5])), bad_share=float(np.mean([e["real"] < -1e-9 for x in E for e in x])))
    # by predicted saving per remaining round, real promotions
    E = [(e, r["id"]) for r in Q for e in r["real"]["ev"] if e]
    e = np.array([[x["pred"], x["real"], x["n_left"], x["t"], x["on_challenger"], x["win"], x["pos"], cfg[0] - x["t"] + 1] for x, _ in E])
    es = np.array([[x["pred"], x["real"], x["n_left"], x["t"], x["on_challenger"], x["win"], x["pos"], cfg[0] - x["t"] + 1] for r in Q for x in r["sim"]["ev"] if x])
    roll = lambda a: dict(n=len(a), n_left_0=float((a[:, 2] == 0).mean()), mean_left=float(a[:, 2].mean()), rolled_back=float((a[:, 4] < a[:, 7] - 1e-9).mean()), on_share=float((a[:, 4] / a[:, 7]).mean()), loss_share_of_bad=None)  # noqa: E731
    bad = e[e[:, 1] < -1e-9]
    good = e[e[:, 1] >= -1e-9]
    J[str(cfg)] = dict(n=len(Q), lost=int(lost.sum()), expected_lost=float(p.sum()), lost_q95=float(np.percentile(sims, 95)), p_ge=float((sims >= lost.sum()).mean()),
                       zero_lost_expected=int((p > 0.5).sum()), z_mean=float(z.mean()), z_sd=float(z.std()), z_gt2=int((z > 2).sum()), z_lt_m2=int((z < -2).sum()), calibration=cal,
                       rollback_real=roll(e), rollback_bad=roll(bad), rollback_good=roll(good), rollback_sim=roll(es), bad_total=float(bad[:, 1].sum()), good_total=float(good[:, 1].sum()))
    q = J[str(cfg)]
    print(f"\n## {cfg}: datasets {q['n']}")
    print(f"   lost to never-promote {q['lost']}; expected if the fit were right {q['expected_lost']:.1f} (95% of simulations <= {q['lost_q95']:.0f}; P(>= observed) {q['p_ge']:.3f})")
    print(f"   dataset result vs fit: z mean {q['z_mean']:+.2f} sd {q['z_sd']:.2f} (1 if the fit were right), worse than 2 sd: {q['z_gt2']}, better than 2 sd: {q['z_lt_m2']}")
    for k in ("real", "sim"):
        c = cal[k]
        print(f"   {k:4s} promotions {c['promotions']}: predicted saving {c['pred']:.2f}, realised {c['real']:.2f}, gap {c['gap']:+.2f} [{c['gap_ci'][0]:+.2f}, {c['gap_ci'][1]:+.2f}], ended worse than staying {c['bad_share']:.2f}")
    for k in ("rollback_real", "rollback_bad", "rollback_good", "rollback_sim"):
        print(f"   {k:14s}", {a: (round(b, 2) if isinstance(b, float) else b) for a, b in q[k].items() if b is not None})
json.dump(J, open(RES / "promotion_summary.json", "w"), indent=1, default=float)
