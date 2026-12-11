"""Summaries of WP1-WP3 -> results/phase14/summary.{md,json}. Differences are RB-DP minus the other policy (negative: RB-DP cheaper)."""
from collections import Counter, defaultdict

from p14lib import *  # noqa: F401,F403

L, J = ["# Phase 14: P5r at Stage 4 (B = 6), threshold-search check, belief-grid convergence", ""], {}
rd = lambda n: [json.loads(x) for x in open(RES / n)] if (RES / n).exists() else []  # noqa: E731


def boot(v, n=2000, seed=SEED):
    """Dataset-clustered bootstrap: (CI of the window-pooled mean, CI of the equal-weighted dataset mean)."""
    rng = np.random.default_rng(seed)
    s, m = np.array([x.sum() for x in v]), np.array([len(x) for x in v])
    idx = rng.integers(0, len(v), (n, len(v)))
    return np.percentile(s[idx].sum(1) / m[idx].sum(1), [2.5, 97.5]), np.percentile((s / m)[idx].mean(1), [2.5, 97.5])


def wp1(G):
    rows = rd(f"wp1_p5r_G{G}.jsonl")
    L.extend([f"## WP1. RB-DP against P5r on held-out windows, belief grid G = {G}", "",
              "P5r_lex (primary): mixing / continuous deflation of the lowest-adaptive-risk policy among the cost-optimal IID policies. "
              "P5r_8, 16, 32, inf: Farey order 8, 16, 32 and continuous deflation of the IID policy the sparse solver happens to execute.", ""])
    for cfg in CONFIGS:
        rp = sorted((r for r in rows if (r["T"], r["B"], r["alpha"]) == cfg and r["status"] == "replayed"), key=lambda r: r["id"])
        if not rp:
            continue
        T, B, al = cfg
        cat = lambda nm, k: np.concatenate([np.array(r["res"][nm][k], float) for r in rp])  # noqa: E731
        j = J.setdefault(f"wp1_G{G}", {}).setdefault(str(cfg), {})
        j.update(datasets=len(rp), windows=sum(r["n_windows"] for r in rp), stage4_match=sum(bool(r["stage4_match"]) for r in rp),
                 stage4_ref=sum(r["stage4_match"] is not None for r in rp), monotone=all(r["monotone"] for r in rp),
                 p5_unsafe=sum(r["P5"]["risk_causal"] > al + 1e-9 for r in rp), p5_max_risk=max(r["P5"]["risk_causal"] for r in rp) / al)
        L.extend([f"### T = {T}, B = {B}, alpha = {al}: {j['datasets']} datasets, {j['windows']} windows", "",
                  f"RB-DP window costs identical to Stage 4 (G = 201) on {j['stage4_match']}/{j['stage4_ref']} datasets. Unrepaired P5 breaks the adaptive budget on "
                  f"{j['p5_unsafe']} (max {j['p5_max_risk']:.2f} alpha).", "",
                  "| policy | mean cost | RB-DP - policy, window-pooled [95% CI] | equal-weighted datasets [95% CI] | RB-DP lower / tie / higher | "
                  "fitted cost: mean (max) RB-DP - policy | max risk/alpha | promoted | labels |", "|---|---|---|---|---|---|---|---|---|"])
        for nm in ("P7", "P5r_lex", "P5r_8", "P5r_16", "P5r_32", "P5r_inf", "P5", "never"):
            d = [np.array(r["res"]["P7"]["cost"]) - np.array(r["res"][nm]["cost"]) for r in rp]
            ci, ce = boot(d)
            dm = np.array([x.mean() for x in d])
            ex = lambda r: r["P7"] if nm == "P7" else dict(cost=r["C0"], risk_causal=0.0) if nm == "never" else r["P5"] if nm == "P5" else r["plans"][nm[4:]]  # noqa: E731,B023
            fd = np.array([r["P7"]["cost"] - ex(r)["cost"] for r in rp])
            q = dict(mean=float(cat(nm, "cost").mean()), diff=float(np.concatenate(d).mean()), ci=list(map(float, ci)), eq=float(dm.mean()),
                     eq_ci=list(map(float, ce)), wtl=[int((dm < -1e-9).sum()), int((abs(dm) <= 1e-9).sum()), int((dm > 1e-9).sum())],
                     fitted_mean=float(fd.mean()), fitted_max=float(fd.max()), max_risk=max(ex(r)["risk_causal"] for r in rp) / al,
                     promoted=float(cat(nm, "promoted").mean()), labels=float(cat(nm, "labels").mean()))
            if nm.startswith("P5r"):
                q["repair"] = dict(Counter("none needed" if r["P5"]["risk_causal"] <= al + TOL else r["plans"][nm[4:]]["choice"] for r in rp))
                base = [r["plans"]["8"]["cost"] - r["plans"][nm[4:]]["cost"] for r in rp]
                q["gain_over_order8_max"], q["gain_over_order8_n"] = float(max(base)), int(sum(b > 1e-9 for b in base))
                q["deflated_gain_over_order8_max"] = float(max(r["plans"]["8"]["cost_deflated"] - r["plans"][nm[4:]]["cost_deflated"] for r in rp))
                q["alpha_prime_moved"] = int(sum(abs(r["plans"]["8"]["alpha_prime"] - r["plans"][nm[4:]]["alpha_prime"]) > 1e-12 for r in rp))
            j[nm] = q
            L.append(f"| {nm} | {q['mean']:.4f} | {q['diff']:+.4f} [{ci[0]:+.4f}, {ci[1]:+.4f}] | {q['eq']:+.4f} [{ce[0]:+.4f}, {ce[1]:+.4f}] | "
                     f"{'/'.join(map(str, q['wtl']))} | {q['fitted_mean']:+.2e} ({q['fitted_max']:+.1e}) | {q['max_risk']:.4f} | {q['promoted']:.3f} | {q['labels']:.3f} |")
        L.extend(["", "P5r repairs: " + "; ".join(f"{o}: {j[o]['repair']}, alpha' differs from order 8 on {j[o]['alpha_prime_moved']}, fitted cost below order 8 on "
                  f"{j[o]['gain_over_order8_n']} (max gain {j[o]['gain_over_order8_max']:.1e}; deflated branch alone {j[o]['deflated_gain_over_order8_max']:.1e})"
                  for o in ("P5r_lex", "P5r_8", "P5r_16", "P5r_32", "P5r_inf")), ""])


def wp2():
    rows = rd("wp2_thresholds.jsonl")
    if not rows:
        return
    L.extend(["## WP2. Threshold search of the cost-optimal comparators (fitted-model cost, exact risk)", "",
              "gain = coarse-to-fine cost - stronger search cost; VOI share = gain / (C0 - coarse-to-fine cost).", "",
              "| T, B, alpha | method | cells | levels | c2f evaluations (mean) | cells where exhaustive is better (>1e-9) | max gain | max gain / VOI | "
              "max gain with HZ extra levels | max gain with two-level randomisation |", "|---|---|---|---|---|---|---|---|---|---|"])
    by = defaultdict(list)
    for r in rows:
        by[(r["T"], r["B"], r["alpha"], r["method"])].append(r)
    J["wp2"] = {}
    for k in sorted(by):
        g = np.array([r["cost_c2f"] - r["cost_exhaustive"] for r in by[k]])
        v = np.array([r["C0"] - r["cost_c2f"] for r in by[k]])
        e = [r["cost_c2f"] - min(r["cost_extra"], r["cost_exhaustive"]) for r in by[k] if "cost_extra" in r]
        h = [r["cost_c2f"] - min(r.get("cost_hull_extra", 9e9), r["cost_hull"]) for r in by[k]]
        J["wp2"][str(k)] = dict(n=len(g), better=int((g > 1e-9).sum()), max_gain=float(g.max()), max_share=float((g / np.maximum(v, 1e-9)).max()),
                                max_extra=float(max(e)) if e else None, max_hull=float(max(h)))
        L.append(f"| {k[0]}, {k[1]}, {k[2]} | {k[3]} | {len(g)} | {min(r['n_levels'] for r in by[k])}-{max(r['n_levels'] for r in by[k])} | "
                 f"{np.mean([r['n_c2f'] for r in by[k]]):.1f} | {(g > 1e-9).sum()} | {g.max():.2e} | {J['wp2'][str(k)]['max_share']:.2e} | "
                 f"{('%.2e' % max(e)) if e else '-'} | {max(h):.2e} |")
    hz = [r for r in rows if r["method"] == "HZ"]
    L.extend(["", "HZ candidate coverage (20,000 random schedules per cell): share of reachable levels that are not candidates "
              f"{min(r['hz_not_candidate'] for r in hz):.3f}-{max(r['hz_not_candidate'] for r in hz):.3f}; share inside the candidate range "
              f"{min(r['hz_in_range'] for r in hz):.3f}-{max(r['hz_in_range'] for r in hz):.3f}; largest distance to a candidate {max(r['hz_max_gap'] for r in hz):.3f}", ""])


def wp3():
    rows = rd("wp3_grid.jsonl")
    if not rows:
        return
    by = {(r["id"], r["T"], r["alpha"], r["G"]): r for r in rows}
    L.extend(["## WP3. Belief-grid convergence of RB-DP", "", "U = exact cost of the extracted policy, L = lattice-exact DP value (lower bound). rel = (U - L) / (C0 - U).", "",
              "| T, B, alpha | G | cells | max U - L | median U - L | max rel | max U_201 - U_G | max |risk - alpha| excess | promoted | windows executed differently from G = 201 | "
              "held-out mean cost | median s (max) | max MB |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"])
    J["wp3"] = {}
    for T, B, al in CONFIGS:
        for G in (201, 401, 801):
            R = [r for k, r in by.items() if (k[1], k[2], k[3]) == (T, al, G) and (k[0], T, al, 201) in by]
            if not R:
                continue
            ref = [by[(r["id"], T, al, 201)] for r in R]
            gap = np.array([r["U"] - r["L"] for r in R])
            rel = gap / np.array([r["C0"] - r["U"] for r in R])
            du = np.array([b["U"] - r["U"] for r, b in zip(R, ref)])
            nd = sum(int(((abs(np.array(r["cost"]) - np.array(b["cost"])) > 1e-9) | (np.array(r["promoted"]) != np.array(b["promoted"])) |
                          (np.array(r["labels"]) != np.array(b["labels"]))).sum()) for r, b in zip(R, ref))
            nw = sum(len(r["cost"]) for r in R)
            c = np.concatenate([r["cost"] for r in R])
            q = J["wp3"][f"{T},{al},{G}"] = dict(n=len(R), gap_max=float(gap.max()), gap_med=float(np.median(gap)), rel_max=float(rel.max()), du_max=float(du.max()),
                                                 du_min=float(du.min()), risk_excess=float(max(r["risk_causal"] - al for r in R)), changed=nd, windows=nw,
                                                 cost=float(c.mean()), secs=float(np.median([r["secs"] for r in R])), mb=float(max(r["peak_rss_mb"] for r in R)))
            L.append(f"| {T}, {B}, {al} | {G} | {len(R)} | {q['gap_max']:.2e} | {q['gap_med']:.2e} | {q['rel_max']:.2e} | {q['du_max']:+.2e} (min {q['du_min']:+.1e}) | "
                     f"{q['risk_excess']:.1e} | {np.concatenate([r['promoted'] for r in R]).mean():.4f} | {nd}/{nw} | {q['cost']:.4f} | "
                     f"{q['secs']:.1f} ({max(r['secs'] for r in R):.1f}) | {q['mb']:.0f} |")
    L.append("")


def grid_shift():
    a, b = ({(r["id"], r["T"], r["B"], r["alpha"]): r for r in rd(f"wp1_p5r_G{g}.jsonl") if r["status"] == "replayed"} for g in (201, 401))
    L.extend(["## WP3 on all cells: G = 401 minus G = 201 (held-out cost; clustered bootstrap), positive = dearer at G = 401", "",
              "| T, B, alpha | datasets | RB-DP [95% CI] | P5r_lex [95% CI] | RB-DP windows changed | largest dataset share of the RB-DP shift | fitted U_201 - U_401 max | U - L max at G = 201, 401 |", "|---|---|---|---|---|---|---|---|"])
    J["grid_shift"] = {}
    for cfg in CONFIGS:
        K = sorted(k for k in a if k[1:] == cfg and k in b)
        if not K:
            continue
        d7 = [np.array(b[k]["res"]["P7"]["cost"]) - np.array(a[k]["res"]["P7"]["cost"]) for k in K]
        dl = [np.array(b[k]["res"]["P5r_lex"]["cost"]) - np.array(a[k]["res"]["P5r_lex"]["cost"]) for k in K]
        c7, cl = boot(d7)[0], boot(dl)[0]
        sums = np.array([x.sum() for x in d7])
        n = sum(len(x) for x in d7)
        i = int(np.argmax(abs(sums)))
        q = J["grid_shift"][str(cfg)] = dict(n=len(K), p7=float(sums.sum() / n), p7_ci=list(map(float, c7)), lex=float(sum(x.sum() for x in dl) / n), lex_ci=list(map(float, cl)),
             changed=int(sum((abs(x) > 1e-9).sum() for x in d7)), windows=n, top=K[i][0], top_shift=float(sums[i] / n),
             du=float(max(a[k]["P7"]["cost"] - b[k]["P7"]["cost"] for k in K)), gap=[float(max(z[k]["P7"]["cost"] - z[k]["P7"]["L"] for k in K)) for z in (a, b)])
        L.append(f"| {cfg[0]}, {cfg[1]}, {cfg[2]} | {q['n']} | {q['p7']:+.4f} [{c7[0]:+.4f}, {c7[1]:+.4f}] | {q['lex']:+.4f} [{cl[0]:+.4f}, {cl[1]:+.4f}] | "
                 f"{q['changed']}/{n} | {q['top']} {q['top_shift']:+.4f} | {q['du']:.2e} | {q['gap'][0]:.2e}, {q['gap'][1]:.2e} |")
    L.append("")


wp1(201), wp1(401), wp2(), wp3(), grid_shift()
(RES / "summary.md").write_text("\n".join(L) + "\n")
json.dump(J, open(RES / "summary.json", "w"), indent=1)
print("\n".join(L))
