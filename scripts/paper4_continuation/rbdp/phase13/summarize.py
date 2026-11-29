"""Phase 13 summary: panel (exact, in-model) and held-out replay. Writes results/phase13/summary.md and summary.json.

Ties are |difference| <= 1e-9 (absolute), as in earlier phases. 'BEST' = per setting / dataset, the comparator variant
with the lowest exact fitted-model cost among the safe ones (risk <= alpha + 1e-12): selection uses fit information only.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from run_phase13 import PANEL, REPLAY, RES, SEED  # noqa: E402

TIE, TOL = 1e-9, 1e-12
rng = np.random.default_rng(SEED)


def fmt(x, d=4):
    return "-" if x is None else f"{x:.{d}f}"


def boot(vals_by_cluster, n=2000):
    """Dataset-clustered bootstrap of the mean over all windows."""
    k = len(vals_by_cluster)
    out = []
    for _ in range(n):
        idx = rng.integers(0, k, k)
        v = np.concatenate([vals_by_cluster[i] for i in idx])
        out.append(v.mean())
    return np.percentile(out, [2.5, 97.5])


def boot_windows(v, n=2000):
    idx = rng.integers(0, len(v), (n, len(v)))
    return np.percentile(v[idx].mean(axis=1), [2.5, 97.5])


def panel_section(P, L, J):
    names = sorted(P[0]["variants"])
    L += ["## Panel: 528 settings (44 chains x T {16, 32} x B {2, 3, 4} x alpha {0.05, 0.1}), exact in-model", ""]
    L += ["### Safety (exact worst-case adaptive risk / alpha)", "",
          "| variant | unsafe settings | max risk/alpha | max IID risk/alpha |", "|---|---|---|---|"]
    J["safety"] = {}
    for nm in names:
        rc = np.array([r["variants"][nm]["risk_causal"] / r["alpha"] for r in P])
        ri = np.array([r["variants"][nm]["risk_iid"] / r["alpha"] for r in P])
        bad = int(sum(r["variants"][nm]["risk_causal"] > r["alpha"] + TOL for r in P))
        J["safety"][nm] = dict(unsafe=bad, max_ratio=float(rc.max()))
        L.append(f"| {nm} | {bad} | {rc.max():.4f} | {ri.max():.4f} |")
    L += ["", "### Cost against RB-DP (calibrated, safe variants)", "",
          "Delta = variant cost - RB-DP cost. VOI share = (C0 - cost) / (C0 - RB-DP cost) over settings with RB-DP VOI > 1e-9.", "",
          "| variant | RB-DP cheaper | tie | variant cheaper | max Delta | min Delta | median VOI share | q25 | min |",
          "|---|---|---|---|---|---|---|---|---|"]
    J["cost"] = {}
    for nm in [n for n in names if n.endswith("/cal")] + ["BEST"]:
        d, sh = [], []
        for r in P:
            if nm == "BEST":
                safe = [v["cost"] for v in r["variants"].values() if v["risk_causal"] <= r["alpha"] + TOL]
                c = min(safe)
            else:
                c = r["variants"][nm]["cost"]
            d.append(c - r["p7_cost"])
            if r["C0"] - r["p7_cost"] > 1e-9:
                sh.append((r["C0"] - c) / (r["C0"] - r["p7_cost"]))
        d, sh = np.array(d), np.array(sh)
        rec = dict(p7_cheaper=int((d > TIE).sum()), tie=int((np.abs(d) <= TIE).sum()), variant_cheaper=int((d < -TIE).sum()),
                   max_delta=float(d.max()), min_delta=float(d.min()), voi_median=float(np.median(sh)),
                   voi_q25=float(np.percentile(sh, 25)), voi_min=float(sh.min()))
        J["cost"][nm] = rec
        L.append(f"| {nm} | {rec['p7_cheaper']} | {rec['tie']} | {rec['variant_cheaper']} | {rec['max_delta']:.4f} | "
                 f"{rec['min_delta']:.2e} | {rec['voi_median']:.4f} | {rec['voi_q25']:.4f} | {rec['voi_min']:.4f} |")
    L.append("")
    # by T, B
    L += ["### BEST safe comparator vs RB-DP by horizon and budget", "", "| T | B | settings | RB-DP cheaper | tie | BEST cheaper | median VOI share |",
          "|---|---|---|---|---|---|---|"]
    for T in (16, 32):
        for B in (2, 3, 4):
            R = [r for r in P if r["T"] == T and r["B"] == B]
            d = np.array([min(v["cost"] for v in r["variants"].values() if v["risk_causal"] <= r["alpha"] + TOL) - r["p7_cost"] for r in R])
            sh = [(r["C0"] - min(v["cost"] for v in r["variants"].values() if v["risk_causal"] <= r["alpha"] + TOL)) / (r["C0"] - r["p7_cost"])
                  for r in R if r["C0"] - r["p7_cost"] > 1e-9]
            L.append(f"| {T} | {B} | {len(R)} | {(d > TIE).sum()} | {(np.abs(d) <= TIE).sum()} | {(d < -TIE).sum()} | {np.median(sh):.4f} |")
    L.append("")
    w = np.array([r["wall_s"] for r in P])
    L += [f"Runtime per setting (all 42 comparator variants): median {np.median(w):.1f}s, max {w.max():.1f}s; "
          f"peak RSS max {max(r['peak_rss_mb'] for r in P):.0f} MB.", ""]


def replay_section(rep, L, J):
    rp = [r for r in rep if r["status"] == "replayed"]
    L += ["## Held-out replay (T = 32, B = 4, alpha = 0.1, c = 0.01, k = 0)", "",
          f"datasets: {len(rp)}; windows: {sum(r['n_windows'] for r in rp)}", ""]
    names = ["P7"] + sorted(k for k in rp[0]["cost"] if k.endswith("/cal")) + ["BEST", "never"]
    alpha = 0.1

    def series(r, nm):
        if nm == "BEST":
            ex = r["exact"]
            safe = {k: v["cost"] for k, v in ex.items() if "/" in k and v["risk_causal"] <= alpha + TOL}
            nm = min(safe, key=safe.get)
        return np.array(r["cost"][nm]), np.array(r["promoted"][nm], float), nm

    L += ["Realised cost; window-pooled mean with dataset-clustered 95% bootstrap CI; difference RB-DP - X (negative = RB-DP "
          "cheaper) with clustered CI; dataset-weighted mean; per-dataset wins/ties/losses of RB-DP (mean over windows, tie 1e-9).", "",
          "| policy | pooled mean [CI] | RB-DP - X [CI] | dataset-weighted mean | RB-DP W/T/L | promotion rate |",
          "|---|---|---|---|---|---|"]
    J["replay"] = {}
    p7 = {r["id"]: np.array(r["cost"]["P7"]) for r in rp}
    chosen = {}
    for nm in names:
        vals, diffs, dsm, prom = [], [], [], []
        w = t = l = 0
        for r in rp:
            v, pr, real = series(r, nm)
            if nm == "BEST":
                chosen[real] = chosen.get(real, 0) + 1
            vals.append(v)
            diffs.append(p7[r["id"]] - v)
            dsm.append(v.mean())
            prom.append(pr)
            dd = p7[r["id"]].mean() - v.mean()
            w += dd < -TIE
            t += abs(dd) <= TIE
            l += dd > TIE
        allv, alld = np.concatenate(vals), np.concatenate(diffs)
        ci, cd = boot(vals), boot(diffs)
        rec = dict(mean=float(allv.mean()), ci=list(map(float, ci)), diff=float(alld.mean()), diff_ci=list(map(float, cd)),
                   dataset_mean=float(np.mean(dsm)), wins=int(w), ties=int(t), losses=int(l), promo=float(np.concatenate(prom).mean()),
                   diff_ci_windows=list(map(float, boot_windows(alld))))
        J["replay"][nm] = rec
        dtxt = "-" if nm == "P7" else f"{rec['diff']:.4f} [{cd[0]:.4f}, {cd[1]:.4f}]"
        wtl = "-" if nm == "P7" else f"{w}/{t}/{l}"
        L.append(f"| {nm} | {rec['mean']:.4f} [{ci[0]:.4f}, {ci[1]:.4f}] | {dtxt} | {rec['dataset_mean']:.4f} | {wtl} | {rec['promo']:.3f} |")
    J["best_choice_counts"] = chosen
    L += ["", f"BEST (fit-selected) variant counts over datasets: {dict(sorted(chosen.items(), key=lambda kv: -kv[1]))}", ""]


if __name__ == "__main__":
    L, J = ["# Phase 13 summary: contemporary sequential-inference comparators", ""], {}
    P = [json.loads(line) for line in open(PANEL)] if PANEL.exists() else []
    if P:
        panel_section(P, L, J)
    rep = [json.loads(line) for line in open(REPLAY)] if REPLAY.exists() else []
    if rep:
        replay_section(rep, L, J)
    (RES / "summary.md").write_text("\n".join(L) + "\n")
    json.dump(J, open(RES / "summary.json", "w"), indent=1)
    print("\n".join(L))
