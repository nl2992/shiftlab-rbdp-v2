"""WP3 summary. Reads stageA.jsonl, stageB.jsonl and the stored Phase 13 rows (read only; nothing in Stage 4 is rerun).

(1) RB-DP under each rule: fitted-model VOI retained, held-out realised cost and paired difference to unrestricted RB-DP,
    held-out saving retained, evidence-free promotions, exact adaptive risk.
(2) Head to head (never for U: the unrestricted Stage 4 comparison is read from results/phase13/, not recomputed): RB-DP under rule R against each comparator under the same rule (fit-selected per dataset).
    E1: HZ from stage B, CR / WSR / SMT from the stored rows (their statistics are -infinity before any label).
Paired differences use the dataset-clustered bootstrap of phase13/summarize.boot (2000 resamples, same seed).
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "phase13"))
from paper_numbers import GROUPS, pick  # noqa: E402
from summarize import boot  # noqa: E402

DOC = HERE.parents[3] / "docs/paper4_continuation/rbdp/results"
RES = DOC / "evidence_ablation"
RULES = ["U", "E1", "W1", "M2", "LW", "G"]
CFG = [(32, 4, 0.1), (64, 6, 0.1), (64, 6, 0.05), (128, 6, 0.1), (128, 6, 0.05), (128, 8, 0.1), (128, 8, 0.05)]
key = lambda r: (r["T"], r["B"], r["alpha"])  # noqa: E731


def load(p):
    return [json.loads(l) for l in open(p)] if p.exists() else []


stored = defaultdict(dict)
for r in load(DOC / "phase13/stage4.jsonl"):
    if r["status"] == "replayed":
        stored[key(r)][r["id"]] = r
for r in load(DOC / "phase13/replay.jsonl"):
    if r["status"] == "replayed":
        stored[(32, 4, 0.1)][r["id"]] = r
A, B = defaultdict(dict), defaultdict(dict)
for r in load(RES / "stageA.jsonl"):
    if r["status"] == "replayed":
        A[key(r)][r["id"]] = r
for r in load(RES / "stageB.jsonl"):
    if r["status"] == "replayed":  # rows may hold HZ only (part H), the other methods (T) or all
        d = B[(*key(r), r["rule"])].setdefault(r["id"], {"exact": {}, "cost": {}})
        d["exact"].update(r["exact"])
        d["cost"].update(r["cost"])
OTHER = {"CR-EB", "CR-EB2", "CR-E", "WSR-aG", "WSR-PE", "SMT"}
have = lambda d: {n.split("/")[0] for n in d["exact"]}  # noqa: E731
fmt = lambda d: "n/a" if d is None else f"{d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}]"  # noqa: E731


def paired(x, y):
    """mean of x - y over windows, dataset-clustered interval."""
    d = [np.array(a) - np.array(b) for a, b in zip(x, y)]
    ci = boot(d)
    return float(np.concatenate(d).mean()), float(ci[0]), float(ci[1])


L, J = ["# WP3: evidence-constrained RB-DP, held-out ablation", ""], {}
for cfg in CFG:
    a = A.get(cfg, {})
    if not a:
        continue
    ids = sorted(a)
    nw = sum(a[i]["n_windows"] for i in ids)
    chk = [abs(np.array(a[i]["cost"]["RBDP-U"]) - np.array(stored[cfg][i]["cost"]["P7"])).max() for i in ids if i in stored[cfg]]
    chkx = [abs(a[i]["exact"]["RBDP-U"]["cost"] - stored[cfg][i]["exact"]["P7"]["cost"]) for i in ids if i in stored[cfg]]
    never = np.concatenate([np.array(stored[cfg][i]["cost"]["never"]) if i in stored[cfg] else np.full(a[i]["n_windows"], np.nan) for i in ids])
    L += [f"## T = {cfg[0]}, B = {cfg[1]}, alpha = {cfg[2]}", "",
          f"datasets {len(ids)}, windows {nw}; RBDP-U against the stored unrestricted row: max exact-cost difference {max(chkx):.1e}, "
          f"max realised difference {max(chk):.1e} ({len(chk)} datasets)", "",
          "| rule | fitted VOI retained (pooled) | median per dataset | datasets >= 75% | held-out cost | rule - U [95% CI] | held-out saving retained | "
          "promotions: no label / latest label a loss / all | max risk/alpha | max U - L |", "|---|---|---|---|---|---|---|---|---|---|"]
    jc = J[str(cfg)] = {"n": len(ids), "windows": nw, "rules": {}, "h2h": {}}
    voiU = np.array([a[i]["C0"] - a[i]["exact"]["RBDP-U"]["cost"] for i in ids])
    cU = [a[i]["cost"]["RBDP-U"] for i in ids]
    fin = ~np.isnan(never)
    for ru in RULES:
        nm = f"RBDP-{ru}"
        v = np.array([a[i]["C0"] - a[i]["exact"][nm]["cost"] for i in ids])
        pos = voiU > 1e-6
        share = v[pos] / voiU[pos]
        c = [a[i]["cost"][nm] for i in ids]
        allc, allu = np.concatenate([np.array(x) for x in c]), np.concatenate([np.array(x) for x in cU])
        d = paired(c, cU) if ru != "U" else (0.0, 0.0, 0.0)
        sv = float((never[fin] - allc[fin]).sum() / (never[fin] - allu[fin]).sum())
        pr = [sum(a[i]["info"][nm][k] for i in ids) for k in ("free", "after_loss", "promoted")]
        rk = max(a[i]["exact"][nm]["risk_causal"] for i in ids) / cfg[2]
        br = max(a[i]["exact"][nm]["cost"] - a[i]["exact"][nm]["L"] for i in ids)
        jc["rules"][ru] = dict(voi_pooled=float(v.sum() / voiU.sum()), voi_median=float(np.median(share)), n_voi=int(pos.sum()),
                               ge75=int((share >= 0.75).sum()), cost=float(allc.mean()), diff=d, saving=sv, promos=pr, risk=rk, bracket=br)
        L.append(f"| {ru} | {v.sum() / voiU.sum():.4f} | {np.median(share):.4f} | {(share >= 0.75).sum()} / {pos.sum()} | {allc.mean():.4f} | "
                 f"{fmt(d)} | {sv:.4f} | {pr[0]} / {pr[1]} / {pr[2]} | {rk:.6f} | {br:.1e} |")
    L += ["", "Head to head (RB-DP under the rule minus comparator under the same rule; negative favours RB-DP):", "",
          "| rule | datasets with HZ / with CR, WSR, SMT | HZ | CR | WSR | SMT | best fit-selected | mSPRT | P5r |", "|---|---|---|---|---|---|---|---|---|"]
    for ru in RULES[1:]:  # no U row: Stage 4 / Phase 13 are finished (author rule); their results are in results/phase13/
        b = B.get((*cfg, ru), {})
        st = stored[cfg]
        if ru == "E1":
            use = [i for i in ids if i in st and i in b]
        else:
            use = [i for i in ids if i in b]
        cells = {}
        mine = {i: a[i]["cost"][f"RBDP-{ru}"] for i in ids}
        base, counts = use, {}
        for g, grp in GROUPS.items():  # a dataset enters a column only if every method that column selects from was run
            need = {"HZ"} if g == "HZ" or ru == "E1" else OTHER | {"HZ"} if g == "ALL" else OTHER
            use = [i for i in base if need <= have(b[i])]
            counts[g] = len(use)
            if not use:
                cells[g] = None
                continue
            ys = []
            for i in use:
                if ru == "E1":
                    ex = {k: v for k, v in st[i]["exact"].items() if not k.startswith("HZ/")} | b[i]["exact"]
                    co = {k: v for k, v in st[i]["cost"].items() if not k.startswith("HZ/")} | b[i]["cost"]
                else:
                    ex, co = b[i]["exact"], b[i]["cost"]
                ys.append(co[pick(ex, grp, cfg[2])])
            cells[g] = paired([mine[i] for i in use], ys)
        cells["mSPRT"] = paired([mine[i] for i in ids], [a[i]["cost"][f"P8c-{ru}"] for i in ids])
        cells["P5r"] = paired([mine[i] for i in ids], [a[i]["cost"][f"P5r-{ru}"] for i in ids]) if ru in ("E1", "LW") else None
        jc["h2h"][ru] = dict(n=counts, **cells)
        L.append(f"| {ru} | {counts['HZ']} / {counts['CR']} | " + " | ".join(fmt(cells[k]) for k in ("HZ", "CR", "WSR", "SMT", "ALL", "mSPRT", "P5r")) + " |")
    L.append("")
(RES / "SUMMARY.md").write_text("\n".join(L) + "\n")
json.dump(J, open(RES / "summary.json", "w"), indent=1)
print("\n".join(L))
