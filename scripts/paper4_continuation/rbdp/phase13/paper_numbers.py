"""Per-method numbers for the paper: each published method represented by its fit-selected variant (lowest exact
fitted-model cost among its safe variants, per setting / dataset), as the 'best comparator' is selected overall."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_phase13 import PANEL, REPLAY, RES  # noqa: E402
from summarize import boot  # noqa: E402

TIE, TOL = 1e-9, 1e-12
GROUPS = {"HZ": ("HZ",), "CR": ("CR-EB", "CR-EB2", "CR-E"), "WSR": ("WSR-aG", "WSR-PE"), "SMT": ("SMT",), "ALL": None}


def pick(ex, grp, alpha):
    c = {k: v["cost"] for k, v in ex.items() if "/" in k and v["risk_causal"] <= alpha + TOL and (grp is None or k.split("/")[0] in grp)}
    return min(c, key=c.get)


if __name__ == "__main__":
    P = [json.loads(line) for line in open(PANEL)]
    rp = [r for r in map(json.loads, open(REPLAY)) if r["status"] == "replayed"]
    out = {}
    for g, grp in GROUPS.items():
        d, sh = [], []
        for r in P:
            c = r["variants"][pick(r["variants"], grp, r["alpha"])]["cost"]
            d.append(c - r["p7_cost"])
            if r["C0"] - r["p7_cost"] > 1e-9:
                sh.append((r["C0"] - c) / (r["C0"] - r["p7_cost"]))
        d = np.array(d)
        vals, diffs, w, t, l = [], [], 0, 0, 0
        for r in rp:
            nm = pick(r["exact"], grp, 0.1)
            v, p7 = np.array(r["cost"][nm]), np.array(r["cost"]["P7"])
            vals.append(v)
            diffs.append(p7 - v)
            dd = p7.mean() - v.mean()
            w += dd < -TIE; t += abs(dd) <= TIE; l += dd > TIE
        allv, alld = np.concatenate(vals), np.concatenate(diffs)
        out[g] = dict(panel_cheaper=int((d > TIE).sum()), panel_tie=int((np.abs(d) <= TIE).sum()), panel_dearer=int((d < -TIE).sum()),
                      voi_median=float(np.median(sh)), voi_min=float(np.min(sh)), replay_mean=float(allv.mean()),
                      replay_diff=float(alld.mean()), replay_ci=list(map(float, boot(diffs))), wtl=[int(w), int(t), int(l)])
        print(g, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in out[g].items()})
    p7m = float(np.concatenate([np.array(r["cost"]["P7"]) for r in rp]).mean())
    out["P7_replay_mean"] = p7m
    print("P7 replay mean", round(p7m, 4))
    json.dump(out, open(RES / "paper_numbers.json", "w"), indent=1)
