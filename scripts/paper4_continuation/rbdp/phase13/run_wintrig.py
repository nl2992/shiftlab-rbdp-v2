"""Exact gap between RB-DP and the best win-triggered gate (wintrig.py), symmetric anti-persistent chains.

e = 1/10, alpha = 1/10, c = k = 0, prior 1/2, T in {16, 32}, B = 1..6, eta in {2/3, 3/4, 9/10}. Resume-safe: appends one
line per cell to results/phase13/wintrig_gap.jsonl and rewrites results/phase13/wintrig_gap.json (share of RB-DP's VOI
lost, by eta and B, at T = 32) after each cell.
Usage: uv run --no-sync python scripts/paper4_continuation/rbdp/phase13/run_wintrig.py
"""
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.setrecursionlimit(200000)
from wintrig import KModel, gap  # noqa: E402

RES = HERE.parents[3] / "docs/paper4_continuation/rbdp/results/phase13"
OUT, SUM = RES / "wintrig_gap.jsonl", RES / "wintrig_gap.json"
ETAS = {"2/3": 2 / 3, "3/4": 3 / 4, "9/10": 9 / 10}


def summarise():
    rows = [json.loads(line) for line in open(OUT)]
    out = {"share_lost": {}, "gap": {}, "T": 32}
    for r in rows:
        if r["T"] == 32:
            out["share_lost"].setdefault(r["eta"], {})[str(r["B"])] = r["share_lost"]
            out["gap"].setdefault(r["eta"], {})[str(r["B"])] = r["gap"]
    json.dump(out, open(SUM, "w"), indent=1)


if __name__ == "__main__":
    done = {(r["eta"], r["T"], r["B"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    for B in range(1, 7):
        for T in (16, 32):
            for name, eta in ETAS.items():
                if (name, T, B) in done:
                    continue
                t0 = time.time()
                m = KModel(T=T, B=B, P=[[1 - eta, eta], [eta, 1 - eta]], e=[0.1, 0.9], prior=[0.5, 0.5], alpha=F(1, 10))
                g = gap(m)
                g.update(eta=name, T=T, B=B, e="1/10", alpha="1/10", secs=time.time() - t0)
                with open(OUT, "a") as fh:
                    fh.write(json.dumps(g) + "\n")
                summarise()
                print(name, T, B, "share lost %.4f" % g["share_lost"], "%.0fs" % g["secs"], flush=True)
