"""Coarse symmetric zero-cost sweep (WP2, protocol.md). Resume-safe; results/sweep.jsonl. Usage: parameter_sweep.py [--workers=4]"""
import json, multiprocessing as mp
from common import *  # noqa: F403
RS = (0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 0.95)
GS = (0.1, 0.25, 0.5, 0.75, 0.9)
AL = (0.01, 0.025, 0.05, 0.1)
cells = []
for B in (1, 2, 4, 6):                                       # stage 1: T = 32, all r, g at two alphas
    for r in RS:
        for g in GS:
            for a in (0.025, 0.1):
                cells.append((32, B, r, g, a))
for B in (2, 4):                                             # alpha sensitivity
    for r in RS:
        for a in (0.01, 0.05):
            cells.append((32, B, r, 0.5, a))
for B in (2, 4, 8):                                          # horizon
    for T in (16, 64, 128):
        for r in (0.05, 0.2, 0.4, 0.6, 0.8):
            cells.append((T, B, r, 0.5, 0.1))
for r in (0.05, 0.2, 0.4, 0.6, 0.8):
    cells.append((256, 4, r, 0.5, 0.1))
for B in (8, 12, 16):                                        # large budgets
    for r in (0.05, 0.1, 0.2, 0.4, 0.6, 0.8):
        cells.append((64, B, r, 0.5, 0.1))
cells = sorted(set(c for c in cells if c[1] <= c[0]), key=lambda c: (c[1], c[0]))
OUT = RES / "sweep.jsonl"
def one(c):
    T, B, r, g, a = c
    rules = [f"BAR{m}" for m in (1, 2, 3, 4) if m <= B] + [f"S{m}" for m in (1, 2, 3, 4) if m <= B]
    if B >= 12:
        rules = ["BAR1", "S1", "S2", "S3", "S4"]
    if B == 16:
        rules = ["BAR1", "S1", "S3"]
    return run(dict(T=T, B=B, r=r, g=g, alpha=a), rules, n_beta=101 if B >= 12 else 201)
if __name__ == "__main__":
    w = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 4))
    RES.mkdir(exist_ok=True)
    done = {(o["T"], o["B"], o["r"], o["g"], o["alpha"]) for o in map(json.loads, open(OUT))} if OUT.exists() else set()
    todo = [c for c in cells if c not in done]
    print(len(todo), "of", len(cells), flush=True)
    with mp.Pool(w, maxtasksperchild=4) as pool, open(OUT, "a") as fh:
        for i, o in enumerate(pool.imap(one, todo)):
            fh.write(json.dumps(o) + "\n"); fh.flush()
            print(i, o["T"], o["B"], o["r"], o["g"], o["alpha"], "%.0fs" % o["secs"], flush=True)
