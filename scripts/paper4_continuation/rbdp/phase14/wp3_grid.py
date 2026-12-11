"""WP3: belief-grid convergence of RB-DP at the Stage 4 cells with B = 6. G in {201, 401, 801}; 16 datasets at T = 128, 8 at T = 64,
alpha in {0.05, 0.1}. Per cell: extracted policy's exact cost U and adaptive risk, the DP value L (a lower bound on the optimum: the
lattice-exact programme with linear interpolation of a value concave in belief), held-out cost / promotions, fraction of windows on
which the executed policy differs from G = 201 (same seeds), run time and peak memory.   run [--workers=3] -> results/phase14/wp3_grid.jsonl
"""
import multiprocessing as mp
import resource

from p14lib import *  # noqa: F401,F403
from wp2_thresholds import pick_datasets

OUT = RES / "wp3_grid.jsonl"
GRIDS = (201, 401, 801)


def one(task):
    rec, (T, B, alpha), G = task
    sp = rec["solver_params"]
    ch = Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B, CQ, KSW)
    sol = solve(ch, alpha, "causal", n_beta=G)
    ex = Exec(ch)
    runs = [ex.run(sol, sol["lo"], [int(v) for v in xs], np.random.default_rng(SEED + w)) for w, xs in enumerate(windows(rec["id"], T))]
    return dict(id=rec["id"], T=T, B=B, alpha=alpha, G=G, n_grid=sol["s"].G, C0=ch.C0(), L=sol["L"], U=sol["cost"], risk_causal=sol["risk_causal"],
                cost=[r[0] for r in runs], promoted=[bool(r[1]) for r in runs], labels=[int(r[2]) for r in runs], secs=sol["secs"],
                peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20)


if __name__ == "__main__":
    nw = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 3))
    by = {r["id"]: r for r in datasets()}
    done = {(r["id"], r["T"], r["B"], r["alpha"], r["G"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    todo = [(by[i], c, G) for c in CONFIGS for i in (pick_datasets(10, 6) if c[0] == 128 else pick_datasets(5, 3)) for G in GRIDS]
    todo = [t for t in todo if (t[0]["id"],) + t[1] + (t[2],) not in done]
    print(len(todo), "tasks", flush=True)
    with mp.Pool(nw, maxtasksperchild=1) as pool, open(OUT, "a") as fh:
        for i, r in enumerate(pool.imap_unordered(one, todo), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(i, r["id"], r["T"], r["alpha"], r["G"], "U-L %.2e" % (r["U"] - r["L"]), "%.0fs" % r["secs"], flush=True)
