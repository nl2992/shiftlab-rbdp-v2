"""WP2: how good is the coarse-to-fine threshold search of the 'opt' comparators (phase13/run_phase13.calibrate_opt)?

For every method, the cost-optimal controller is evaluated exactly (risk and fitted-model cost) at every candidate gate level, so the
coarse-to-fine search (replayed on the same evaluations) can be compared with the exhaustive minimum. The candidate set is complete for
CR-*, WSR-* and SMT: their statistic depends only on the label string and all strings of length <= B are included. For HZ the statistic
also depends on the query times, so the candidate set (levels under the front and HMM schedules, plus the textbook level) is
extended by HZ_EXTRA quantiles of the levels reachable under random query schedules, and its coverage is measured.
Cells: datasets from `pick_datasets` x CONFIGS (Stage 4 cells with B = 6), and T = 32, B = 4 (the main replay). No held-out data is used.
  time | run [--workers=4] -> results/phase14/wp2_thresholds.jsonl
"""
import gc
import math
import subprocess
import multiprocessing as mp
import resource

import psutil

from p14lib import *  # noqa: F401,F403
import comparators as C

OUT = RES / "wp2_thresholds.jsonl"
MAIN = (32, 4, 0.1)
HZ_EXTRA = 120


def pick_datasets(n_safe, n_unsafe, cfg=(128, 6, 0.1)):
    """Evenly spaced by value of information, separately where the IID-optimal policy is and is not causal-safe (fit side only)."""
    rows = [r for r in map(json.loads, open(RES / "wp1_p5r.jsonl")) if (r["T"], r["B"], r["alpha"]) == cfg and r["status"] == "replayed"]
    voi = lambda r: r["C0"] - r["P7"]["cost"]  # noqa: E731
    out = []
    for unsafe, n in ((False, n_safe), (True, n_unsafe)):
        g = sorted((r for r in rows if (r["P5"]["risk_causal"] > r["alpha"] + 1e-9) == unsafe and voi(r) > 1e-3), key=lambda r: (voi(r), r["id"]))
        out += [g[i]["id"] for i in sorted({int(round(x)) for x in np.linspace(0, len(g) - 1, min(n, len(g)))})]
    return out


def _pressure():
    """macOS memory pressure level: 1 normal, 2 warning, 4 critical (0 elsewhere)."""
    try:
        return int(subprocess.run(["sysctl", "-n", "kern.memorystatus_vm_pressure_level"], capture_output=True, text=True).stdout or 0)
    except (OSError, ValueError):
        return 0


def hz_random_levels(ch, n, seed=SEED):
    """Reachable HZ levels under uniformly random query times and label strings."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        m = int(rng.integers(1, ch.B + 1))
        times = set(rng.choice(ch.T - 1, size=m, replace=False).tolist())
        b, u = ch.beta1(), 0.0
        for t in range(max(times) + 1):
            _, _, b0, b1, bn = ch.branches(b)
            if t in times:
                y = int(rng.integers(0, 2))
                u = C.update_state("HZ", u, y, ch.pos(b))
                b = b1 if y else b0
            else:
                b = bn
        out.append(round(u, 10))
    return np.array(out)


def c2f(val, L, n_coarse=9):
    """run_phase13.calibrate_opt's search on precomputed values; returns (best index, number evaluated)."""
    seen = {}
    ev = lambda i: seen.setdefault(i, val[i])  # noqa: E731
    for i in sorted({round(k * (L - 1) / (n_coarse - 1)) for k in range(n_coarse)}):
        ev(i)
    step = max(1, (L - 1) // (n_coarse - 1))
    best = lambda: min(seen, key=lambda i: (seen[i], i))  # noqa: E731
    while True:
        ib = best()
        for j in (ib - step, ib + step):
            if 0 <= j < L:
                ev(j)
        if best() == ib:
            if step == 1:
                break
            step = max(1, step // 2)
    return best(), len(seen)


def hull_at(points, alpha):
    """Lowest cost at risk <= alpha by randomising between two of the points (risk, cost)."""
    pts = np.array(points)
    lo = pts[pts[:, 0] <= alpha + TOL]
    hi = pts[pts[:, 0] > alpha + TOL]
    best = lo[:, 1].min()
    for r, c in hi:
        lam = (alpha - lo[:, 0]) / (r - lo[:, 0])
        best = min(best, ((1 - lam) * lo[:, 1] + lam * c).min())
    return float(best)


def one(task):
    rec, (T, B, alpha), m = task
    t0 = time.perf_counter()
    sp = rec["solver_params"]
    ch = C.Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B, CQ, KSW)
    sys.setrecursionlimit(max(100000, sys.getrecursionlimit()))
    post, C0 = C.Post(ch), ch.C0()

    cdir = RES / "wp2_cache"
    cdir.mkdir(exist_ok=True)
    cfile = cdir / f"{rec['id'].replace('/', '_')}_{T}_{B}_{alpha}_{m}.jsonl"
    cache = {r[0]: tuple(r[1:]) for r in map(json.loads, open(cfile))} if cfile.exists() else {}

    def ev(tau):
        if tau in cache:
            rc, cst = cache[tau]
            a = 1.0 if rc <= alpha + 1e-12 else alpha / rc
            return rc, cst, a * cst + (1 - a) * C0
        g = C.GridOptGate(ch, post, m, alpha, tau)
        rc = C.risks(g, ch)[1]
        cst = C.cost(g, ch, post)
        del g  # the gate sits in reference cycles of the evaluators' memo closures (2 to 3 GB for HZ): collect it now
        gc.collect()
        if psutil.virtual_memory().available < 3e9 or _pressure() >= 2:
            raise MemoryError("memory is short (under 3 GB available or pressure level 2); stopping")
        cache[tau] = (rc, cst)
        with open(cfile, "a") as cf:
            cf.write(json.dumps([tau, rc, cst]) + "\n")
        a = 1.0 if rc <= alpha + 1e-12 else alpha / rc
        return rc, cst, a * cst + (1 - a) * C0

    taus = C.opt_levels(ch, m, alpha)
    pts = [ev(t) for t in taus]
    val = [p[2] for p in pts]
    i_c, n_c = c2f(val, len(taus))
    i_x = min(range(len(taus)), key=lambda i: (val[i], i))
    out = dict(id=rec["id"], T=T, B=B, alpha=alpha, method=m, n_levels=len(taus), n_c2f=n_c, cost_c2f=val[i_c], tau_c2f=taus[i_c],
               cost_exhaustive=val[i_x], tau_exhaustive=taus[i_x], cost_hull=hull_at([(0.0, C0)] + [p[:2] for p in pts], alpha), C0=C0)
    if m == "HZ":
        rnd = hz_random_levels(ch, 20000)
        cand = np.array(taus)
        near = np.abs(cand[np.clip(np.searchsorted(cand, rnd), 1, len(cand) - 1) - np.array([[0], [1]])] - rnd).min(axis=0)
        extra = sorted(set(np.round(np.quantile(rnd, np.linspace(0, 1, HZ_EXTRA)), 10)) - set(taus))
        ex = [ev(t) for t in extra]
        j = min(range(len(ex)), key=lambda i: ex[i][2])
        out.update(hz_random_distinct=int(len(set(rnd))), hz_not_candidate=float((near > 1e-9).mean()), hz_max_gap=float(near.max()),
                   hz_in_range=float(((rnd >= cand[0]) & (rnd <= cand[-1])).mean()), n_extra=len(extra), cost_extra=ex[j][2], tau_extra=extra[j],
                   cost_hull_extra=hull_at([(0.0, C0)] + [p[:2] for p in pts + ex], alpha))
    out["secs"] = time.perf_counter() - t0
    out["peak_rss_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20
    return out


def tasks(n_safe=8, n_unsafe=4, n_main=24):
    by = {r["id"]: r for r in datasets()}
    ids = pick_datasets(n_safe, n_unsafe)
    t = [(by[i], MAIN, m) for i in pick_datasets(n_main * 2 // 3, n_main - n_main * 2 // 3) for m in C.METHODS]
    t += [(by[i], c, m) for c in CONFIGS for i in ids for m in C.METHODS]
    # run order only: cheap methods first, then HZ on every third dataset of the fixed list, then the remaining HZ cells
    first = set(ids[::3])
    return sorted(t, key=lambda x: 0 if x[2] != "HZ" or x[1] == MAIN else 1 if x[0]["id"] in first else 2)


if __name__ == "__main__":
    if sys.argv[1] == "time":
        rec = datasets()[10]
        for cfg in (MAIN, (64, 6, 0.1), (128, 6, 0.1)):
            sp = rec["solver_params"]
            ch = C.Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], cfg[0], cfg[1], CQ, KSW)
            post = C.Post(ch)
            for m in ("HZ", "CR-EB", "SMT"):
                tv = C.opt_levels(ch, m, cfg[2])
                t0 = time.perf_counter()
                for tau in (tv[len(tv) // 2], tv[-2]):
                    g = C.GridOptGate(ch, post, m, cfg[2], tau)
                    C.risks(g, ch), C.cost(g, ch, post)
                print(cfg, m, "levels", len(tv), "s/eval %.2f" % ((time.perf_counter() - t0) / 2), flush=True)
    else:
        nw = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 4))
        done = {(r["id"], r["T"], r["B"], r["alpha"], r["method"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
        todo = [t for t in tasks() if (t[0]["id"],) + t[1] + (t[2],) not in done]
        print(len(todo), "tasks", flush=True)
        with mp.Pool(nw, maxtasksperchild=1) as pool, open(OUT, "a") as fh:
            for i, r in enumerate(pool.imap_unordered(one, todo), 1):
                fh.write(json.dumps(r) + "\n")
                fh.flush()
                print(i, r["id"], r["T"], r["B"], r["alpha"], r["method"], r["n_levels"], "%.0fs" % r["secs"], "gain %.2e" % (r["cost_c2f"] - r["cost_exhaustive"]), flush=True)
