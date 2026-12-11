"""Promotion diagnostics for RB-DP (four B = 6 configurations, G = 201; saved fits, held-out windows, windows simulated from the fit).

(1) Chance: if the fitted model were right, how often would RB-DP's mean cost over this dataset's number of windows exceed never-promote's?
(2) Calibration at promotion, over ALL promotions (no selection on the outcome): predicted saving (never-promote cost-to-go at the belief minus
    the exact cost of promoting) against realised saving from the promotion round on; same for simulated windows (control: must be calibrated).
(3) Rollback: labels left at promotion, rounds then played on the challenger, whether it was rolled back.
Usage: promotion_diag.py run [--workers=2] [--limit=N] -> results/phase14/promotion_diag.jsonl (resume-safe)"""
import multiprocessing as mp
import resource

from p14lib import *  # noqa: F401,F403
from p14lib import _Maps

OUT = RES / "promotion_diag.jsonl"
N_SIM = 400


class Trace(Exec):
    """Exec.run with a record of the promotion (same decisions, same random draws)."""

    def traced(self, sol, xs, rng):
        self.ev = None
        cst, pr, used = self.run(sol, sol["lo"], xs, rng)
        return cst, pr, used, self.ev

    def _promote(self, evl, t, n, b, xs, used):
        T = self.T
        bb, nev = b, 0.0
        for _ in range(t, T + 1):
            nev += evl.s.cfg.e0 + (evl.s.cfg.e1 - evl.s.cfg.e0) * bb
            bb = float(evl.s.propagate(np.array([bb]))[0])
        mp_ = _Maps(evl.s, np.array([b]))
        P, pq = evl.s._promote_cost(n, mp_, evl.s.J[t + 1])
        pred = nev - evl._promote_exact(t, n, dict(mp=mp_, pq=bool(pq[0])))
        self._acts = []
        pc, u2 = super()._promote(evl, t, n, b, xs, used)
        real = float(sum(xs[t - 1:])) - pc
        self.ev = dict(t=t, n_left=n, pred=float(pred), real=real, win=float(np.mean(xs[t - 1:])), pos=float(mp_.pos[0]), labels_after=u2 - used, on_challenger=self._on(evl, t, n, b, xs))
        return pc, u2

    def _on(self, evl, t, n, b, xs):
        """Rounds from t on in which the challenger is deployed, following the same post-promotion controller."""
        h = self._pm[(id(evl), t, n, round(b, 12))]
        q, b0, b1, bn = h
        on, a = 1, 1
        n -= q
        b = (b1 if xs[t - 1] else b0) if q else bn
        for s in range(t + 1, self.T + 1):
            a2, q, b0, b1, bn = self._pc[(id(evl), s, a, n, round(b, 12))]
            on += a2
            if s < self.T:
                if q:
                    n -= 1
                    b = b1 if xs[s - 1] else b0
                else:
                    b = bn
            a = a2
        return on


def one(task):
    rec, (T, B, alpha) = task
    W = windows(rec["id"], T)
    out = dict(id=rec["id"], T=T, B=B, alpha=alpha, n_windows=len(W))
    if not W:
        return {**out, "status": "no full window"}
    sp = rec["solver_params"]
    ch = Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B, CQ, KSW)
    sol = solve(ch, alpha, "causal")
    ex = Trace(ch)
    res = {}
    for nm, X, sd in (("real", W, SEED), ("sim", p8.simulate_windows(ch.__dict__, T, N_SIM, SEED + 7), SEED + 100000)):
        ev, d = [], []
        for w, xs in enumerate(X):
            xs = [int(v) for v in xs]
            c, p, u, e = ex.traced(sol, xs, np.random.default_rng(sd + w))
            d.append(c - float(sum(xs)))
            ev.append(e)
        res[nm] = dict(diff=d, ev=ev)
    return {**out, "status": "ok", "C0": ch.C0(), "cost": sol["cost"], "real": res["real"], "sim": res["sim"], "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20}


if __name__ == "__main__":
    nw = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 2))
    lim = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--limit=")), 10 ** 6))
    done = {(r["id"], r["T"], r["B"], r["alpha"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
    todo = [(r, c) for c in CONFIGS for r in datasets() if (r["id"],) + c not in done][:lim]
    print(len(todo), "tasks", flush=True)
    with mp.Pool(nw, maxtasksperchild=4) as pool, open(OUT, "a") as fh:
        for i, r in enumerate(pool.imap_unordered(one, todo), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            if i % 20 == 0 or i == len(todo):
                print(i, r["id"], r["T"], r["alpha"], "%.0f MB" % r.get("peak_rss_mb", 0), flush=True)
