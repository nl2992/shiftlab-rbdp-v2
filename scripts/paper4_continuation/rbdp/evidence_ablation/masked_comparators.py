"""Stage B (WP3): the Phase 13 comparators with the evidence requirement imposed on them too.

Same methods, schedules, calibrations (exact adaptive risk; threshold path with tie randomisation, or mixing with
never-promote; gate level by the same coarse-to-fine search) and fitted-cost selection as run_phase13.py; promotion is
blocked unless the rule holds. Statistic states are label strings (all methods but HZ) or a log-wealth grid (HZ) times the
evidence state. With rule U the class reproduces run_phase13's variants (checked with --check).
For E1 only HZ is run: the other statistics are -infinity before the first label, so E1 never binds for them and the
stored Phase 13 rows apply.
Output: results/evidence_ablation/stageB.jsonl. Usage: masked_comparators.py --jobs=LW:3,E1:1 [--workers=3] | --check | --time=LW:3
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import json
import math
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "phase13"))
import ablation as A  # noqa: E402
import comparators as C  # noqa: E402

E, CONFIGS, TOL, SEED = A.E, A.CONFIGS, 1e-12, A.SEED
OUT = A.RES / "stageB.jsonl"


def zstr(method, alpha, lab):
    if method == "SMT":
        return C.smt_z(lab) if lab else -math.inf
    return -math.inf if not lab else C._tables()[str(alpha)][lab][method]


class Base:
    """State (belief, u, z): u = label string (or log-wealth for HZ), z = evidence state."""

    def _init(self, ch, method, alpha, rule, tau):
        self.ch, self.method, self.alpha, self.rule, self.tau = ch, method, alpha, rule, tau
        self.s0 = (ch.beta1(), 0.0 if method == "HZ" else "", rule.init)

    def z(self, s):
        return s[1] if self.method == "HZ" else zstr(self.method, self.alpha, s[1])

    def ok(self, s, n):
        return self.rule.allow(s[2], self.ch.B - n)

    def step(self, s, t, n, ev):
        b, u, z = s
        _, _, b0, b1, bn = self.ch.branches(b)
        if ev == "n":
            return (bn, u, z)
        y = int(ev)
        u2 = round(u + C.hz_log_lr(self.ch.pos(b), y), C.RL) if self.method == "HZ" else u + str(y)
        return ((b1 if y else b0), u2, self.rule.step(z, y))


class Stat(Base):
    def __init__(self, ch, method, alpha, rule, sched, tau, theta=0.0, strict=False):
        self._init(ch, method, alpha, rule, tau)
        self.sched, self.theta, self.strict = sched, theta, strict

    def act(self, t, n, s):
        kap = 1.0 if n > 0 and (self.sched == "front" or self.ch.pos(s[0]) > C.Q + C.EPS) else 0.0
        if not self.ok(s, n):
            return 0.0, kap
        z = self.z(s)
        if z > self.tau + C.EPS:
            return 1.0, kap
        if abs(z - self.tau) <= C.EPS and not self.strict:
            return self.theta, kap
        return 0.0, kap


class Grid(Base):
    """Cost-optimal query controller under the masked gate (GridOptGate with evidence state)."""

    def __init__(self, ch, post, method, alpha, rule, tau, hz_grid=(-8.0, 8.0, 801)):
        self._init(ch, method, alpha, rule, tau)
        self.post, s = post, post.s
        self.sv, mpg, G, T, B = s, s.gmaps, s.G, ch.T, ch.B
        Zs = [[rule.init]]
        for _ in range(B):
            Zs.append(list(dict.fromkeys(rule.step(z, y) for z in Zs[-1] for y in (0, 1))))
        hz = method == "HZ"
        if hz:
            lo, hi, K = hz_grid
            L = self.L = np.unique(np.concatenate([np.linspace(lo, hi, K), [tau - 1e-9, tau]]))
            d = [np.array([C.hz_log_lr(q, y) for q in mpg.pos]) for y in (0, 1)]
            dmin, dmax = min(0.0, d[0].min(), d[1].min()), max(0.0, d[0].max(), d[1].max())
            # rows of the log-wealth grid reachable with u released labels (values outside are never read)
            ia = [max(0, int(np.searchsorted(L, u * dmin)) - 2) for u in range(B + 1)]
            ib = [min(len(L), int(np.searchsorted(L, u * dmax)) + 3) for u in range(B + 1)]
            self.ia, self.ib = ia, ib
            g0 = [(L[ia[u]:ib[u]] >= tau - C.EPS)[:, None] for u in range(B + 1)]
            sh = []  # sh[u][y]: positions of L[rows of u] + d in the rows of u + 1
            for u in range(B):
                Lc = L[ia[u + 1]:ib[u + 1]]
                pair = []
                for y in (0, 1):
                    x = np.clip(L[ia[u]:ib[u], None] + d[y][None, :], Lc[0], Lc[-1])
                    k = np.clip(np.searchsorted(Lc, x, side="right") - 1, 0, len(Lc) - 2)
                    pair.append((k, (x - Lc[k]) / (Lc[k + 1] - Lc[k])))
                sh.append(pair)
            zero = lambda u: {z: np.zeros((ib[u] - ia[u], G)) for z in Zs[u]}  # noqa: E731
        else:
            strs = [[""]] + [[format(i, f"0{k}b") for i in range(2**k)] for k in range(1, B + 1)]
            zev = {"": rule.init}
            for k in range(1, B + 1):
                for x in strs[k]:
                    zev[x] = rule.step(zev[x[:-1]], int(x[-1]))
            gate = [np.array([zstr(method, alpha, x) >= tau - C.EPS and rule.allow(zev[x], k) for x in strs[k]])[:, None]
                    for k in range(B + 1)]
            zero = lambda u: np.zeros((2**u, G))  # noqa: E731
        V = {T + 1: [zero(B - n) for n in range(B + 1)]}
        lerp = C._lerp_cols

        def shift(M, y, u):
            k, w = sh[u][y]
            return np.take_along_axis(M, k, 0) * (1 - w) + np.take_along_axis(M, k + 1, 0) * w

        for t in range(T, 0, -1):
            nx, Vt = V[t + 1], []
            for n in range(B + 1):
                u, Pt = B - n, s.P[t][n][None, :]
                if hz:
                    row = {}
                    for z in Zs[u]:
                        cont = mpg.pos[None, :] + lerp(nx[n][z], mpg.nq)
                        if n > 0 and t < T:
                            a0 = shift(lerp(nx[n - 1][rule.step(z, 0)], mpg.y0), 0, u)
                            a1 = shift(lerp(nx[n - 1][rule.step(z, 1)], mpg.y1), 1, u)
                            cont = np.minimum(cont, mpg.pos[None, :] + ch.c + mpg.p0[None, :] * a0 + mpg.p1[None, :] * a1)
                        if rule.allow(z, u):
                            cont = np.where(g0[u], np.minimum(cont, Pt), cont)
                        row[z] = cont
                    Vt.append(row)
                else:
                    cont = mpg.pos[None, :] + lerp(nx[n], mpg.nq)
                    if n > 0 and t < T:
                        ch_ = nx[n - 1]
                        a0, a1 = lerp(ch_[0::2], mpg.y0), lerp(ch_[1::2], mpg.y1)  # string x -> x0, x1
                        cont = np.minimum(cont, mpg.pos[None, :] + ch.c + mpg.p0[None, :] * a0 + mpg.p1[None, :] * a1)
                    Vt.append(np.where(gate[u], np.minimum(cont, Pt), cont))
            V[t] = Vt
        self.V, self.dec, self.hz = V, {}, hz

    def _vnext(self, t, n, b, u, z):
        if t > self.ch.T:
            return 0.0
        lo, wt = self.sv.locate(np.array([b]))
        if self.hz:
            tab = self.V[t][n][z]
            col = tab[:, lo[0]] * (1 - wt[0]) + tab[:, lo[0] + 1] * wt[0]
            q = self.ch.B - n
            return float(np.interp(u, self.L[self.ia[q]:self.ib[q]], col))
        row = self.V[t][n][int(u, 2) if u else 0]
        return float(row[lo[0]] * (1 - wt[0]) + row[lo[0] + 1] * wt[0])

    def act(self, t, n, s):
        key = (t, n, s)
        hit = self.dec.get(key)
        if hit is None:
            ch = self.ch
            b, u, z = s
            p0, p1, b0, b1, bn = ch.branches(b)
            best, choice = ch.pos(b) + self._vnext(t + 1, n, bn, u, z), (0.0, 0.0)
            if n > 0 and t < ch.T:
                s0, s1 = self.step(s, t, n, 0), self.step(s, t, n, 1)
                v = ch.pos(b) + ch.c + p0 * self._vnext(t + 1, n - 1, b0, *s0[1:]) + p1 * self._vnext(t + 1, n - 1, b1, *s1[1:])
                if v < best - 1e-15:
                    best, choice = v, (0.0, 1.0)
            if self.ok(s, n) and self.z(s) >= self.tau - C.EPS and self.post.P(t, n, b) < best - 1e-15:
                choice = (1.0, 0.0)
            self.dec[key] = hit = choice
        return hit


def ev(pol, ch, post, a, C0):
    ri, rc = C.risks(pol, ch)
    return dict(cost=a * C.cost(pol, ch, post) + (1 - a) * C0, risk_causal=a * rc, risk_iid=a * ri, activation=a, tau=pol.tau)


def cal_path(ch, post, m, alpha, rule, sched, C0):
    lv = C.z_levels(Stat(ch, m, alpha, rule, sched, math.inf), ch)
    best = None
    for tau in reversed(lv):
        mk = lambda th: Stat(ch, m, alpha, rule, sched, tau, th)  # noqa: B023, E731
        r1 = C.risks(mk(1.0), ch)[1]
        cands = []
        if r1 <= alpha + TOL:
            cands.append((mk(1.0), 1.0))
        else:
            if C.risks(mk(0.0), ch)[1] <= alpha + TOL:
                lo, hi = 0.0, 1.0
                for _ in range(50):
                    mid = 0.5 * (lo + hi)
                    lo, hi = (mid, hi) if C.risks(mk(mid), ch)[1] <= alpha + TOL else (lo, mid)
                cands.append((mk(lo), 1.0))
            cands.append((mk(1.0), alpha / r1))
        for pol, a in cands:
            c = a * C.cost(pol, ch, post) + (1 - a) * C0
            if best is None or c < best[0] - 1e-13:
                best = (c, pol, a)
    if best is None:
        return Stat(ch, m, alpha, rule, sched, math.inf), 1.0
    return best[1], best[2]


def cal_opt(ch, post, m, alpha, rule, C0, n_coarse=9):
    taus, seen = C.opt_levels(ch, m, alpha), {}

    def go(i):
        if i not in seen:
            g = Grid(ch, post, m, alpha, rule, taus[i])
            rc = C.risks(g, ch)[1]
            a = 1.0 if rc <= alpha + TOL else alpha / rc
            seen[i] = (a * C.cost(g, ch, post) + (1 - a) * C0, a)

    n = len(taus)
    for i in sorted({round(k * (n - 1) / (n_coarse - 1)) for k in range(n_coarse)}):
        go(i)
    step = max(1, (n - 1) // (n_coarse - 1))
    while True:
        ib = min(seen, key=lambda i: (seen[i][0], i))
        for j in (ib - step, ib + step):
            if 0 <= j < n:
                go(j)
        if min(seen, key=lambda i: (seen[i][0], i)) == ib:
            if step == 1:
                break
            step = max(1, step // 2)
    ib = min(seen, key=lambda i: (seen[i][0], i))
    return Grid(ch, post, m, alpha, rule, taus[ib]), seen[ib][1]


def variants(ch, post, alpha, rule, methods):
    C0 = ch.C0()
    for m in methods:
        tau, strict = C.textbook_tau(m, alpha)
        for sched in C.SCHEDULES:
            opt = sched == "opt"
            pol = Grid(ch, post, m, alpha, rule, tau + (1e-9 if strict else 0.0)) if opt else Stat(ch, m, alpha, rule, sched, tau, 1.0, strict)
            yield f"{m}/{sched}/tb", pol, 1.0, ev(pol, ch, post, 1.0, C0)
            pol, a = cal_opt(ch, post, m, alpha, rule, C0) if opt else cal_path(ch, post, m, alpha, rule, sched, C0)
            yield f"{m}/{sched}/cal", pol, a, ev(pol, ch, post, a, C0)


def run13(R, pol, a, xs, rng):
    if a < 1 and rng.random() >= a:
        return float(np.sum(xs[: R.T]))
    ch, b, n, s, cst = R.ch, R.ch.beta1(), R.ch.B, pol.s0, 0.0
    for t in range(1, R.T + 1):
        pi, kap = pol.act(t, n, s)
        if pi >= 1 or (pi > 0 and rng.random() < pi):
            return cst + R.promote(R.post.ev, t, n, b, xs)
        q = kap >= 1 or (kap > 0 and rng.random() < kap)
        x = xs[t - 1]
        cst += x + (R.c if q else 0.0)
        _, _, b0, b1, bn = ch.branches(b)
        if q:
            s = pol.step(s, t, n, int(x))
            n -= 1
            b = b1 if x else b0
        else:
            s = pol.step(s, t, n, "n")
            b = bn
    return cst


def one(task):
    rec, rname, (T, B, alpha) = task
    rname, _, part = rname.partition("@")
    t0 = time.perf_counter()
    W = A.windows(rec["id"], T)
    out = dict(id=rec["id"], rule=rname, part=part, T=T, B=B, alpha=alpha, n_windows=len(W))
    if not W:
        out["status"] = "no full window"
        return out
    R = A.Runner(rec["solver_params"], T, B, alpha)
    R.post = C.Post(R.ch)
    rule = E.RULES[rname]()
    methods = {"H": ("HZ",), "T": tuple(m for m in C.METHODS if m != "HZ")}.get(part, ("HZ",) if rname == "E1" else C.METHODS)
    exact, cost = {}, {}
    for nm, pol, a, ex in variants(R.ch, R.post, alpha, rule, methods):
        exact[nm] = ex
        if ex["risk_causal"] <= alpha + TOL:
            cost[nm] = [run13(R, pol, a, xs, np.random.default_rng(SEED + w)) for w, xs in enumerate(W)]
    out.update(status="replayed", exact=exact, cost=cost, secs=time.perf_counter() - t0)
    return out


if __name__ == "__main__":
    opt = lambda k, d=None: next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{k}=")), d)  # noqa: E731
    ids = {json.loads(line)["id"] for line in open(A.p8.REPLAY)}
    recs = [r for r in A.p9.census_ok() if r["id"] in ids]
    if "--check" in sys.argv:  # rule U against the stored T = 32 Phase 13 replay rows (exact costs and realised costs)
        st = {r["id"]: r for r in map(json.loads, open(HERE.parents[3] / "docs/paper4_continuation/rbdp/results/phase13/replay.jsonl"))}
        for rec in recs[3:40:18]:
            r = one((rec, "U", CONFIGS[0]))
            ref = st[rec["id"]]
            d = max(abs(r["exact"][k]["cost"] - ref["exact"][k]["cost"]) for k in r["exact"])
            d2 = max(max(abs(x - y) for x, y in zip(v, ref["cost"][k])) for k, v in r["cost"].items())
            print(rec["id"], "max exact-cost diff %.2e" % d, "max realised diff %.2e" % d2, "%.0fs" % r["secs"], flush=True)
        sys.exit()
    if opt("time"):
        n, i = opt("time").split(":")
        r = one((recs[10], n, CONFIGS[int(i)]))
        print(n, CONFIGS[int(i)], r["id"], r["n_windows"], "%.0fs" % r["secs"])
        sys.exit()
    rows = list(map(json.loads, open(OUT))) if OUT.exists() else []
    done = {(r["id"], r["rule"], q, r["T"], r["B"], r["alpha"]) for r in rows for q in ((r.get("part") or "HT"))}
    stored = {(r["id"], r["T"], r["B"], r["alpha"]) for r in map(json.loads, open(HERE.parents[3] / "docs/paper4_continuation/rbdp/results/phase13/stage4.jsonl")) if r["status"] == "replayed"}
    jobs = [j.split(":") for j in opt("jobs").split(",")]  # RULE@H (HZ only, memory heavy) or RULE@T (the other methods)
    tasks = [(r, n, CONFIGS[int(i)]) for n, i in jobs for r in recs
             if (r["id"], n[:-2], n[-1], *CONFIGS[int(i)]) not in done and (int(i) < 5 or (r["id"], *CONFIGS[int(i)]) in stored)]
    deadline = time.time() + 3600 * float(opt("hours", "100"))
    print(len(tasks), "tasks", flush=True)
    with mp.Pool(int(opt("workers", "3")), maxtasksperchild=2) as pool, open(OUT, "a") as fh:
        for r in pool.imap(one, tasks):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(time.strftime("%H:%M:%S"), r["id"], r["rule"], r["T"], r["B"], r["alpha"], r["status"], "%.0fs" % r.get("secs", 0), flush=True)
            if time.time() > deadline:
                pool.terminate()
                break
