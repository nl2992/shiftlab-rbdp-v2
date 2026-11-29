"""Phase 13: contemporary sequential-inference comparators on the cross-domain panel and the held-out replay.

Comparators (comparators.py): HZ (Henzi & Ziegel 2022), CR-EB / CR-EB2 / CR-E (Choe & Ramdas 2024), WSR-aG / WSR-PE
(Waudby-Smith & Ramdas 2024), SMT (Sethi et al. 2026); each with three query schedules (front, hmm, opt) and two
calibrations: 'tb' (the method's textbook threshold, no repair) and 'cal' (exact worst-case adaptive risk <= alpha,
cheapest member chosen by fitted-model cost only). RB-DP (P7) values come from the earlier phases' settings files.

Stages (resume-safe):
  config    write the frozen configuration ledger (results/phase13/config.json) before any held-out evaluation
  panel     44 chains x T in {16, 32} x B in {2, 3, 4} x alpha in {0.05, 0.1} (528 settings) -> panel.jsonl
  replay    held-out replay (Phase 8 windows; T = 32, B = 4, alpha = 0.1, c = 0.01, k = 0) -> replay.jsonl
  summary   -> summary.md
Usage: uv run --no-sync python scripts/paper4_continuation/rbdp/phase13/run_phase13.py STAGE [--workers=6]
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import json
import math
import multiprocessing as mp
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "real_data"))
import comparators as C  # noqa: E402
import run_phase11_msprt as p11  # noqa: E402
from run_phase11_msprt import all_chains, load_p7rows  # noqa: E402
from runner import get_post  # noqa: E402

p8 = p11.p8
RES = C.ROOT / "docs/paper4_continuation/rbdp/results/phase13"
PANEL, REPLAY, CONFIG, SUMMARY, LOG = (RES / n for n in ("panel.jsonl", "replay.jsonl", "config.json", "summary.md", "run.log"))
SEED = p8.SEED
TOL = 1e-12


def log(*a):
    s = time.strftime("%m-%d %H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    with open(LOG, "a") as f:
        f.write(s + "\n")


def variants_iter(ch, post, alpha):
    """Yield (name, record, policy, activation) for every comparator variant, one at a time (memory-light)."""
    C0 = ch.C0()
    for m in C.METHODS:
        for sched in C.SCHEDULES:
            t0 = time.perf_counter()
            tau, strict = C.textbook_tau(m, alpha)
            if sched == "opt":
                tb_pol = C.GridOptGate(ch, post, m, alpha, tau + (1e-9 if strict else 0.0))
            else:
                tb_pol = C.StatGate(ch, m, alpha, sched, tau, 1.0, strict=strict)
            rec = C.evaluate(tb_pol, ch, post)
            rec.update(tau=tau, secs=time.perf_counter() - t0)
            yield f"{m}/{sched}/tb", rec, tb_pol, 1.0
            del tb_pol
            t0 = time.perf_counter()
            if sched == "opt":
                rec, pol = calibrate_opt(ch, post, m, alpha, C0)
            else:
                rec, pol = calibrate_path(ch, post, m, alpha, sched, C0)
            rec["secs"] = time.perf_counter() - t0
            yield f"{m}/{sched}/cal", rec, pol, rec["activation"]


def variants(ch, post, alpha, keep_policies=False):
    """All comparator variants for one fitted chain: name -> record (and policy, activation if keep_policies)."""
    out, pols = {}, {}
    for nm, rec, pol, a in variants_iter(ch, post, alpha):
        out[nm] = rec
        if keep_policies:
            pols[nm] = (pol, a)
    return (out, pols) if keep_policies else out


def calibrate_path(ch, post, m, alpha, sched, C0):
    proto = C.StatGate(ch, m, alpha, sched, math.inf)
    lv = C.z_levels(proto, ch)
    best = None
    for tau in reversed(lv):
        mk = lambda th: C.StatGate(ch, m, alpha, sched, tau, th)  # noqa: E731
        r1 = C.risks(mk(1.0), ch)[1]
        cands = []
        if r1 <= alpha + TOL:
            cands.append((mk(1.0), 1.0))
        else:
            r0 = C.risks(mk(0.0), ch)[1]
            if r0 <= alpha + TOL:
                lo, hi = 0.0, 1.0
                for _ in range(50):
                    mid = 0.5 * (lo + hi)
                    if C.risks(mk(mid), ch)[1] <= alpha + TOL:
                        lo = mid
                    else:
                        hi = mid
                cands.append((mk(lo), 1.0))
            cands.append((mk(1.0), alpha / r1))
        for pol, a in cands:
            c = a * C.cost(pol, ch, post) + (1 - a) * C0
            if best is None or c < best[0] - 1e-13:
                best = (c, pol, a, tau)
    if best is None:  # no level at all (cannot happen for B >= 1): never promote
        pol = C.StatGate(ch, m, alpha, sched, math.inf)
        rec = C.evaluate(pol, ch, post)
        rec.update(tau=None, theta=None)
        return rec, pol
    c, pol, a, tau = best
    rec = C.evaluate(pol, ch, post, a, C0)
    rec.update(tau=tau, theta=pol.theta, n_levels=len(lv))
    return rec, pol


def calibrate_opt(ch, post, m, alpha, C0, n_coarse=9):
    """Gate level by coarse-to-fine search over the sorted candidate levels (fitted-model cost after exact-risk
    activation); every evaluated level is an exact, safe policy."""
    taus = C.opt_levels(ch, m, alpha)
    seen = {}

    def ev(i):
        if i not in seen:
            g = C.GridOptGate(ch, post, m, alpha, taus[i])
            rc = C.risks(g, ch)[1]
            a = 1.0 if rc <= alpha + TOL else alpha / rc
            seen[i] = (a * C.cost(g, ch, post) + (1 - a) * C0, None, a, taus[i])  # gate tables freed (memory)
        return seen[i]

    L = len(taus)
    for i in sorted({round(k * (L - 1) / (n_coarse - 1)) for k in range(n_coarse)}):
        ev(i)
    step = max(1, (L - 1) // (n_coarse - 1))
    while True:
        ib = min(seen, key=lambda i: (seen[i][0], i))
        for j in (ib - step, ib + step):
            if 0 <= j < L:
                ev(j)
        if min(seen, key=lambda i: (seen[i][0], i)) == ib:
            if step == 1:
                break
            step = max(1, step // 2)
    c, _, a, tau = seen[min(seen, key=lambda i: (seen[i][0], i))]
    g = C.GridOptGate(ch, post, m, alpha, tau)  # rebuild the chosen gate (deterministic)
    rec = C.evaluate(g, ch, post, a, C0)
    rec.update(tau=tau, n_levels=len(taus), n_evaluated=len(seen))
    return rec, g


# ---------------------------------------------------------------- config
def run_config():
    cfg = dict(
        frozen=time.strftime("%Y-%m-%d %H:%M:%S"),
        methods={"HZ": "Henzi & Ziegel (2022) binary e-value, alt = max(p_hat, 1/2), boundary 1/2 (eprob::evalue)",
                 "CR-EB": "Choe & Ramdas (2024) one-sided EB CS, confseq_eb(D, alpha, lo=-1, lcb_only=True, c=2); promote iff LCB > 0",
                 "CR-EB2": "Choe & Ramdas (2024) two-sided EB CS (package default), promote iff LCB > 0",
                 "CR-E": "Choe & Ramdas (2024) gamma-exponential mixture e-process, eprocess_expm(D, c=2, alpha_opt=alpha/2)",
                 "WSR-aG": "Waudby-Smith & Ramdas (2024) aGRAPA (lambda_aKelly), one-sided, truncation 1/2 / m",
                 "WSR-PE": "Waudby-Smith & Ramdas (2024) predictable plug-in EB (lambda_predmix_eb), one-sided, truncation 1/2 / m",
                 "SMT": "Sethi et al. (2026) Algorithm 1 on the queried-label chain, null {P(1|x) <= 1/2}"},
        schedules={"front": "query every round until the budget is spent", "hmm": "query iff p_hat > 1/2",
                   "opt": "cost-optimal query controller over (t, n, beta, statistic state), promote only if z >= tau; solved on RB-DP's belief grid "
                          "(G = 201 + reachable points, linear interpolation; log-wealth grid of 801 points plus the gate level for HZ), "
                          "executed by one-step lookahead at the exact belief, evaluated exactly on its forward tree"},
        calibrations={"tb": "textbook threshold (E >= 1/alpha, LCB > 0, L >= beta), no repair",
                      "cal": "exact worst-case adaptive risk <= alpha: threshold path with tie randomisation (front, hmm) or gate "
                             "level grid (opt), each also mixed with never-promote at a = alpha / risk; cheapest by fitted-model cost"},
        selection="best safe comparator per dataset = lowest exact fitted-model cost among variants with risk <= alpha + 1e-12",
        panel=dict(T=[16, 32], B=[2, 3, 4], alpha=[0.05, 0.1], c=0.01, k=0, chains=44),
        replay=dict(T=p8.T_R, B=p8.B_R, alpha=p8.ALPHA, c=p8.C_Q, k=p8.K_SW, seed=SEED, windows="Phase 8 held-out windows"),
        post_promotion="RB-DP's post-promotion controller for every method (iidlib.Post)",
        stat_tables="results/phase13/stat_tables.json (comparecast 1.0.0, confseq 0.0.11)")
    RES.mkdir(parents=True, exist_ok=True)
    if CONFIG.exists():
        log("config exists; not overwritten")
        return
    json.dump(cfg, open(CONFIG, "w"), indent=1)
    log("config frozen")


# ---------------------------------------------------------------- panel
def panel_one(task):
    chain, T, B, alpha = task
    sp = chain["solver_params"]
    t0 = time.perf_counter()
    ch = C.Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B)
    v = variants(ch, get_post(ch), alpha)
    return dict(chain_id=chain["id"], T=T, B=B, alpha=alpha, variants=v, wall_s=time.perf_counter() - t0,
                peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20)


def run_panel(workers):
    p7 = load_p7rows()
    chains = all_chains()
    done = {(r["chain_id"], r["alpha"], r["B"], r["T"]) for r in map(json.loads, open(PANEL))} if PANEL.exists() else set()
    tasks = [(c, T, B, a) for c in chains for T in (16, 32) for B in (2, 3, 4) for a in (0.05, 0.1) if (c["id"], a, B, T) not in done]
    tasks.sort(key=lambda t: -(t[1] * 10 + t[2]))
    log("panel:", len(tasks), "settings to do;", len(chains), "chains")
    with mp.Pool(workers, maxtasksperchild=4) as pool, open(PANEL, "a") as fh:
        for n, res in enumerate(pool.imap_unordered(panel_one, tasks), 1):
            r7 = p7[(res["chain_id"], res["alpha"], res["B"], res["T"])]
            rec = dict(setting_id=r7["setting_id"], chain_id=res["chain_id"], T=res["T"], B=res["B"], alpha=res["alpha"], C0=r7["C0"],
                       p7_cost=r7["cost"], p7_risk_causal=r7["risk_causal"], **{k: res[k] for k in ("variants", "wall_s", "peak_rss_mb")})
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            safe = [v["cost"] for v in res["variants"].values() if v["risk_causal"] <= res["alpha"] + TOL]
            log("panel", n, "/", len(tasks), rec["setting_id"], "best safe comparator - P7 %.3e" % (min(safe) - r7["cost"]),
                "%.0fs" % res["wall_s"])


# ---------------------------------------------------------------- replay
class Setup13(p11.Setup11):
    def __init__(self, sp):
        super().__init__(sp)
        v, pols = variants(self.ch, self.post, self.alpha, keep_policies=True)
        self.v13, self.p13 = v, pols

    def run13(self, nm, xs, rng):
        """Execute a comparator on a held-out window: (cost, promoted, promotion round, labels used)."""
        pol, a = self.p13[nm]
        if a < 1 and rng.random() >= a:
            return float(np.sum(xs[: self.T])), False, None, 0
        ch, T, c = self.ch, self.T, self.c
        b, n, s, cst, used = ch.beta1(), ch.B, pol.s0, 0.0, 0
        pev = self.post.ev
        for t in range(1, T + 1):
            pi, kap = pol.act(t, n, s)
            if pi >= 1 or (pi > 0 and rng.random() < pi):
                return cst + self.promote(pev, t, n, b, xs), True, t, used
            q = kap >= 1 or (kap > 0 and rng.random() < kap)
            x = xs[t - 1]
            cst += x + (c if q else 0.0)
            _, _, b0, b1, bn = ch.branches(b)
            if q:
                s = pol.step(s, t, n, int(x))
                n -= 1
                used += 1
                b = b1 if x else b0
            else:
                s = pol.step(s, t, n, "n")
                b = bn
        return cst, False, None, used


def replay_one(rec):
    windows = p11.windows_of(rec["id"])
    out = {"id": rec["id"], "n_windows": len(windows)}
    if not windows:
        out["status"] = "no full window"
        return out
    t0 = time.perf_counter()
    S = Setup13(rec["solver_params"])
    out["setup_s"] = time.perf_counter() - t0
    out["exact"] = {**S.exact, **S.v13}
    names = ["P7", "never"] + list(S.v13)
    cst = {nm: [] for nm in names}
    prom = {nm: [] for nm in names}
    for w, xs in enumerate(windows):
        for nm in names:
            if nm in ("P7", "never"):
                c_, pr = S.run(nm, xs, SEED + w)
            else:
                c_, pr, _, _ = S.run13(nm, xs, np.random.default_rng(SEED + w))
            cst[nm].append(c_)
            prom[nm].append(bool(pr))
    out.update(status="replayed", cost=cst, promoted=prom, peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20)
    return out


def run_replay(workers):
    assert CONFIG.exists(), "freeze the configuration first (stage 'config')"
    done = {json.loads(line)["id"] for line in open(REPLAY)} if REPLAY.exists() else set()
    ids = {json.loads(line)["id"] for line in open(p8.REPLAY)}
    todo = [r for r in p11.census_ok() if r["id"] in ids and r["id"] not in done]
    log("replay:", len(todo), "datasets to do")
    with mp.Pool(workers, maxtasksperchild=2) as pool, open(REPLAY, "a") as fh:
        for rec in pool.imap_unordered(replay_one, todo):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            log("replay", rec["id"], rec["status"], "windows", rec["n_windows"])


def run_validate(n_ds=2, n_sim=20000):
    """Monte Carlo check of the replay executor: on windows simulated from the fitted model, the mean realised cost of
    each calibrated comparator must match its exact fitted-model cost within 3 standard errors."""
    ok = p11.census_ok()
    ok.sort(key=lambda r: -r["n_fit_rounds"])
    out, passed = [], True
    for r in ok[:n_ds]:
        S = Setup13(r["solver_params"])
        W = p8.simulate_windows(S.ch.__dict__, S.T, n_sim, SEED)
        row = {"id": r["id"], "n_sim": n_sim, "policies": {}}
        for nm in [k for k in S.v13 if k.endswith("/cal")]:
            res = np.array([S.run13(nm, W[i], np.random.default_rng(SEED + 1 + i))[0] for i in range(n_sim)])
            m, se, ex = float(res.mean()), float(res.std(ddof=1) / math.sqrt(n_sim)), S.v13[nm]["cost"]
            ok3 = bool(abs(m - ex) <= 3 * se + 1e-9)
            passed &= ok3
            row["policies"][nm] = dict(mc_mean=m, se=se, exact=ex, z=(m - ex) / se if se > 0 else 0.0, within_3se=ok3)
            log("validate", r["id"], nm, "mc %.4f se %.4f exact %.4f" % (m, se, ex))
        out.append(row)
    n = sum(len(r["policies"]) for r in out)
    nin = sum(p["within_3se"] for r in out for p in r["policies"].values())
    json.dump({"passed_all": passed, "within_3se": f"{nin}/{n}", "datasets": out}, open(RES / "replay_validation.json", "w"), indent=1)
    log("validation within 3 se:", nin, "/", n)


if __name__ == "__main__":
    RES.mkdir(parents=True, exist_ok=True)
    stage = sys.argv[1]
    w = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 6))
    {"config": run_config, "panel": lambda: run_panel(w), "replay": lambda: run_replay(w), "validate": run_validate}[stage]()
