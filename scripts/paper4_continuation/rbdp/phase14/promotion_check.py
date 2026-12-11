"""Checks of promotion_diag: (a) control with an independent seed per dataset, (b) exact tail probabilities per dataset with BH, (c) who the misfits are."""
import multiprocessing as mp
import zlib

from p14lib import *  # noqa: F401,F403
from promotion_diag import Trace


def ctrl(task):
    rec, (T, B, alpha) = task
    sp = rec["solver_params"]
    ch = Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B, CQ, KSW)
    sol = solve(ch, alpha, "causal")
    ex, s0 = Trace(ch), zlib.crc32(rec["id"].encode()) % 10 ** 6
    ev, d = [], []
    for w, xs in enumerate(p8.simulate_windows(ch.__dict__, T, 400, SEED + s0)):
        xs = [int(v) for v in xs]
        c, _, _, e = ex.traced(sol, xs, np.random.default_rng(SEED + 10 ** 7 + s0 * 1000 + w))
        d.append(c - sum(xs))
        ev += [e] if e else []
    return dict(id=rec["id"], T=T, alpha=alpha, d=d, exact=sol["cost"] - ch.C0(), pred=sum(e["pred"] for e in ev), real=sum(e["real"] for e in ev), n=len(ev))


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    t = [(r, c) for c in CONFIGS if c[2] == 0.1 for r in datasets()]
    with mp.Pool(2, maxtasksperchild=8) as pool:
        C_ = pool.map(ctrl, t, chunksize=4)
    json.dump(C_, open(RES / "promotion_control.json", "w"))
    for T in (64, 128):
        Q = [c for c in C_ if c["T"] == T]
        g, n = np.array([c["real"] - c["pred"] for c in Q]), np.array([c["n"] for c in Q])
        ix = rng.integers(0, len(Q), (4000, len(Q)))
        z = [(np.mean(c["d"]) - c["exact"]) / (np.std(c["d"]) / 20) for c in Q if np.std(c["d"]) > 1e-9]
        print(f"control T={T} alpha=0.1, independent seeds: gap {g.sum() / n.sum():+.3f} {np.percentile(g[ix].sum(1) / n[ix].sum(1), [2.5, 97.5]).round(3)}; per-dataset z of mean cost vs exact: mean {np.mean(z):+.2f} sd {np.std(z):.2f} (want 0, 1; n {len(z)})")
    R = [r for r in map(json.loads, open(RES / "promotion_diag.jsonl")) if r["status"] == "ok"]
    for cfg in CONFIGS:
        Q = [r for r in R if (r["T"], r["B"], r["alpha"]) == cfg]
        hi, lo = [], []
        for r in Q:
            s, n, o = np.array(r["sim"]["diff"]), r["n_windows"], np.mean(r["real"]["diff"])
            m = s[rng.integers(0, len(s), (20000, n))].mean(1)
            hi.append(((m >= o - 1e-9).sum() + 1) / 20001)
            lo.append(((m <= o + 1e-9).sum() + 1) / 20001)
        hi, lo = np.array(hi), np.array(lo)
        bh = lambda p: (np.sort(p) <= 0.05 * np.arange(1, len(p) + 1) / len(p)).nonzero()[0].max() + 1 if (np.sort(p) <= 0.05 * np.arange(1, len(p) + 1) / len(p)).any() else 0  # noqa: E731
        nb, ng = bh(hi), bh(lo)
        lost = np.array([np.mean(r["real"]["diff"]) > 1e-9 for r in Q])
        bad = np.argsort(hi)[:nb]
        print(f"\n{cfg}: significantly worse than the fit predicts (BH 5%) {nb} of {len(Q)}, better {ng}; of the {lost.sum()} losing datasets {sum(lost[i] for i in bad)} are significantly worse than predicted")
        print("   worse:", [(Q[i]["id"].split("/")[1][:22], "real %+.1f" % np.mean(Q[i]["real"]["diff"]), "fit %+.1f" % np.mean(Q[i]["sim"]["diff"]), "n=%d" % Q[i]["n_windows"], "lost" if lost[i] else "") for i in bad[:12]])
        # cost of the misfit datasets: shortfall against prediction, per window pooled
        N = sum(r["n_windows"] for r in Q)
        sh = sum((np.mean(Q[i]["real"]["diff"]) - np.mean(Q[i]["sim"]["diff"])) * Q[i]["n_windows"] for i in bad) / N
        print(f"   shortfall of those datasets against their fit: {sh:+.3f} per pooled window; net over all datasets {sum((np.mean(r['real']['diff']) - np.mean(r['sim']['diff'])) * r['n_windows'] for r in Q) / N:+.3f}")
