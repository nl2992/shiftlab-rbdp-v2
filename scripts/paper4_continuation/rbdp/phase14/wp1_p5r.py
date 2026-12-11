"""WP1: P5r (order-8, 16, 32 Farey and continuous deflation) against RB-DP, held-out replay at T in {64, 128}, B = 6.

  validate [n]   P5r plans from one IID solve against p9.p5r_plan's literal procedure (a separate solve per alpha'); n datasets
  run [--workers=5]   one line per (dataset, configuration) -> results/phase14/wp1_p5r.jsonl (resume-safe)
  --grid=401          belief grid of RB-DP and P5r (default 201, as in Stage 4) -> wp1_p5r_G401.jsonl
"""
import multiprocessing as mp
import resource

from p14lib import *  # noqa: F401,F403
import lexp5

GRID = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--grid=")), 201))
OUT = RES / f"wp1_p5r_G{GRID}.jsonl"  # wp1_p5r.jsonl is the first run, without P5r_lex


def chain(rec, T, B):
    sp = rec["solver_params"]
    return Chain(sp["t01"], sp["t10"], sp["e0"], sp["e1"], sp["prior1"], T, B, CQ, KSW)


def one(task):
    rec, (T, B, alpha), ref = task
    W = windows(rec["id"], T)
    out = dict(id=rec["id"], T=T, B=B, alpha=alpha, n_windows=len(W))
    if not W:
        return {**out, "status": "no full window"}
    ch = chain(rec, T, B)
    C0 = ch.C0()
    p7 = solve(ch, alpha, "causal", n_beta=GRID)
    p5 = solve(ch, alpha, "iid", n_beta=GRID)
    D = Deflation(ch, p5, alpha, C0)
    plans = {str(o): D.plan(o) for o in ORDERS + ("inf",)}
    lex = None
    if p5["risk_causal"] > alpha + TOL:
        try:
            lex, plans["lex"] = lexp5.plan(p5, ch, alpha, C0)
            plans["lex"]["best_of"] = "lex"
        except lexp5.TooLarge:
            plans["lex"] = dict(plans["inf"], best_of="inf (lex too large)")
    else:
        plans["lex"] = dict(plans["inf"], best_of="P5 needs no repair")
    ex = Exec(ch)
    res = {nm: dict(cost=[], promoted=[], labels=[]) for nm in ["P7", "P5", "never"] + [f"P5r_{o}" for o in plans]}

    def add(nm, r):
        res[nm]["cost"].append(r[0])
        res[nm]["promoted"].append(bool(r[1]))
        res[nm]["labels"].append(int(r[2]))

    for w, xs in enumerate(W):
        xs = [int(v) for v in xs]
        add("P7", ex.run(p7, p7["lo"], xs, np.random.default_rng(SEED + w)))
        add("P5", ex.run(p5, p5["lo"], xs, np.random.default_rng(SEED + w)))
        add("never", (float(sum(xs)), False, 0))
        for o, pl in plans.items():
            add(f"P5r_{o}", lexp5.run_lex(ex, lex, pl, alpha, xs, SEED + w) if o == "lex" and lex is not None else ex.run_p5r(p5, pl, alpha, xs, SEED + w))
    rc, rx = ref if ref else (None, None)
    out.update(status="replayed", C0=C0, plans=plans, res=res, monotone=D.monotone, root_vertices=len(D.vx),
               P7={k: p7[k] for k in ("L", "cost", "risk_causal", "risk_iid", "secs")},
               P5={k: p5[k] for k in ("L", "cost", "risk_causal", "risk_iid", "secs")},
               stage4_match=None if ref is None else bool(max(abs(a - b) for a, b in zip(rc, res["P7"]["cost"])) < 1e-9
                                                          and abs(rx["cost"] - p7["cost"]) < 1e-9),
               peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20)
    return out


def validate(n):
    """Literal procedure: a separate sparse IID solve per alpha' on the bisection path, orders 8 and 16."""
    rows = []
    nt = sorted({r["id"] for r in map(json.loads, open(OUT)) if r["status"] == "replayed"
                 and 0 < r["plans"]["8"]["alpha_prime"] < r["alpha"]})  # datasets where the repair is not trivial
    recs = [r for r in datasets() if r["id"] in nt]
    for rec in [recs[i] for i in sorted(set(np.linspace(0, len(recs) - 1, n).astype(int)))]:
        for T, B, alpha in CONFIGS:
            ch = chain(rec, T, B)
            C0 = ch.C0()
            D = Deflation(ch, solve(ch, alpha, "iid"), alpha, C0)
            for order in (8, 16):
                pl = D.plan(order)
                if 0 < pl["alpha_prime"] < alpha:
                    r = solve(ch, pl["alpha_prime"], "iid")
                    dc, dr = r["cost"] - pl["cost_deflated"], r["risk_causal"] - D.at(pl["alpha_prime"])[1]
                    grid = [g for g, _ in p9.farey_grid(alpha, order)]
                    nx = grid[min(range(len(grid)), key=lambda i: abs(grid[i] - pl["alpha_prime"])) + 1]
                    up = solve(ch, nx, "iid")["risk_causal"] if nx < alpha - 1e-12 else D.at(alpha)[1]
                    rows.append(dict(id=rec["id"], T=T, alpha=alpha, order=order, alpha_prime=pl["alpha_prime"], d_cost=dc, d_risk=dr,
                                     next_infeasible=bool(up > alpha + TOL), feasible=bool(r["risk_causal"] <= alpha + TOL), next_risk=up))
                else:
                    rows.append(dict(id=rec["id"], T=T, alpha=alpha, order=order, alpha_prime=pl["alpha_prime"], trivial=True))
                print(rows[-1], flush=True)
    json.dump(rows, open(RES / "wp1_validation.json", "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "validate":
        validate(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
    else:
        nw = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--workers=")), 5))
        lim = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--limit=")), 10 ** 6))
        done = {(r["id"], r["T"], r["B"], r["alpha"]) for r in map(json.loads, open(OUT))} if OUT.exists() else set()
        ref = stage4_p7()
        tasks = [(r, c, ref.get((r["id"],) + c)) for c in CONFIGS for r in datasets() if (r["id"],) + c not in done][:lim]
        print(len(tasks), "tasks", flush=True)
        with mp.Pool(nw, maxtasksperchild=2) as pool, open(OUT, "a") as fh:
            for i, r in enumerate(pool.imap_unordered(one, tasks), 1):
                fh.write(json.dumps(r) + "\n")
                fh.flush()
                print(i, r["id"], r["T"], r["alpha"], r["status"], r.get("stage4_match"), flush=True)
