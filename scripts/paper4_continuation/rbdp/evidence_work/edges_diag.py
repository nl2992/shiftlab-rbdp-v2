"""3.2c: at each differing node, the cost and exact risk of every alternative the two policies choose, and the collision behind it."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import edges as D
import builtins
for fam, want in (("F", 32), ("X", 3), ("X", 36), ("X", 44)):
    cid, kw, rule, al = next(c for c in D.cells(fam) if c[0] == want)
    cfg = D.RBDPConfig(**kw, lattice_exact=True, compute_lower=False)
    D.keys(12)
    s = D.E.EvidenceSolver(cfg, rule)
    s._build_post()
    s._run_dp()
    lo = s.root_indices()[0]
    ev12, u12 = D.evaluate(s, lo, 12)
    evx, ux = D.evaluate(s, lo, None)
    seen = set()

    def rec(t, n, j, b, z):
        if t > s.cfg.T or (t, n, j, b, z) in seen:
            return
        seen.add((t, n, j, b, z))
        D.keys(None)
        d, va, vb, acts = D.dec_at(evx, s, t, n, j, b, z)
        D.keys(12)
        e = D.dec_at(ev12, s, t, n, j, b, z)
        if (va, vb, acts) != e[1:]:
            D.keys(None)
            cx = evx.pre_z(t, n, j, b, z)
            D.keys(12)
            c12 = ev12.pre_z(t, n, j, b, z)
            print(fam, want, dict(t=t, n=n, j=j, b=b), "exact", (va, vb, acts), "keys12", e[1:], "cost %.17g vs %.17g (diff %.1e) risk %s vs %s" % (cx[0], c12[0], c12[0] - cx[0], cx[1:3], c12[1:3]))
        D.keys(None)
        m = d["mp"]
        for v, a, i0 in acts:
            if a == "Q":
                rec(t + 1, n - 1, i0, float(m.b0[0]), s.rule.step(z, 0))
                rec(t + 1, n - 1, min(s.N, 2 * v - i0), float(m.b1[0]), s.rule.step(z, 1))
            elif a == "W":
                rec(t + 1, n, v, float(m.bn[0]), z)

    rec(1, s.cfg.B, lo, float(s.beta1), s.rule.init)
