"""Item 3.2a: does the check have power? Counts non-trivial cells and plants errors in the DP (no w0 <= w cap; evidence state
not advanced after a loss; promotion rule ignored; wrong cap in the lattice). Each must be caught on some cells."""
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE)]
import exact_cap as X  # noqa: E402
from check_cap import inst  # noqa: E402

n = int(sys.argv[1]) if len(sys.argv) > 1 else 100
cnt = dict(cells=0, saves=0, causal_binds=0, rule_binds=0, alpha_off_lattice=0, multi_state=0, kinks=0)
caught = dict(no_cap=0, stuck_state=0, ignore_rule=0, wrong_lattice=0)
for seed in range(n):
    I = inst(seed)
    d = X.ExactDP(I)
    v = d.value()
    val = lambda **kw: X.ExactDP({**I, **kw}).value()  # noqa: E731
    nev = val(allow=set())
    every = {(z, m) for z in range(len(I["step"])) for m in range(I["B"] + 1)}
    cnt["cells"] += 1
    cnt["saves"] += v < nev
    cnt["rule_binds"] += val(allow=every) < v
    cnt["causal_binds"] += val(mode="iid") < val(mode="causal")
    cnt["alpha_off_lattice"] += I["alpha"] not in X.lattice(I["q"], I["B"])
    cnt["multi_state"] += len({z for _, _, _, z in d.W}) > 1
    cnt["kinks"] += sum(max(0, len(h) - 2) for _, h in d.rows)
    caught["no_cap"] += I["mode"] == "causal" and val(mode="iid") != v
    caught["ignore_rule"] += val(allow=every) != v
    caught["stuck_state"] += val(step=[[z, s[1]] for z, s in enumerate(I["step"])]) != v
    d.I = {**I, "q": Fr(1, 2) if I["q"] != Fr(1, 2) else Fr(1, 3)}
    caught["wrong_lattice"] += X.off_lattice(d) > 0
print(cnt)
print("planted errors changing the result on:", caught)
