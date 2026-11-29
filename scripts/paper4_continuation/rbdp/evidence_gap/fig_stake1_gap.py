"""Figure: RB-DP's advantage over the best calibrated stake-1 e-process gate against the label budget.

(a) value-of-information gap (units of one round's loss, log scale); dotted: alpha g r / (2 (1 + r)), the exact
    long-horizon gap at B <= 2. (b) the same gap as a share of RB-DP's value of information.
Source: results/evidence_gap/stake1_sweep.jsonl (stake1_sweep.py). Writes fig_stake1_gap.{pdf,png} beside it.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "paper/p4_tmlr/figures"))
import matplotlib.pyplot as plt  # noqa: E402
from style import PALETTE as P, WIDTH, apply_style, panel_label, read_jsonl  # noqa: E402

RES = ROOT / "docs/paper4_continuation/rbdp/results/evidence_gap"
rows = read_jsonl(RES / "stake1_sweep.jsonl")
CHAINS = [("2/3", 1 / 3, P["blue_main"], "o"), ("3/4", 0.5, P["red_strong"], "s"), ("9/10", 0.8, P["teal"], "^")]

apply_style(8.0)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(WIDTH, 2.5), gridspec_kw=dict(wspace=0.3))
for eta, r, col, mk in CHAINS:
    floor = 0.1 * 0.64 * r / (2 * (1 + r))
    for T, ls, alpha in ((100, "-", 1.0), (32, "--", 0.6)):
        R = sorted((x for x in rows if x["eta"] == eta and x["T"] == T), key=lambda x: x["B"])
        assert len(R) == 10 and min(x["gap"] for x in R) > floor - 1e-4  # never below the B <= 2 value
        Bs = [x["B"] for x in R]
        kw = dict(color=col, ls=ls, alpha=alpha, marker=mk if T == 100 else None, ms=4, lw=1.6 if T == 100 else 1.1)
        a1.plot(Bs, [x["gap"] for x in R], label=f"$\\eta$ = {eta}" if T == 100 else None, **kw)
        a2.plot(Bs, [100 * x["share_lost"] for x in R], **kw)
    a1.axhline(floor, color=col, lw=0.8, ls=":")
for T, ls in ((100, "-"), (32, "--")):
    a1.plot([], [], color=P["grey"], ls=ls, lw=1.2, label=f"T = {T}")
a1.set_yscale("log")
a1.set_ylabel("RB-DP advantage in value")
a2.set_ylabel("share of RB-DP's value (%)")
a2.set_ylim(0, 55)
for a in (a1, a2):
    a.set_xticks([1, 2, 4, 6, 8, 10, 12, 16])
    a.set_xlabel("label budget B")
a1.legend(loc="upper left", handlelength=1.8, fontsize=7)
panel_label(a1, "a", dx=-0.2, dy=1.03)
panel_label(a2, "b", dx=-0.17, dy=1.03)
OUT = ROOT / "paper/p4_tmlr/figures" if "--paper" in sys.argv else RES  # --paper once the manuscript uses it
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"fig_stake1_gap.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.1)
print("wrote", RES / "fig_stake1_gap.png")
