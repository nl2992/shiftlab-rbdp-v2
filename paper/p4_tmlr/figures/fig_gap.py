"""Figure (appendix): RB-DP against contemporary anytime-valid tests by label budget and horizon.

(a) In-model panel (528 settings, exact): share of settings in which RB-DP is strictly cheaper than the best safe
    comparator (fit-selected over all 21 calibrated variants), against B, one line per horizon T.
(b) Held-out replay: RB-DP minus each method's fit-selected variant (mean realised cost per window; dataset-clustered
    95% bootstrap intervals), against the configuration (T, B), alpha = 0.1. Negative = RB-DP cheaper.

Sources (read live): docs/paper4_continuation/rbdp/results/phase13/{panel.jsonl, summary.json, paper_numbers.json,
stage4_summary.json, stage4.jsonl}. Asserted against summary.json / paper_numbers.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt
from style import PALETTE as P, RBDP, WIDTH, apply_style, panel_label, read_jsonl, save

R13 = RBDP / "results/phase13"
TIE, TOL = 1e-9, 1e-12

# ---- (a) in-model panel
panel = read_jsonl(R13 / "panel.jsonl")
assert len(panel) == 528, len(panel)
share = {}
for T in (16, 32):
    for B in (2, 3, 4):
        R = [r for r in panel if r["T"] == T and r["B"] == B]
        d = [min(v["cost"] for v in r["variants"].values() if v["risk_causal"] <= r["alpha"] + TOL) - r["p7_cost"] for r in R]
        assert min(d) >= -1e-9  # no comparator is cheaper than RB-DP in any setting
        share[(T, B)] = 100.0 * np.mean(np.array(d) > TIE)
S = json.loads((R13 / "summary.json").read_text())["cost"]["BEST"]
assert round(sum(share[k] * 88 / 100 for k in share)) == S["p7_cheaper"], (share, S)

# ---- (b) held-out replay
PN = json.loads((R13 / "paper_numbers.json").read_text())
S4 = json.loads((R13 / "stage4_summary.json").read_text())
cfgs = [((32, 4, 0.1), None), ((64, 6, 0.1), "(64, 6, 0.1)"), ((64, 8, 0.1), "(64, 8, 0.1)"),
        ((128, 6, 0.1), "(128, 6, 0.1)"), ((128, 8, 0.1), "(128, 8, 0.1)")]
cfgs = [c for c in cfgs if c[1] is None or c[1] in S4]
METHODS = [("HZ", "Henzi-Ziegel", P["red_strong"]), ("CR", "Choe-Ramdas", "#E08E45"),
           ("WSR", "Waudby-Smith-Ramdas", P["violet"]), ("SMT", "Sethi et al.", P["teal"]), ("ALL", "best of all", P["dark"])]
diff, lo, hi, ndat = {m: [] for m, _, _ in METHODS}, {m: [] for m, _, _ in METHODS}, {m: [] for m, _, _ in METHODS}, []
s4rows = read_jsonl(R13 / "stage4.jsonl")
for cfg, key in cfgs:
    if key is None:
        src = {m: dict(diff=PN[m]["replay_diff"], ci=PN[m]["replay_ci"]) for m, _, _ in METHODS}
        ndat.append(100)
    else:
        src = S4[key]
        n = sum(1 for r in s4rows if (r["T"], r["B"], r["alpha"]) == cfg and r["status"] == "replayed")
        assert n == src["n"], (cfg, n, src["n"])
        ndat.append(n)
    for m, _, _ in METHODS:
        diff[m].append(src[m]["diff"]); lo[m].append(src[m]["ci"][0]); hi[m].append(src[m]["ci"][1])

apply_style(8.0)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.75, 2.5), gridspec_kw=dict(width_ratios=[0.75, 1.75], wspace=0.3))
for T, col, mk in ((16, P["blue_secondary"], "s"), (32, P["blue_main"], "o")):
    a1.plot([2, 3, 4], [share[(T, B)] for B in (2, 3, 4)], marker=mk, color=col, ms=4.5, label=f"T = {T}")
a1.set_xticks([2, 3, 4]); a1.set_xlabel("label budget B"); a1.set_ylim(0, 60)
a1.set_ylabel("settings RB-DP strictly cheaper (%)")
a1.set_title("in-model, 528 settings", loc="left", fontsize=8)
a1.legend(loc="upper left", handlelength=1.6)

x = np.arange(len(cfgs))
offs = np.linspace(-0.24, 0.24, len(METHODS))
a2.axhspan(-9, 0, color=P["green_1"], alpha=0.35, lw=0, zorder=0)
a2.text(0.985, 0.03, "RB-DP cheaper", transform=a2.transAxes, fontsize=7, style="italic", color="#3E5A2A", ha="right")
for i_ in range(1, len(cfgs)):
    a2.axvline(i_ - 0.5, color="white", lw=2, zorder=0.5)
for (m, lab, col), dx, mk in zip(METHODS, offs, "osD^P"):
    d, l, h = np.array(diff[m]), np.array(lo[m]), np.array(hi[m])
    a2.errorbar(x + dx, d, yerr=[d - l, h - d], fmt=mk, color=col, ms=3.8, capsize=1.6, lw=1.1, zorder=3,
                mfc=col if m == "ALL" else "white", label=lab)
a2.axhline(0, color=P["grey"], lw=0.8, ls=":")
a2.set_xticks(x)
a2.set_xticklabels([f"T={c[0][0]}\nB={c[0][1]}\n({n})" for c, n in zip(cfgs, ndat)], fontsize=7)
a2.set_ylabel("RB-DP $-$ method (cost per window)")
a2.set_title("held-out replay, $\\alpha$ = 0.1 (datasets)", loc="left", fontsize=8)
a2.set_ylim(-3.6, 0.75); a2.set_xlim(-0.5, len(cfgs) - 0.5)
a2.legend(loc="lower left", fontsize=7, ncol=1, handletextpad=0.3, labelspacing=0.25, borderaxespad=0.1)

panel_label(a1, "a", dx=-0.42, dy=1.08); panel_label(a2, "b", dx=-0.16, dy=1.08)
save(fig, "gap")
print("wrote fig_gap:", {k: round(v, 1) for k, v in share.items()}, ndat)
