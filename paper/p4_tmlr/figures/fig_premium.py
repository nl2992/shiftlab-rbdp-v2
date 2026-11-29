"""Figure 2: relative premium rho_Gamma(T) by label budget B, three anti-persistent chains.

Source: docs/paper4_continuation/rbdp/results/e2e3_fast_cells.jsonl (lattice solver, n_beta = 401,
alpha = 1/10, e = 1/10, c = k = 0, d = 1). Values asserted against Table 2 of the paper.
"""
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from style import PALETTE as P, RBDP, apply_style, panel_label, read_jsonl, save

rows = [r for r in read_jsonl(RBDP / "results/e2e3_fast_cells.jsonl")
        if r.get("kind") == "E3" and r.get("e") == "1/10" and r.get("n_beta") == 401]
curves = defaultdict(dict)
for r in rows:
    curves[(r["t"], r["B"])][r["T"]] = r["rho_Gamma"]

# Check against the paper's Table 2 (largest horizon run).
TABLE2 = {("2/3", 1): 0.3333, ("2/3", 6): 0.1404, ("3/4", 3): 0.1000, ("3/4", 6): 0.3034,
          ("9/10", 2): 0.0526, ("9/10", 6): 0.2762, ("3/4", 7): 0.3680}
for key, val in TABLE2.items():
    T_last = 200 if key[0] == "3/4" and key[1] <= 5 else 100
    T_last = max(T for T in curves[key] if T <= T_last)
    assert abs(curves[key][T_last] - val) < 6e-5, (key, T_last, curves[key][T_last], val)

cmap = LinearSegmentedColormap.from_list("b", ["#9CC3E6", P["blue_secondary"], P["blue_main"], "#0A2A52"])
MK = {1: "o", 2: "s", 3: "^", 4: "D", 5: "v", 6: "P", 7: "X", 8: "*"}
XL, XMAX = 250, 620  # labels start / axis end (data end at T = 200)
SEP = 0.058          # label separation in data units (> one 7 pt line)
apply_style(8.0, axes_linewidth=1.0)
fig, axes = plt.subplots(1, 3, figsize=(6.75, 1.95), sharey=True, gridspec_kw=dict(wspace=0.10))
for i, t in enumerate(("2/3", "3/4", "9/10")):
    ax = axes[i]
    r = 2 * eval(t) - 1
    # Theorem 3 limits for B = 1 and B = 2 (d = 1); asserted against the computed curves at the largest horizon
    for B, lim in ((1, (1 - r) / 2), (2, (1 - r) / (3 + r))):
        assert abs(curves[(t, B)][max(curves[(t, B)])] - lim) < 2e-4, (t, B, lim)
        ax.axhline(lim, color=P["red_strong"], lw=0.8, ls=(0, (4, 2)), zorder=1, xmax=0.76,
                   label="Theorem 3 limit ($B=1,2$)" if B == 1 and i == 0 else None)
    ends = []
    for B in sorted(B for (tt, B) in curves if tt == t):
        T = sorted(curves[(t, B)]); y = [curves[(t, B)][x] for x in T]
        col = cmap((B - 1) / 7)
        ax.plot(T, y, color=col, lw=1.5, marker=MK[B], ms=3.0 if B < 8 else 4.2, mec="white", mew=0.35, zorder=2 + B)
        ends.append([y[-1], T[-1], B, col])
    ends.sort()
    ly = [e[0] for e in ends]
    for _ in range(200):  # symmetric spreading, so labels stay next to their curves
        for j in range(1, len(ly)):
            d = SEP - (ly[j] - ly[j - 1])
            if d > 1e-9:
                ly[j] += d / 2; ly[j - 1] -= d / 2
        if ly[0] < 0.02:
            ly[0] = 0.02
    for (yv, Tl, B, col), yl in zip(ends, ly):
        ax.plot([Tl * 1.12, XL / 1.08], [yv, yl], color=col, lw=0.6, clip_on=False)
        ax.text(XL, yl, f"$B={B}$", fontsize=7, color=col if B > 2 else P["blue_secondary"], va="center")
    ax.set_xscale("log"); ax.set_xlim(3.5, XMAX); ax.set_ylim(0, 0.66)
    ax.set_xticks([4, 16, 64, 200]); ax.set_xticklabels(["4", "16", "64", "200"]); ax.minorticks_off()
    ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.set_title(f"$\\eta={t}$  ($r={r:.2g}$)", loc="left", fontsize=8, pad=3)
    panel_label(ax, "abc"[i], dx=-0.2 if i == 0 else -0.09, dy=1.02)
    ax.set_xlabel("horizon $T$ (log scale)", labelpad=2)
    if i:
        ax.tick_params(axis="y", left=False); ax.spines["left"].set_visible(False)
axes[0].set_ylabel("relative premium $\\rho_\\Gamma$")
axes[0].legend(loc="upper left", fontsize=7, handlelength=2.0, borderaxespad=0.1)
save(fig, "premium")
print("wrote fig_premium;", len(rows), "cells")
