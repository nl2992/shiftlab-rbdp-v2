"""Motivating figure (Section 2): worst-case risk of two one-label gates under fair coins and under the adaptive null.

Conceptual, no data: the four values are the ones derived in the text ("Why the adaptive null bites", cap q = 1/2),
recomputed here as the supremum over p in {0, q} of the promotion probability.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt
from style import PALETTE as P, apply_style, save

q = 0.5
win = {"iid": q, "adaptive": max(p for p in (0, q))}            # promote if Y = 1: probability p
loss = {"iid": 1 - q, "adaptive": max(1 - p for p in (0, q))}   # promote if Y = 0: probability 1 - p
assert win == {"iid": 0.5, "adaptive": 0.5} and loss == {"iid": 0.5, "adaptive": 1.0}

apply_style(8.0, axes_linewidth=1.0)
fig, ax = plt.subplots(figsize=(3.2, 1.45))
H = 0.74
rows = [("Gate 1: promote if $Y=1$", win, 4.35), ("Gate 2: promote if $Y=0$", loss, 1.55)]
for title, v, y in rows:
    bad = v["adaptive"] > q
    col = P["red_strong"] if bad else P["blue_main"]
    ax.text(0.0, y + 0.62, title, ha="left", va="bottom", fontsize=8, fontweight="bold", color=P["dark"])
    for yy, val, fc, name in ((y, v["iid"], P["neutral"], "fair coins"), (y - H - 0.12, v["adaptive"], col, "adaptive null")):
        ax.barh(yy, val, height=H, color=fc, edgecolor="black", lw=0.8)
        ax.text(-0.025, yy, name, ha="right", va="center", fontsize=7.5)
        ax.text(val + 0.02, yy, "1" if val == 1 else "1/2", va="center", fontsize=8,
                fontweight="bold" if fc == col else "normal", color=col if fc == col else P["dark"])
    ax.text(0.02, y - H - 0.12, "$p=0$ makes $Y=0$ certain" if bad else "$p\\leq 1/2$: no gain", va="center",
            fontsize=7.5, color="white", fontweight="bold")
ax.set_xlim(0, 1.1); ax.set_ylim(0.1, 5.75)
for s in ("left", "bottom"):
    ax.spines[s].set_visible(False)
ax.set_xticks([]); ax.set_yticks([])
ax.set_xlabel("worst-case probability of promoting", labelpad=2, fontsize=8)
save(fig, "bites", pad=0.06)
