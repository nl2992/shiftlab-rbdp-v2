"""Figure 1 (teaser): composed schematic.  (a) the promotion problem, (b) RB-DP solver, (c) a real value landscape with a
real policy rollout.  Run:  PYTHONPATH=src ../../../.venv/bin/python compose_overview.py
Every number comes from the solver (overview_assets) or phase10_baselines/tally.json and is asserted below.
"""
import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import overview_assets as OA
import lattice_data as LD
from svgkit import Svg, C, MONO, SERIF

HERE = Path(__file__).resolve().parent
BUILD = HERE / "_build"
BUILD.mkdir(exist_ok=True)

# ---------------------------------------------------------------- data (all asserted)
L = OA.landscape()
seed, steps = OA.pick_rollout(L)
T, B, ALPHA = LD.T, LD.B, 0.1
assert L["solver"].cfg.T == T and L["solver"].cfg.B == B and abs(L["solver"].cfg.alpha - ALPHA) < 1e-12
assert len(steps) == T and sum(r["query"] for r in steps) == B  # whole horizon seen, all B labels bought
lab = [("0" if r["y"] == 0 else "1") if r["query"] else "?" for r in steps]
gap = L["Wi"] - L["Wc"]
GAP_MAX = float(gap.max())
assert GAP_MAX > 0
tal = OA.tally()
mr = tal["max_ratio"]
N_SET, N_CHAIN, N_IIDBREAK = tal["settings"], tal["chains"], tal["iid_break_datasets"]
assert tal["dearer"] == 0 and tal["cheaper"] + tal["tie"] == N_SET == 12 * N_CHAIN
UNSAFE = {p: mr[p] for p in ("P3", "P4", "P5")}
SAFE = {p: mr[p] for p in ("P1", "P2", "P6", "P7")}
assert all(v > 1 + 1e-9 for v in UNSAFE.values()) and all(v <= 1 + 1e-9 for v in SAFE.values())
WORST = max(UNSAFE.values())
assert WORST == int(WORST)
# the number of chains must agree with the paper's ORDER (the figure fails loudly if the ledger and tally drift apart)
sys.path.insert(0, str(HERE.parent))
import make_tables as MT
assert N_CHAIN == len(MT.ORDER), (N_CHAIN, len(MT.ORDER))

# ---------------------------------------------------------------- 3D asset
land_png = BUILD / "landscape.png"
anch, (zmin, zmax) = OA.render_landscape(land_png, L, steps, dpi=600, elev=30, azim=-68)
im = Image.open(land_png)
bb = im.getchannel("A").point(lambda a: 255 if a > 8 else 0).getbbox()
im.crop(bb).save(BUILD / "landscape_crop.png", optimize=True)
W0, H0 = im.size
cw, ch = bb[2] - bb[0], bb[3] - bb[1]


def to_img(pt):  # fraction of the full render -> fraction of the cropped image
    return ((pt[0] * W0 - bb[0]) / cw, (pt[1] * H0 - bb[1]) / ch)


# ---------------------------------------------------------------- canvas: one row, printed at full text width (1 unit = 0.78 pt)
W, H = 624, 212
S = Svg(W, H)
INK = C["ink"]
GT = "#3F3F3F"
segs = [("t", C["butter"]), ("β", C["blue"]), ("n", C["sage"]), ("w", C["pink"])]
fill_y = {"0": C["pink"], "1": C["blue"], "?": C["grey"]}

# ================================================================= (a) the promotion problem
S.text(0, 13, "a", size=14, weight="bold")
S.text(15, 12.5, "Promotion problem", size=11, weight="bold", fill=GT)
for k in range(3):
    S.rect(2 + k * 2.5, 52 + k * 2.5, 22, 28, fill="#FFFFFF", stroke=INK, sw=0.9, rx=3, shadow=(k == 2))
S.text(18, 75, "<i>x<sub>t</sub></i>", size=10.5, anchor="middle")
S.trapezoid(42, 30, 44, 28, C["pink"], letter="<i>f</i><sub>0</sub>", size=12)
S.trapezoid(42, 82, 44, 28, C["blue"], letter="<i>f</i><sub>1</sub>", size=12)
S.text(64, 25, "incumbent", size=9.6, weight="bold", fill=C["dred"], anchor="middle")
S.text(64, 123, "challenger", size=9.6, weight="bold", fill=C["dblue"], anchor="middle")
S.arrow([(30, 64), (35, 64), (35, 44), (41, 44)], sw=0.9)
S.arrow([(30, 74), (35, 74), (35, 96), (41, 96)], sw=0.9)
S.arrow([(87, 44), (95, 44)], sw=0.9)
S.arrow([(87, 96), (95, 96)], sw=0.9)
agree = {2, 5}
pred = [(1, 0, 1, 0, 0, 1, 0), (0, 1, 1, 1, 1, 1, 1)]
fc = {0: C["pink"], 1: C["blue"]}
for k in range(7):
    cx = 104 + k * 14
    on = k not in agree
    for rr, yy in ((0, 44), (1, 96)):
        S.circle(cx, yy, 4.8, fill=fc[pred[rr][k]], stroke=INK, sw=0.8, opacity=1 if on else 0.3)
    S.path("M%g,51 L%g,62" % (cx, cx), stroke=INK if on else "#B5B5B5", sw=0.8, dash=None if on else "2 2")
    S.path("M%g,78 L%g,89" % (cx, cx), stroke=INK if on else "#B5B5B5", sw=0.8, dash=None if on else "2 2")
    S.text(cx, 74, "≠" if on else "=", size=11, anchor="middle", fill=C["dred"] if on else "#B0B0B0", weight="bold" if on else "normal")
S.text(146, 25, "rounds", size=9.6, weight="bold", fill=GT, anchor="middle")
S.arrow([(146, 106), (146, 137)], sw=1.4, col="#3F3F3F")
S.text(141, 123, "keep ≠", size=9.6, fill=GT, anchor="end")
SX, SW, SY = 66, 19, 160
S.text(SX - 5, SY + 15.5, "Y =", size=10.5, family=MONO, weight="bold", anchor="end")
S.tokens(SX, SY, lab, SW, 22, [fill_y[s_] for s_ in lab], size=11)
for k, s_ in enumerate(steps):
    if s_["query"]:
        S.circle(SX + (k + .5) * SW, SY - 10, 6.5, fill="#FCEFC7", stroke="#B8892B", sw=1.4)
S.text(SX - 5, SY - 6.5, "<i>B</i> = %d labels" % B, size=9.8, weight="bold", fill="#7A5A12", anchor="end")
S.text(SX + 6 * SW, SY + 35, "? = not queried", size=9.6, fill="#5F5F5F", anchor="end")
S.arrow([(SX + 6 * SW + 3, SY + 11), (206, SY + 11), (206, 72), (221, 72)], sw=1.6, col="#3F3F3F")

# ================================================================= (b) RB-DP
S.text(207, 13, "b", size=14, weight="bold")
S.group_box(214, 20, 228, 186, "RB-DP (exact)", C["dblue"], tx=274, dash="7 4", rx=10)
S.text(224, 45, "Belief filter", size=10, weight="bold", fill=C["dsage"])
c0, c1 = (238, 84), (284, 84)
S.sphere(*c0, 13, "#E9A6A1"); S.sphere(*c1, 13, "#5B93D0")
S.text(c0[0], c0[1] + 3.4, "<i>S</i>=0", size=9.4, anchor="middle")
S.text(c1[0], c1[1] + 3.4, "<i>S</i>=1", size=9.4, anchor="middle", fill="#FFFFFF")
S.curve((c0[0] + 7, c0[1] - 12), (c1[0] - 7, c1[1] - 12), 8, sw=1)
S.curve((c1[0] - 7, c1[1] + 12), (c0[0] + 7, c0[1] + 12), 8, sw=1)
S.text(261, 61, "<i>η</i><sub>01</sub>", size=9.8, anchor="middle")
S.text(261, 116, "<i>η</i><sub>10</sub>", size=9.8, anchor="middle")
S.text(261, 133, "β = P(<i>S</i>=1 | labels)", size=9.6, fill="#5F5F5F", anchor="middle")
S.text(314, 45, "State", size=10, weight="bold", fill=C["dlav"])
for k, (lb, col) in enumerate(segs):
    S.rect(316, 53 + k * 18, 13, 18, fill=col, stroke=INK, sw=0.9)
    S.text(333, 66 + k * 18, lb, size=11, family=SERIF, style="italic")
S.block_arrow(299, 89, 312, 16, C["blue2"])
S.block_arrow(342, 89, 355, 16, C["blue2"])
S.text(354, 45, "Bellman split", size=10, weight="bold", fill=C["dblue"])
rx, ry = 392, 68
S.circle(rx, ry, 7, fill="#4D4D4D", stroke=INK, sw=0.9)
S.text(rx - 11, ry + 1, "<i>w</i>′", size=10.5, anchor="end")
S.text(rx + 10, ry + 1, "<i>p</i>∈{0,½}", size=9.4, weight="bold", fill=C["dred"])
ch0, ch1 = (374, 108), (410, 108)
S.arrow([(rx - 3, ry + 7), (ch0[0] + 2, ch0[1] - 9)], sw=1)
S.arrow([(rx + 3, ry + 7), (ch1[0] - 2, ch1[1] - 9)], sw=1)
for (xx, yy), lb, col in ((ch0, "0", C["pink"]), (ch1, "1", C["blue"])):
    S.rect(xx - 8, yy - 8, 16, 16, fill=col, stroke=INK, sw=0.9)
    S.text(xx, yy + 4, lb, size=10.5, anchor="middle", family=MONO, weight="bold")
S.text(ch0[0] - 11, ch0[1] + 4, "<i>w</i><sub>0</sub>", size=10.5, anchor="end")
S.text(ch1[0] + 10, ch1[1] + 4, "<i>w</i><sub>1</sub>", size=10.5)
S.rect(352, 122, 74, 30, fill="#FBE9E7", rx=6)
S.text(389, 135, "cap <i>w</i><sub>0</sub> ≤ <i>w</i>′", size=10.5, weight="bold", fill="#8B1E1E", anchor="middle")
S.text(389, 147.5, "adaptive only", size=9.6, fill="#8B1E1E", style="italic", anchor="middle")
S.arrow([(389, 153), (389, 180), (345, 180)], sw=1.6, col="#3F3F3F")
S.text(224, 166, "Policy", size=10, weight="bold", fill=C["dlav"])
ly, lx, vx, ux = 180, 262, 296, 330
S.path("M240,%g L342,%g" % (ly, ly), stroke=INK, sw=1.1)
S.rect(lx, ly - 3.5, ux - lx, 7, fill=C["blue_main"], opacity=0.5)
for xx, lb, colr in ((lx, "<i>L</i>", C["blue_main"]), (vx, "<i>V</i><sup>★</sup>", INK), (ux, "<i>U</i>", C["blue_main"])):
    S.circle(xx, ly, 3.6, fill=colr, stroke=INK, sw=0.9)
    S.text(xx, ly - 7, lb, size=10.5, anchor="middle")
S.text(vx, ly + 16, "certified bounds", size=9.6, fill="#5F5F5F", anchor="middle")

# ================================================================= (c) landscape
S.text(451, 13, "c", size=14, weight="bold")
S.text(465, 12.5, "Value of information", size=11, weight="bold", fill=C["dblue"])
IW = 140
IH = IW * ch / cw
IX, IY = 451, 34
px = lambda q_: (IX + q_[0] * IW, IY + q_[1] * IH)
Zs = [px(to_img(q_)) for q_ in anch["traj"]]
S.image(IX, IY, IW, IH, BUILD / "landscape_crop.png")
GREEN = "#2E6B2E"
# rollout: s1 -> s2 -> s3 as arrows; from s3 on the risk budget is spent, so s4..s6 sit on the w = 0 edge
assert all(abs(r_["w"]) < 1e-12 for r_ in steps[2:]) and all(r_["w"] > 0 for r_ in steps[:2])
for a_, b_ in ((0, 1), (1, 2)):
    p0, p1 = np.array(Zs[a_]), np.array(Zs[b_])
    u = (p1 - p0) / np.linalg.norm(p1 - p0)
    q0, q1 = p0 + 4 * u, p1 - 5 * u
    S.path("M%.1f,%.1f L%.1f,%.1f" % (*q0, *q1), stroke="#FFFFFF", sw=4.2, opacity=0.95)
    S.arrow([tuple(q0), tuple(q1)], sw=1.7, col=GREEN)
for k, (zx, zy) in enumerate(Zs):
    S.circle(zx, zy, 3.3, fill="#8CC084" if k < 2 else "#DDF3DE", stroke=GREEN, sw=1.1)
halo = 'stroke="#FFFFFF" stroke-width="2.6" paint-order="stroke" stroke-linejoin="round"'
for k, (dx, dy, an) in {0: (-5, -5, "end"), 1: (6, 3, "start")}.items():
    S.text(Zs[k][0] + dx, Zs[k][1] + dy, "<i>s</i><sub>%d</sub>" % (k + 1), size=10.5, fill=GREEN, anchor=an, weight="bold", extra=halo)
ex = np.array(Zs[2:])
S.text(float(ex[:, 0].min()) - 2, float(ex[:, 1].max()) + 17, "<i>s</i><sub>3</sub> to <i>s</i><sub>6</sub>: budget spent (<i>w</i> = 0)", size=9.8, fill=GREEN, weight="bold")
ia, aa = px(to_img(anch["iid_b1"])), px(to_img(anch["ad_b1"]))
LXr = IX + IW - 4
S.text(W - 1, IY + 16, "i.i.d. null", size=9.8, weight="bold", fill=C["red"], anchor="end")
S.text(W - 1, aa[1] + 14, "adaptive", size=9.8, weight="bold", fill="#3775BA", anchor="end")
# axes glyph
o = np.array(px(to_img(anch["corner_b0w0"])))
ox, oy = W - 26, 198
for tgt, lbl in ((anch["corner_b1w0"], "β"), (anch["corner_b0w1"], "<i>w</i>")):
    d_ = np.array(px(to_img(tgt))) - o
    d_ = d_ / np.linalg.norm(d_) * 17
    S.arrow([(ox, oy), (ox + d_[0], oy + d_[1])], sw=1.0)
    S.text(ox + d_[0] * 1.35 - 3, oy + d_[1] * 1.35 + 3, lbl, size=10, family=SERIF, style="italic", fill=GT)
S.arrow([(ox, oy), (ox, oy - 19)], sw=1.0)
S.text(ox - 4, oy - 14, "VOI", size=9.6, fill=GT, anchor="end")
print("IH", IH, "Zs", [(round(a), round(b)) for a, b in Zs], "ia", ia, "aa", aa)

S.save(HERE / "fig_overview")
print("seed", seed, "labels", lab, "gap max", round(GAP_MAX, 3), "worst", WORST, N_SET, tal["cheaper"], tal["tie"], N_CHAIN, N_IIDBREAK)
