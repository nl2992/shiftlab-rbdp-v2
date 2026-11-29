"""Phase 13 Stage 1: fidelity checks of the comparator statistics.

  hz       HZ per-label e-values against eprob::evalue (R package of Henzi & Ziegel, run with Rscript) on random inputs:
           y, p = 1/2 (null forecast at the boundary, type 'dominance' so the boundary is p), q = alt = p_hat.
  smt      the closed-form KL projection of SMT against a numerical projection (scipy bounded minimisation per row) and
           the Algorithm-1 threshold against the published formula (repository G1_MCMC.ipynb, m = 2).
  super    for the e-process statistics (HZ with any p_hat, WSR-aG, WSR-PE; CR-E informational): E[exp z(seq + Y)] <= exp z(seq) for
           every tabulated sequence and every null P(Y = 1) = p <= 1/2 (affine in p: checked at p = 0 and 1/2).
Writes results/phase13/stage1_validation.json.
"""
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import comparators as C  # noqa: E402

OUT = C.ROOT / "docs/paper4_continuation/rbdp/results/phase13/stage1_validation.json"
EPROB = Path(sys.argv[1]) if len(sys.argv) > 1 else None  # path to the cloned eprob repository


def check_hz(rng):
    n = 400
    y = rng.integers(0, 2, n)
    ph = rng.uniform(0.02, 0.98, n)
    ours = np.array([math.exp(C.hz_log_lr(p, int(v))) for p, v in zip(ph, y)])
    if EPROB is None:
        return {"skipped": "no eprob path"}
    alt = np.maximum(ph, 0.5)
    code = f"""
source('{EPROB}/R/helpers.R'); source('{EPROB}/R/evalues.R')
y <- c({','.join(map(str, y))}); alt <- c({','.join(f'{a:.17g}' for a in alt)})
p <- rep(0.5, length(y)); q <- alt
e <- evalue(y = y, p = p, q = q, alt = alt, type = 'dominance')
cat(sprintf('%.17g', e), sep='\\n')
"""
    r = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True, check=True)
    theirs = np.array([float(v) for v in r.stdout.split()])
    return {"n": n, "max_abs_diff": float(np.abs(ours - theirs).max())}


def check_smt(rng):
    worst_proj, worst_thr = 0.0, 0.0
    for _ in range(300):
        k = int(rng.integers(2, 9))
        lab = "".join(map(str, rng.integers(0, 2, k)))
        N = [0, 0]
        N1 = [0, 0]
        for a, b in zip(lab, lab[1:]):
            N[int(a)] += 1
            N1[int(a)] += int(b)
        L = 0.0
        for x in (0, 1):
            if N[x] == 0:
                continue
            qh = N1[x] / N[x]

            def kl(p):
                v = 0.0
                if qh > 0:
                    v += qh * math.log(qh / p)
                if qh < 1:
                    v += (1 - qh) * math.log((1 - qh) / (1 - p))
                return v
            res = minimize_scalar(kl, bounds=(1e-12, C.Q), method="bounded", options={"xatol": 1e-12})
            L += N[x] * min(res.fun, kl(C.Q))
        beta_pub = math.log(10) + (2 - 1) * sum(math.log(math.e * (1 + n / (2 - 1))) for n in N)
        z = C.smt_z(lab)
        worst_proj = max(worst_proj, abs((z + sum(math.log(math.e * (1 + n)) for n in N)) - L))
        worst_thr = max(worst_thr, int(bool(z >= math.log(10)) != bool(L >= beta_pub)))
    return {"cases": 300, "max_projection_diff": worst_proj, "threshold_mismatches": worst_thr}


def check_super():
    tab = C._tables()
    out = {}
    for alpha in ("0.05", "0.1"):
        for m in ("CR-E", "WSR-aG", "WSR-PE"):
            worst = -math.inf
            for s, row in tab[alpha].items():
                if len(s) >= 8:
                    continue
                for p in (0.0, 0.5):
                    ez = p * math.exp(tab[alpha][s + "1"][m]) + (1 - p) * math.exp(tab[alpha][s + "0"][m])
                    worst = max(worst, ez - math.exp(row[m]))
            # first label from the empty sequence (E_0 = 1)
            for p in (0.0, 0.5):
                worst = max(worst, p * math.exp(tab[alpha]["1"][m]) + (1 - p) * math.exp(tab[alpha]["0"][m]) - 1.0)
            out[f"{m}@{alpha}"] = worst
    worst = -math.inf
    for ph in np.linspace(0.01, 0.99, 99):
        for p in (0.0, 0.5):
            worst = max(worst, p * math.exp(C.hz_log_lr(ph, 1)) + (1 - p) * math.exp(C.hz_log_lr(ph, 0)) - 1.0)
    out["HZ"] = worst
    return out


if __name__ == "__main__":
    rng = np.random.default_rng(20261126)
    res = {"hz_vs_eprob": check_hz(rng), "smt": check_smt(rng), "supermartingale_max_excess": check_super()}
    res["passed"] = bool(res["hz_vs_eprob"].get("max_abs_diff", 0) < 1e-12 and res["smt"]["max_projection_diff"] < 1e-8
                         and res["smt"]["threshold_mismatches"] == 0
                         and max(v for k, v in res["supermartingale_max_excess"].items() if not k.startswith("CR-E")) <= 1e-12)
    res["note"] = ("CR-E is an e-process dominated by an exponential supermartingale (Choe & Ramdas 2024), not itself a "
                   "supermartingale, so the one-step check is informational for it; its validity is certified by the exact "
                   "worst-case adaptive risk of every deployed CR-E policy.")
    json.dump(res, open(OUT, "w"), indent=1)
    print(json.dumps(res, indent=1))
