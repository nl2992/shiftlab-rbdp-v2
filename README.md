# Safe Model Promotion against Adaptive Nulls: Exact Risk-Budget Dynamic Programming

Code, proofs, results and manuscript for **RB-DP**, an exact solver for deciding when to replace a deployed model with a challenger under a small label budget.

[![tests](https://github.com/nl2992/shiftlab-rbdp-v2/actions/workflows/ci.yml/badge.svg)](https://github.com/nl2992/shiftlab-rbdp-v2/actions/workflows/ci.yml)

**Paper:** [`paper/p4_tmlr/main.pdf`](paper/p4_tmlr/main.pdf) (ICML format; the folder keeps the name of an earlier draft)

**Status:** submission checklist with pass/fail state in [`docs/paper4_continuation/rbdp/FINALISATION_CHECKLIST.md`](docs/paper4_continuation/rbdp/FINALISATION_CHECKLIST.md).

![Overview of RB-DP](paper/p4_tmlr/figures/fig_overview.png)

## The problem

A team buys a few labels on the rounds where the deployed model and a challenger disagree, then decides whether to promote the challenger. A challenger that is no better must be promoted with probability at most α.

The usual i.i.d. null treats each disagreement as a fair coin. Under drift, the challenger can be ahead for a while and then behind. We control risk under the **adaptive null** instead: the challenger's win probability may depend on the history in any way, but never exceeds 1/2.

## Main results

- **Exact reduction.** For one-round label delay and a hidden-Markov alternative with finitely many regimes, the problem is a dynamic programme on time, belief, remaining labels and a risk budget. It differs from the i.i.d. programme by one constraint.
- **Finite risk lattice.** The value is piecewise linear in the risk budget, with breakpoints on a finite lattice. A finite risk grid is exact, and belief interpolation has certified bounds.
- **I.i.d. calibration is unsafe.** Worst-case adaptive risk reaches 4α on synthetic chains and 8α on real sequences.
- **The price of safety persists.** The premium settles at 0.05 to 0.40 of the value of information at long horizons.
- **Real sequences.** On models fitted to 44 sequences from four domains (528 settings), RB-DP stays within the adaptive budget and costs no more than any of seven causal-safe baselines. I.i.d.-calibrated policies break the budget on 40 of them.
- **Held-out replay.** On 100 promotion datasets at 32 rounds, RB-DP matches the best safe baseline. At 128 rounds and six labels its mean cost is 1.09% below the best fit-selected contemporary anytime-valid test (95% CI 0.13% to 2.20%). Pooled over the seven longer-horizon configurations, one dataset-clustered test gives 0.48% lower cost (95% CI 0.15% to 0.87%, p = 0.003), and RB-DP is cheaper in all seven.
- **Evidence before promotion.** Requiring one label before any promotion keeps the programme exact and changes held-out cost by at most 0.04%.

The exact results are for label delay 1. For delay 2 there is an upper-bound solver only.

## Install

Requires Python 3.11 or later.

```bash
git clone https://github.com/nl2992/shiftlab-rbdp-v2.git
cd shiftlab-rbdp-v2
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest -q          # 178 tests, a few minutes
```

## Quick start

Solve one anti-persistent chain under both nulls:

```python
from shiftlab.paper4.risk_budget_dp_fast import RBDPConfig, solve

cell = dict(T=16, B=3, t01=0.75, t10=0.75, e0=0.1, e1=0.9, alpha=0.1, lattice_exact=True)
causal = solve(RBDPConfig(**cell, mode="causal"))
iid = solve(RBDPConfig(**cell, mode="iid"))

print(f"RB-DP:          cost {causal['U']:.4f}, adaptive risk {causal['risk_causal']:.2f}")
print(f"i.i.d.-optimal: cost {iid['U']:.4f}, adaptive risk {iid['risk_causal']:.2f}")
print(f"relative premium {(causal['U'] - iid['U']) / (iid['C0'] - iid['U']):.4f}")
```

```text
RB-DP:          cost 7.9070, adaptive risk 0.10
i.i.d.-optimal: cost 7.8945, adaptive risk 0.20
relative premium 0.1188
```

The i.i.d.-optimal plan looks cheaper because it spends twice the allowed adaptive risk. In the output, `L` and `U` are the certified lower bound and the exact cost of the extracted policy, and `C0` is the cost of never promoting. Keep `lattice_exact=True` for the exact risk grid.

## Repository layout

| Path | Contents |
|---|---|
| `src/shiftlab/paper4/` | Solvers (below) |
| `src/shiftlab/dive/` | Game and regime-model definitions used by the reference solvers |
| `tests/` | Unit and regression tests |
| `scripts/paper4_continuation/rbdp/` | Experiments for the paper |
| `docs/paper4_continuation/rbdp/` | Proofs, protocols and committed results |
| `docs/paper4_continuation/theory_v2/` | Premium theorems and proofs |
| `prompts/` | Proof reviews and the exact-rational audits for the computer-assisted bounds |
| `paper/p4_tmlr/` | Manuscript, figures, tables and code supplement |
| `docs/paper4/`, `scripts/paper4/` | Earlier work on the frontier-cut solver, now the exact reference |

| Solver module | Use |
|---|---|
| `risk_budget_dp_fast.py` | Main solver, delay 1 |
| `risk_budget_dp_sparse.py` | Sparse variant for larger label budgets (to B = 16) |
| `risk_budget_dp_evidence.py` | Evidence-constrained programme (e.g. one label before promotion) |
| `risk_budget_dp_d2.py` | Delay 2, upper bound only |
| `risk_budget_dp.py` | First version, kept as a reference |
| `frontier_cuts.py`, `frontier_cuts_fast.py` | Exact sequence-form solver used for validation |

## Reproducing the paper

Result records are committed, and `% Source:` comments in `paper/p4_tmlr/main.tex` name the records behind the tables. Script paths below are relative to `scripts/paper4_continuation/rbdp/`, and result paths to `docs/paper4_continuation/rbdp/`.

| Result | Scripts | Results |
|---|---|---|
| Agreement with certified optima (Section 5.1) | `e1_1_wpM.py`, `e1_2_fresh.py` | `E1_E4_VALIDATION_BASELINES.md` |
| Scaling and long-horizon premium (5.2, 5.3) | `e2e3_fast_run.py`, `e2e3_fast_analyze.py` | `E2_E3_SCALING_PREMIUM.md` |
| Synthetic baselines | `e4_baselines.py`, `baselines/` | `E1_E4_VALIDATION_BASELINES.md`, `results/betting_baseline_v1.jsonl` |
| Three and four regimes, derandomisation | `kstate/` | `results/kstate_premium_v1.jsonl` to `results/kstate_premium_v3.jsonl`, `results/derandomise_v1.jsonl` |
| Larger label budgets | `sparse/` | `results/premium_largeB_sparse_v1.jsonl` |
| Misspecified alternatives | `misspec/` | `results/misspec_synthetic_v1.jsonl`, `results/misspec_synthetic_dep_v1.jsonl`, `results/misspec_mixture_v1.jsonl` |
| Real sequences and held-out replay (Section 6) | `real_data/`, `iid_failure/` | `real_data/REAL_CHAINS.md`, `real_data/results/` |
| Contemporary anytime-valid tests | `phase13/` | `results/phase13/` |
| Primary comparison, per-configuration contrasts, pooled test | `phase13/primary_stats.py` | `results/phase13/primary_stats.md` |
| Repaired i.i.d. planner at longer horizons; belief-grid convergence | `phase14/` | `results/phase14/summary.md` |
| Evidence-constrained promotion | `evidence_ablation/`, `evidence_gap_v2/` | `results/evidence_ablation/`, `EVIDENCE_LATTICE_THEOREM.md` |
| Proof stress tests | `proof_stress.py`, `review/` | `PROOFS.md`, `results/proof_stress_v1.json` |
| Delay 2 | `d2_validation.py`, `d2_longhorizon_run.py` | `DELAY2.md`, `D2_LONG_HORIZON.md` |

Usage notes are in the script docstrings. Many of these runs are long.

These commands need only the committed files:

```bash
# Check the 44-sequence table against the result files
python paper/p4_tmlr/make_tables.py --check

# Rerun the exact-rational audits behind the B = 3 to 6 premium bounds
for f in prompts/*/*constant_audit.py; do python "$f"; done

# Redraw a figure
(cd paper/p4_tmlr/figures && python fig_premium.py)

# Build the manuscript (needs latexmk and a TeX distribution)
sh paper/p4_tmlr/build.sh
```

`paper/p4_tmlr/figures/README.md` covers the other figures. The two composed schematics also need Google Chrome.

**Data.** Raw data is not tracked. The real-sequence scripts download public sources into `data/raw/`. The model-promotion loss arrays used by the replay are not included, so the replay cannot be rerun from this repository alone; its per-window results are committed under `real_data/results/`.

## Comparators

The contemporary tests are faithful implementations of the published statistics:

| Test | How it is computed |
|---|---|
| CR (`CR-EB`, `CR-EB2`, `CR-E`; Choe and Ramdas) | Authors' packages (`comparecast`, `confseq`), tabulated for every label sequence |
| WSR (`WSR-aG`, `WSR-PE`; Waudby-Smith and Ramdas) | Bets from the authors' package (`confseq`); the one-sided capital process is formed here |
| HZ (Henzi and Ziegel) | Binary case; matches the authors' R package to 2.4e-16 on 400 inputs |
| SMT (Sethi et al.) | Published Algorithm 1; projection matches a numerical one to 9.7e-12, stopping threshold has no mismatches |

The gates around these statistics are part of the experimental design, shared by all methods, and favour the comparators. Every test gets three query schedules, recalibration to exact adaptive risk alpha (textbook thresholds are also run), and RB-DP's post-promotion controller, and is represented by its cheapest variant by fitted-model cost. In the 528 cross-domain settings (B <= 4) the textbook thresholds never save anything over never promoting. The calibrated versions recover a median 0.95 to 1.00 of RB-DP's value of information. The gate search is coarse-to-fine, so these are the best evaluated calibrated variants, not proven optima. The published guarantees are not assumed for the calibrated gates: each deployed policy's adaptive risk is evaluated exactly. SMT's assumptions do not hold for purchased labels. See `docs/paper4_continuation/rbdp/PHASE13_FIDELITY_AUDIT.md`.

## License

MIT, see `LICENSE`. The ICML and TMLR style files under `paper/p4_tmlr/` keep their own terms.
