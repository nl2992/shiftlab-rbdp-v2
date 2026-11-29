# Phase 13: literature and implementation fidelity audit

Code: `scripts/paper4_continuation/rbdp/phase13/` (`comparators.py`, `make_stat_tables.py`, `validate_stage1.py`,
`run_phase13.py`, `stage4.py`, `stage5.py`, `summarize.py`). Frozen configuration: `results/phase13/config.json`
(written before any held-out evaluation). Reference code was downloaded into a scratch directory outside the repository
and used only for validation.

## Common protocol

* Information: every comparator sees exactly what RB-DP sees: the queried labels (delay 1), the fitted two-state HMM, the
  same hard pathwise label budget, query cost c, switching cost k and horizon. Unqueried labels are never used.
* Post-promotion: all methods hand over to RB-DP's post-promotion controller (`iidlib.Post`), so differences come only
  from the promotion gate and the query schedule.
* Exact evaluation: cost under the fitted alternative and worst-case adaptive / IID risk by the exact recursions of
  `iid_failure/iidlib.py` (`cost`, `risks`), the same evaluators used for P1 to P9 in earlier phases.
* Two calibrations per method: `tb`, the method's textbook threshold with no repair; `cal`, exact worst-case adaptive
  risk <= alpha (threshold path with tie randomisation for front/hmm, gate-level grid for opt, each also mixed with
  never-promote at a = alpha / risk), the cheapest member chosen by fitted-model cost only.
* Query schedules: `front` (query every round until the budget is spent), `hmm` (query iff the fitted HMM predicts a
  challenger win probability above 1/2), `opt` (cost-optimal query controller under the method's gate).

## P9' Henzi & Ziegel (Biometrika 2022), `HZ`

* Source: `eprob` (R; AlexanderHenzi/eprob), `evalue(y, p, q, alt, type)` = (1 - y - alt) / (1 - y - boundary(p, q)).
* Binary specialisation: null "challenger win probability <= 1/2" is the boundary 1/2; the alternative is the fitted
  HMM's predictive win probability, alt = max(p_hat, 1/2) (the package requires alt on the alternative side; at
  p_hat <= 1/2 the e-value is 1). Sequential product E_t; textbook: promote at E_t >= 1/alpha.
* Verification: per-label e-values equal `eprob::evalue` (type 'dominance', p = 1/2, q = alt) to 2.4e-16 on 400 random
  inputs (`stage1_validation.json`); nonnegative supermartingale under every null p <= 1/2 (max excess 0).
* Note: equals the Kelly multiple f = 1 of the earlier HMM-informed betting gate (paper Appendix app:e4, P9).

## P10 Choe & Ramdas (Operations Research 2024), `CR-EB`, `CR-EB2`, `CR-E`

* Source: `comparecast` 1.0.0 with `confseq` 0.0.11 (PyPI; built on the system Python 3.9 because `confseq`'s C++
  extension does not build on 3.11+).
* Score differences D = 2Y - 1 in [-1, 1]; null: the (weak) running mean of D is <= 0. The strong null (each conditional
  mean <= 0) is our adaptive null and is contained in the weak null, so the procedures are valid here; we report exact
  risk regardless.
* `CR-EB`: one-sided EB CS (Prop. 1), `confseq_eb(D, alpha, lo=-1, lcb_only=True, c=2)`; `CR-EB2`: the package's
  default two-sided EB CS; textbook promote iff LCB > 0. `CR-E`: the gamma-exponential mixture e-process
  `eprocess_expm(D, c=2, alpha_opt=alpha/2)` (the package's `compare_forecasts` defaults); textbook E >= 1/alpha.
* Fidelity by construction: the statistics are computed by the package itself for every queried-label sequence up to
  length 8 and stored in `stat_tables.json`; planning code only looks them up.
* `CR-E` is an e-process dominated by a supermartingale, not itself a supermartingale (one-step excess up to 2.3e-3
  under p = 1/2); its validity is certified by the exact worst-case risk of each deployed policy.

## P11 Waudby-Smith & Ramdas (JRSS B 2024), `WSR-aG`, `WSR-PE`

* Source: `confseq` 0.0.11 (`betting_strategies.lambda_aKelly` = aGRAPA, `lambda_predmix_eb` = predictable plug-in EB).
* One-sided test of mean(Y) <= 1/2: positive capital process K_t = prod(1 + lambda_i (Y_i - 1/2)) with lambda_i clipped
  to [0, 1/2 / m] (betting_mart's default truncation; negative bets are invalid for a one-sided null). Textbook:
  K_t >= 1/alpha.
* Verification: computed with the package; supermartingale under every null p <= 1/2 (max excess 1.8e-15).
* Portfolio e-processes (arXiv:2504.02818): not run (optional extension).

## P12 Sethi et al. (ICML 2026), `SMT`

* Source: Alhad-Sethi/Sequential-Markovian-Testing (notebooks), Algorithm 1: L_t = inf over the null of
  sum_x N_x KL(Q_hat_x || P_x), threshold beta_t = log(1/alpha) + (m - 1) sum_x log(e (1 + N_x / (m - 1))).
* Adaptation (documented): the chain is the sequence of queried labels in query order (m = 2), null
  {P(1 | x) <= 1/2 for x = 0, 1}; the KL projection then has the closed form N_x kl(q_hat_x, 1/2) when q_hat_x > 1/2.
  Purchased labels are a selectively observed HMM stream, not a Markov chain, and the null is history-adaptive, so the
  paper's validity and optimality results are not assumed: every deployed SMT policy is certified by exact risk.
* Verification: closed-form projection equals a numerical bounded projection to 9.7e-12 on 300 random sequences;
  the stopping rule agrees with the published threshold formula in all cases.

## P13 Ho et al. (UAI 2024), approximate risk-budget planning

* Not reimplemented as a published algorithm. The paper's Appendix "Uniform risk grids" already compares RB-DP with
  uniform-grid risk-budget programmes (feasible policy, exact evaluation, certified gap); the computational comparison
  of Stage 6 uses those runs and the runtimes recorded here. This is an adaptation inspired by recursively constrained
  POMDPs, not their algorithm.

## The `opt` schedule (all methods)

The cost-optimal controller under a gate is solved on RB-DP's belief grid (201 points plus reachable points, linear
interpolation; HZ log-wealth on an 801-point grid plus nodes at the gate level), executed by one-step lookahead at the
exact belief, and evaluated exactly on its forward tree. On 36 checks (3 chains, T = 16, B = 3, 4 methods, 3 gate levels)
its exact cost equals that of the exact-belief dynamic programme to 3.5e-13; at T = 32, B = 4 the exact programme has
2.4 to 3.5 million states, so the grid version is used throughout.

## Replay executor

On 20,000 windows simulated from each of 2 fitted models, the mean realised cost of all 42 calibrated comparator
variants is within 3 standard errors of the exact fitted-model cost (42 / 42; `replay_validation.json`).
