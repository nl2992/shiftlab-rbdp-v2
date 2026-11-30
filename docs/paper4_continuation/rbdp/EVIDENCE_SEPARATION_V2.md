# WP2: separation for evidence-gated tests, general budget

Full statements and proofs: `drafts/app_evidence_v2.tex` (Theorems evidence2, evidence3). Code and results:
`scripts/paper4_continuation/rbdp/evidence_gap_v2/` (protocol.md, results/SUMMARY.md). Not in the manuscript: WP2 Step 2.5
asks for an independent review first.

## 2.1 Where the B^-4 came from
Part 2 of Theorem evidence needs only (B - 1) r^3 / 2 + H_B r < 1/16 with H_B = 6 B^3 + 3 B + 2, which is already B^-3; the
extra factor B + 2 in r_0(B) comes from part 3 and Theorem premium(4). H_B itself is loose: it bounds the likelihood ratio D_m
and the posterior by summing absolute values over all even and odd label subsets. The exact recursion on the spin mean,
a |x| <= g r / (1 - r) =: kappa and D_m <= (1 + kappa)^(m-1), replaces both.

## 2.2 Targets
| Target | Result | Status |
|---|---|---|
| A: region wider than B^-4, at least B^-2 | Region (B - 2) g r (1 + r) <= 1 - 3 r^2, i.e. r = O(1/(gB)), with the *exact limit* lim Delta_1 = alpha g r / (2 (1 + r)) (alpha <= 1/2), and a bound alpha (B v1 - A_m) for every bar m | proved |
| B: fixed dependence, B growing | Stake-1 gates: gap >= (1 - pibar) B v1 - const, linear in B; share of VOI lost >= 1 - pibar - O(1/B) >= 1/2. Batch tests and bars m above N_alpha: gap >= (m - N_alpha) v1 - const | proved |
| B, universal form for evidence bars | False: for m <= log(1/alpha)/log(1 + g r^2) the loss is at most N_alpha v1 for all B, so the share vanishes; cells with Delta_1 = 0 exactly | refuted, characterised |
| C: positive costs / asymmetric chains | Symmetric chain with 0 < c < v1: proved (v1 replaced by v1 - c). Asymmetric and k > 0: numerical only | partial |

v1 = g r / (2 (1 - r)) is the long-horizon value of one label after promotion; pibar = min(1/2, 2^(s-1) alpha^s),
s = 1 - log2(1 + a r^2); N_alpha = 4 log(2/alpha) / (g^2 r^4) (an explicit, unoptimised constant: simulation needs about half to two thirds of it).

**Reading.** In the small-information regime (kappa B below about 1) waiting for evidence is strictly worse by an exactly known
amount, for every test with an evidence bar, i.i.d.-calibrated ones included. At fixed dependence and large budgets the loss
depends on the class. A stake-1 gate loses a fixed share of the value at any dependence, and a batch test loses all labels it
spends. A betting gate with free bets loses a bounded amount, because an optimal policy with a large budget also accumulates
evidence before it promotes.

## 2.3 Search
* Coarse sweep (symmetric, zero cost), certified brackets: see results/SUMMARY.md. Inside the proved region the gap equals the
  limit to about 1e-7 in every cell with T >= 32, r <= 0.6.
* The proved region is close to the empirical one: at g = 0.64, r = 0.2 the proof covers B <= 7 and the gap equals the limit at
  B = 8 but not at B = 10.
* Counterexamples to a universal evidence-bar separation: certified zero brackets, and exact zeros (|gap| <= 3e-15) from the
  independent LP, e.g. r = 0.8, g = 0.64, B = 3, T = 8, alpha = 0.1.
* Stake-1 (k = 1) is certified positive in every symmetric zero-cost cell.
* Adversarial search (300 cells: symmetric with c > 0, asymmetric with c, k > 0, boundary parameters): no asserted bound
  violated. On asymmetric chains both positive and zero gaps occur, for evidence bars and for stake-1.

## 2.5 Validation
* `check_bounds.py`: every bound on 240 random cells plus the region's boundary (solver, certified).
* `exact_validation.py`: the gate bound and the VOI bound against a strategy-tree LP that shares no code with the solvers
  (60 cells; smallest slack 4e-11, so the bound is tight); posterior and likelihood-ratio inequalities on 400,000 random and
  all gap patterns in {1,2,3} up to seven labels.
* Not done: human or otherwise independent review of the proofs.

## Failed or abandoned conjectures (internal)
* "Delta_1 stays positive at fixed r as B grows": false (above).
* "Delta_1 = 0 exactly iff alpha is below the largest breakpoint of W(1, beta_1, B, .)": not proved. A vertex of the query
  branch can leave one child budget off its own breakpoints, so the structural argument has a gap.
