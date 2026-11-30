# Evidence-constrained RB-DP: exactness and lattice (WP3)

Statement and full proof: `drafts/app_evidence_lattice.tex` (Theorem evlattice). Summary of what was checked.

**Claim.** For any finite evidence automaton (state z updated by each released label, promotion allowed only at admissible
(z, released count)), the programme with state (t, beta, n, w, z) is exact at d = 1. W is convex and nonincreasing in w and
concave in beta for every z, and its breakpoints in w lie in the same lattice L_n as without the constraint. So the sandwich
L <= V* <= U holds with the state space multiplied by |Z|.

**The three points the brief asked to check.**
1. *Induction.* Steps (ii), (iii), (v) of the lattice proof use only that the two continuation functions are convex,
   nonincreasing and piecewise linear with breakpoints in L_{n-1}. They may be different functions (different z).
2. *State sufficiency.* The admissible continuations from a history depend on it only through (t, n, z); the risk recursion is
   unchanged because the constraint restricts the learner and not the null.
3. *Convexification.* Forbidding promotion removes the single point (1, P) from the hull. The rest of f is nonincreasing and
   the vertex set is still in L_n, since 1 is in L_n whether or not f(1) is lowered.

A constraint that depends on the belief (for example, promote only if the fitted model predicts a lead) is *not* covered: the
feasible set would depend on beta and concavity in beta fails.

**Implementation.** `src/shiftlab/paper4/risk_budget_dp_evidence.py`; rules U, E1, W1, M2, LW, G (fixed-bet e-process, bet
1/2, threshold 2) and evidence bars, stake-1 gates. `tests/paper4/test_risk_budget_dp_evidence.py` (40 tests): disabled
constraint reproduces the sparse solver (1e-12), zero labels and impossible rules never promote, exact adaptive risk <= alpha
and rule satisfied on every executed path, monotone in the rule, agreement with an independent strategy-tree LP
(`exact_lp.py`) under both nulls, LP risk equals brute force over deterministic nulls, pending labels do not count, all hull
vertices on the lattice.

**Status.** Proof written and machine-checked numerically; not yet independently reviewed; not in the manuscript.
