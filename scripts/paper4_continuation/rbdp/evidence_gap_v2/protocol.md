# Evidence-bar separation v2 (WP2): protocol

Frozen before the sweep. Quantity: Delta_m = V*_{evidence, m} - V*_{RB-DP}, both at adaptive risk <= alpha, d = 1.
Evidence bar m: first promotion after at least m released labels, the latest a challenger win (solver rule `latest_win(m)`);
`stake1(k)` (only wins, at least k) is recorded as well. Normalised: Delta_m / (C0 - V*_{RB-DP}) when the denominator > 1e-9.

* Every configuration records L and U of both programmes (sparse lattice-exact solver, exact evaluation on the forward
  tree). A positive separation is *certified* only when L_evidence - U_RBDP > 0; a zero is certified up to
  U_evidence - L_RBDP.
* Coarse stage: symmetric chains eta01 = eta10 = (1 + r)/2, prior 1/2, emissions ((1 - sqrt g)/2, (1 + sqrt g)/2), c = k = 0.
  Grid: r, g, alpha, B, m as in the WP2 brief, T in {16, 32, 64}; not the full product (parameter_sweep.py lists it).
* Boundary stage: refine B at the empirical boundary of {Delta_1 > 0}.
* Expansion stage: asymmetric chains and c, k > 0 (random and grid), searching for Delta_m = 0 and for violations of every
  proved bound (counterexample_search.py).
* Independent check: exact_lp.py (LP over the strategy tree) on small cells (exact_validation.py).
* Conjectures that fail are recorded in results and in EVIDENCE_SEPARATION_V2.md.
