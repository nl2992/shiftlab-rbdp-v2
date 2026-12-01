# WP6 protocol: held-out evidence-constrained evaluation (item 6.1). Dated 2026-11-30, before any of the 7 new configurations is run.

**Data.** The existing promotion inventory, chronological fit half, held-out windows, window seeds and fitted chains; c = 0.01, k = 0,
d = 1, belief grid 201, sparse lattice-exact evidence solver. No dataset is added, dropped or selected on results. A dataset enters a
configuration if its held-out half has at least one full window.

**Configurations.** T in {32, 64, 128}, B in {4, 6}, alpha in {0.05, 0.10}.
* Seen (results known when this was written): (32,4,.10), (64,6,.05), (64,6,.10), (128,6,.05), (128,6,.10).
* New: (32,4,.05), (32,6,.05), (32,6,.10), (64,4,.05), (64,4,.10), (128,4,.05), (128,4,.10).
* The windows have been used in earlier phases, so this is not a blind pre-registration. The new configurations test only whether the
  seen pattern carries over to other settings of the same data.

**Rules.** W1 primary, G secondary (bet 1/2, threshold 2); U, E1, M2, LW also run. Fitted-model quantities and adaptive risk are exact.

**Averaging.** Every policy is averaged exactly over its private randomisation on each window (item 6.0: one draw per window moves
the T = 32 mean by about 0.035). If a comparator cannot be averaged exactly, 20 seeds, stated.

**Stage 4.** At the four configurations (64,6), (128,6) the unrestricted head to head with HZ, CR, WSR, SMT is the Stage 4 calculation and
is not run. The paper's numbers are quoted. Evidence-rule rows there use the stored ablation rows (single draw, same seeds as their
baseline) unless the author allows a recomputation; if so this file gets a dated note.

**Question A** (cost of requiring evidence): rule minus U, paired by window. *Nearly free* for a configuration: W1's pooled increase is
at most 1% of U's saving over never-promote and the upper 95% bound is at most 3%. Success: at least 6 of the 7 new configurations.
**Question B** (same rule for all): RB-DP under W1 (or LW, if W1 comparators do not fit) minus each comparator under the same rule, each
comparator fit-selected per dataset by fitted-model cost. *Competitive*: no comparator significantly cheaper. *Better*: only where
the interval excludes zero. The covered set of configurations is fixed before results are read.

**Inference.** Window-pooled and equal-weighted differences; dataset-clustered bootstrap, 4,000 resamples, seed 20261119; family-cluster interval as a
check. No multiplicity correction is claimed; all configurations are kept in the records.
**Primary comparison** named in the roadmap: (128,6,.10). It is a *seen* configuration and is labelled so.
**Must hold:** adaptive risk <= alpha + 1e-9, zero rule violations, L <= U.
**Metrics:** promotion probability; promotions with no label and with no win; labels before and after promotion; promotion round; later
switches; time; memory; U - L.
