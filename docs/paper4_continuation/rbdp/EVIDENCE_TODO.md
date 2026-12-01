# RB-DP evidence work: todo loop (WP2, WP3, WP6, WP7)

Numbering follows the roadmap of 2026-11-30 (not the Phase 14 plan). Status 2026-11-30: planned, loop not started.

## Where this starts
* 2026-11-30 about 17:20: the other session's comparator job (masked_comparators.py, LW HZ at T = 128) was stopped by the author's
  decision: a single worker reached 21 GB. 1,339 rows are saved (read back as complete JSON lines). Before a restart, release each gate after use, as in Phase 14.
* WP1, WP4, WP5: in the manuscript.
* WP3: proof draft and 40 tests, all at cap q = 1/2. WP2: proof draft, sweep, adversarial search, LP validation.
* WP6 is already partly run by the other session (old repo, `results/evidence_ablation/`). RB-DP under all six rules is
  complete for 5 of the 12 planned configurations: (32,4,.10), (64,6,.05), (64,6,.10), (128,6,.05), (128,6,.10); (128,8,.10)
  is at 62 datasets. Comparators under the same rule: all rules at T = 32; E1 and LW at T = 64 and 128, with LW HZ still
  running and W1, M2, G not scheduled there. Its SUMMARY.md (11:25) is older than its data.

Early reading from that 11:25 summary ((128,6,.05) then had 66 of 98 datasets), to be confirmed by items 6.x:
* Asking for a win (W1) keeps 99.9% or more of fitted VOI; the fixed-bet e-process (G) keeps 98.4% or more.
* The held-out cost of W1 is within 0.015 per window in all five configurations, every interval includes zero, and the
  saving over never-promote is kept (0.9985 or more). Risk stays at alpha and no promotion breaks the rule.
* Unrestricted RB-DP promotes with no label in about 6-10% of its promotions (236 of 2741 at T = 32; 63 of 693 at
  T = 128, alpha = .10), so the restriction bites and is nearly free. This answers a natural reviewer objection.
* Same-rule comparisons at T = 32 favour RB-DP in point estimate; most intervals include zero (SMT excludes zero except
  under G).

## Rules of the loop
1. Each iteration: take the first open item whose prerequisites hold, finish it or record the exact blocker, write the
   result next to the item, then move on. Two attempts at a fix, then use the fallback.
2. Never edit a success criterion after seeing a result. A changed criterion is dated and the old one kept.
3. Every configuration and rule that is run is kept in the results files. The paper follows the author's rule: fix it, or
   leave it out. Leaving a result out never licenses a claim that it contradicts; the claim is narrowed instead.
4. Author's approval first: any manuscript edit, any commit or push, starting reviewer agents, and any Stage 4
   recomputation. Stage 4 stays closed; tab:sota64 is settled.
5. Compute: one worker, stop below 3 GB available memory or at memory pressure 2, checkpoint every cell, and nothing heavy
   while the other session's two jobs run (the Mac has crashed four times). Do not touch those jobs.
6. Stop when every item is done, on its fallback, or waiting for the author. Never loop on a waiting item.

## A. WP3 theorem (highest value)
- [x] **3.1 Independent proof audit.** A fresh reviewer gets the problem definition only, reconstructs the theorem, then
      compares with the draft on seven points: state, risk recursion, convexification, belief concavity, lattice,
      certificates, |Z| count.
  * Success: all seven points confirmed, or every gap closed in writing. Target: a human mathematician also reads it.
  * Fallback: state the theorem for the cases that are confirmed (automata of released labels, d = 1).
  * An AI audit is called an AI audit, not independent review. [needs approval: reviewer agent]
  * AI AUDIT DONE 2026-11-30 (`evidence_work/audits/AUDIT_SUMMARY.md`): all seven points confirmed or repaired in writing,
    reviewer saw the problem before the draft. Two statement fixes: (d) must say which q and grids it covers (the inherited
    N = 10 * 2^B fails at q = 2/3), and the count is "at most". Draft fixed and strengthened 2026-11-30. A human reader is still the target.
- [x] **3.2a Reference with general cap.** Both the solver and the LP hard-code q = 1/2, so caps 1/3, 2/5, 3/5, 3/4 need a
      small exact-fraction dynamic programme with constraints w0 <= w and (1-q) w0 + q w1 <= w, and the LP with q a parameter.
  * Success: the two agree to 1e-9 with each other and, at q = 1/2, with the solver within its L-U bracket.
  * Fallback: theorem stated for rational q, checked at q = 1/2 and one or two other caps.
  * DONE 2026-11-30 (`evidence_work/exact_cap.py`, `check_cap.py`, `check_power.py`): 100 random cells, caps 1/3, 2/5, 1/2,
    3/5, 3/4, 2-4 regimes, automata of 2-8 states. Largest |DP - LP| 8.9e-16. No kink outside L_n in 2,620 value rows. On
    the 8 cells the solver covers (q = 1/2, e0 < 1/2 < e1) the reference is inside [L, U] to 5e-16. Planted errors change
    the value on 4 (no cap), 10 (state not updated after a loss) and 26 (rule ignored) cells, and a wrong lattice is flagged on 25.
  * Limits to carry into 3.2b: the adaptive cap binds on only 8 of 100 cells, only 45 cells save anything, and the solver was
    compared on 8. Draw 3.2b so that each of these is at least 100 cells. T <= 5, B <= 3 here.
- [x] **3.2b Falsification.** At least 500 exact cells: random automata (2-8 states), non-monotone admissibility,
      rational caps, asymmetric chains, 2-4 regimes, off-grid alpha, zero budget, impossible rules, zero-probability labels.
  * Success: no off-lattice breakpoint (exact arithmetic), no rule or risk violation above 1e-9, reference inside [L, U].
  * Target: 1,000 cells. Any failure is minimised to a smallest example and settled before 7.1.
  * Fallback if a case fails: restrict the theorem to the family where it holds and show the counterexample's cause.
  * DONE 2026-11-30 (`stress.py`, `stress_summary.txt`, `stress_power.py`): 760 cells in fixed strata, none dropped (200 random,
    300 informative, 200 solver cells, 60 degenerate). 0 failures. |DP - LP| at most 1.3e-15; no kink outside L_n among 5,517
    kinks in 41,162 value rows; caps 1/3 to 3/4, 2-4 regimes, random (so non-monotone) automata of 2-8 states, off-lattice alpha.
  * Solver cells (q = 1/2, belief grids of 5 and 201): L <= V <= U to 1e-15; the executed policy, re-evaluated by separate
    code, has risk at most alpha (3e-17) and 0 rule violations at 277 promotion nodes. Largest U - L 0.0065 at 5 points, 4.6e-5 at 201.
  * Coverage: 573 cells save something, the cap binds in 186 adaptive cells, the rule in 245, both in 86. Planted solver errors are
    caught on 15, 17 and 25 of 48 cells (state, rule, cap); the unaltered solver on 0.
  * Not covered: T > 6, B > 3, the solver at q other than 1/2 (it does not exist there), delay above 1.
- [x] **3.2c Numerical edges.** Rounded belief keys (12 digits) and the 1e-12 e-process tolerance.
  * Success: 14-digit or exact keys and an exact integer e-process test change no decision on the test cells, or the
    change is fixed.
  * DONE 2026-11-30 (`evidence_work/edges.py`, `edges_summary.txt`): 422 cells, 19,303 decision nodes. 12-digit keys differ from
    exact keys at 4 nodes (14-digit at 2), all of them wait-or-query with zero risk budget left and c = 0, where both actions cost the same
    (exact ties, node costs within 1.5e-13). Cost of the policy within 1.1e-13, exact-fraction risk never above budget, hull
    tolerance moves L by at most 8.9e-16. E-process test equals exact arithmetic on 549,120 pairs; its slack is needed (29 errors without).
  * Not "no decision changed" literally: a tie-break is not stable. Merging of distinct beliefs occurred in 16 cells only, and the planted
    3-digit key changed decisions in 33 cells, so the test is sensitive but the 12-digit key is rarely exercised. No code changed.
  * NOT IN THE PAPER (author's choice, 2026-12-01): kept here as available support; do not add it to main.tex unless asked.
  * One input of my generator was invalid and stopped the first run at 261 cells; fixed by clipping that draw and resumed.
- [ ] **3.3 Cost of the automaton.** Time, memory, |Z| and L-U for U, E1, W1, M2, LW, G and one 8-state automaton.
  * Success: a table; useful rules (E1, W1, M2, LW) within about 3x of unrestricted. Otherwise report the measured factor.

## B. WP2 separation
- [x] **2.1 Audit three results separately:** (i) exact limit alpha g r / (2(1+r)) under (E.8); (ii) stake-1 gates at fixed
      dependence; (iii) vanishing share for low bars.
  * Success: (i) and (ii) confirmed or repaired. Target: (iii) and the query-cost extension too.
  * Fallback: keep each confirmed result on its own; they do not depend on one another in the statement.
  * AI AUDIT DONE 2026-11-30 (same folder): (i), (ii), (iii) and the query-cost extension confirmed; no step false. Two
    statement conditions to write out: the all-alpha liminf needs "B = 1 or (E.8)"; evidence3 part 3 needs m <= B. Two proof
    sentences to reword. Draft fixed and strengthened 2026-11-30.
- [ ] **2.2 Post-promotion ablation:** original; irreversible; no querying after promotion; switching penalty (k > 0).
  * Success: the gap measured with certified brackets in all four settings, on the symmetric cells.
  * Expect the gap to shrink a lot when promotion is irreversible: the proof's value v1 per label is earned after promotion.
    Then the claim reads "when deployment can be revised", which is the paper's setting. That is a scope, not a failure.
  * Also run the irreversible setting on held-out data if cheap: it shows how much of RB-DP's saving comes after promotion.
- [ ] **2.3 Wording.** Stake-1 gates only; never all e-processes or all anytime-valid tests. No universal separation.
  * Success: every sentence on separation names its class and its region.

## C. WP6 held-out evaluation
- [ ] **6.-1 One owner, one place.** The partial WP6 scripts and records are untracked files in the old repo, written by the
      other session's jobs. Once those jobs end, copy them into v2 and run everything new here, into new files.
  * Success: no file has two writers, and every WP6 table can be rebuilt from v2. [needs author's choice of owner]
- [x] **6.0 Reconcile the base row.** At T = 32 the ablation's unrestricted RB-DP is 13.8162 against the paper's 13.799, with
      equal exact cost (8.5e-13) and per-window differences up to 27. Find out why (tie choice or random draws).
  * Success: cause shown, and the size of the randomisation noise given. Blocks 6.3.
  * DONE 2026-11-30 (`evidence_work/base_row.py`, `base_row_summary.txt`): both stored rows are reproduced exactly. The gap of
    0.0171 [-0.0078, +0.0447] is almost all private random draws: averaged exactly over the randomisation, dense is 13.8037 and
    sparse 13.8043, a difference of +0.0006 [-0.0018, +0.0032]. The rest is tie choice on 8 datasets (equal exact cost and risk).
  * One draw per window moves the mean by about +-0.035 (95%, clustered), as large as the T = 32 gaps to the comparators. So
    6.4 uses exact averaging for every policy; single draws are not used for T = 32 conclusions. The paper's single-draw
    13.799 is inside this noise (averaged 13.8037).
- [x] **6.1 Freeze the protocol.** 12 configurations, W1 primary, G secondary, all reported internally, and the analysis
      written before the 7 unrun ones: (32,4,.05), (32,6,.05), (32,6,.10), (64,4,.05), (64,4,.10), (128,4,.05), (128,4,.10).
  * Success: dated protocol file. The 5 existing configurations, (128,6,.10) among them, are labelled "seen"; the 7 new
    ones are the fresh check of the rules. DONE: `results/evidence_work/PROTOCOL_WP6.md` (2026-11-30). No claim of blind pre-registration: the windows have been used before.
- [ ] **6.2 Run RB-DP under six rules** on the 7 new configurations (about 1-3 hours each at one worker, judging by the
      existing runs; time a pilot of three datasets first).
  * Success: all datasets, risk <= alpha (1e-9), zero rule violations, L-U recorded.
- [ ] **6.3 Same-rule comparators (Question B).** Finish LW at T = 64 and 128 (running) and time W1 and G on three datasets.
  * Success: HZ, CR, WSR, SMT, mSPRT and P5r under W1 (or LW, which is stronger and gave RB-DP the same held-out cost as
    W1 in all five) for every configuration that fits the budget; the covered set is fixed before results are read.
  * Fallback: LW head to head at T = 32, 64, 128; W1 for Question A only.
  * Stage 4: at (64,6) and (128,6), both alphas, the rule-U head to head is the Stage 4 calculation. It is quoted from the
    paper, never recomputed or re-summarised, without the author's explicit permission. This also holds for 6.4-6.6.
- [ ] **6.4 Repeated seeds** (at least 20) or exact averaging over randomisation; dataset-clustered and equal-weighted intervals.
- [ ] **6.5 Behaviour metrics:** promotion probability, promotions with no label and with no win, labels before and after
      promotion, promotion time, later switches, time, memory, L-U.
- [ ] **6.6 Figure:** held-out cost by rule against RB-DP-U and same-rule comparators, all configurations.
  * Success for WP6. These thresholds were set on 2026-11-30 with the 5 seen configurations already known, so only the
    7 new ones test them:
    - **Must:** no risk or rule violation; all 12 configurations complete for RB-DP.
    - **Question A, "nearly free":** for W1 the pooled held-out cost rises by at most 1% of RB-DP-U's saving over
      never-promote, upper 95% bound at most 3%, in at least 6 of the 7 new configurations (the 5 seen are reported beside them).
    - **Question B, "competitive":** no same-rule comparator is significantly cheaper; "better" is said only for the
      comparators and configurations whose interval excludes zero.
  * If A holds and B ties: say exact, safe, flexible, at no measurable cost. If a rule is costly: quantify and link to WP2.

## D. WP7 paper
- [ ] **7.1 Integrate** WP3 theorem (main text), WP2 (confirmed parts) and WP6 (compact table or figure), under three questions:
      exact optimisation, price of safety and evidence, exact optimisation with evidence. [needs approval]
  * Prerequisites: 3.1, 3.2b, 2.1; 6.6 for the empirical part. Success: body within the page limit, proofs in appendices.
  * Space: the WP1 merge already put the body onto page 9, so something moves out.
- [ ] **7.2 Adversarial review** by a fresh reviewer. Success: no open correctness objection; others answered or scoped.
- [ ] **7.3 Submission audit:** bibliography, anonymity, commands that reproduce each table, supplement.

## Order
6.0, 6.1, 6.-1 -> 3.2a -> 3.2b -> 3.2c -> 3.1 -> 2.1 -> 2.2 -> 6.2 -> 6.3 -> 6.4-6.6 -> 3.3 -> 2.3 -> 7.1 -> 7.2 -> 7.3.
Rough machine time at one worker, from the existing cells: 6.2 about 8-12 h; 6.3 with W1 and G everywhere about 1-3 days
(HZ is the memory-heavy part). Time the pilot before trusting either.
The proof and LP work is light on memory, so it can go on while the other session's jobs finish. 6.2 and 6.3 wait for them.

## Definition of done for the submission
* Minimum: 3.1, 3.2a-c, 2.1 (i)-(ii), 6.0-6.2, 2.3, 7.3. This is a stronger paper than today on its own.
* Good: minimum + 6.3-6.6 + 7.1-7.2.
* Stretch: human proof review, 2.1 (iii), 1,000 cells, B = 8 and k > 0.

## Dropped or deferred
No new datasets or generic baselines, no universal evidence-bar separation, no longer delays, no continuous observations, no B > 16.
