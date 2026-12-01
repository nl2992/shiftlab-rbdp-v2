# WP3: evidence-constrained RB-DP, held-out ablation (2026-12-01)

Tables: `SUMMARY.md` / `summary.json` (`scripts/paper4_continuation/rbdp/evidence_ablation/summarize.py`). Raw rows: `stageA.jsonl`
(RB-DP under U, E1, W1, M2, LW, G, with mSPRT and P5r) and `stageB.jsonl` (HZ, CR, WSR, SMT refitted under the same rule).
Intervals are 95%, dataset-clustered bootstrap (2000 resamples); end points move in the second or third digit between runs of the
summary because the resampling stream is shared across cells. They are not adjusted for the number of comparisons.

## What the results say

**Value retained (target: at least 75% of unrestricted fitted VOI).** Met in all seven configurations. Pooled retention is 99.98%
or more for E1, W1, M2, LW and 98.4% or more for G. E1 keeps at least 75% on every dataset; W1, M2, LW on all but one or two;
G on all but two to six (84 of 90 at T = 32).

**Held-out cost against unrestricted RB-DP.** E1, W1, M2, LW move the mean by at most 0.027 per window. The intervals
include zero except: E1 at (128, 6, .10) and (128, 8, .10), +0.021 and +0.019 with the lower end at about zero, on either side of
it depending on the resampling run; and G at (128, 6, .05), +0.240 [+0.10, +0.42], which still keeps 98.6% of the held-out
saving over never promoting. Retained saving is 98.5% or more everywhere (at B = 8, over the 31 and 32 datasets with a stored row).

**Evidence-free promotions.** Unrestricted RB-DP promotes with no label observed in 6.6-9.1% of its promotions (236 of 2741 at T = 32;
63 of 693 at (128, 6, .10)). Under E1, W1, M2, LW and G there are none. Adaptive risk is at or below alpha in every cell.

**Same rule on both sides.** With at least one label required (E1), RB-DP's held-out mean is lower than every comparator's in the five
configurations with a full comparator set. At T = 128, B = 6 the interval excludes zero against HZ, CR, mSPRT and the best
fit-selected comparator at both alpha: -0.570 [-1.19, -0.08] at .10 and -0.391 [-0.73, -0.07] at .05 for the last. It includes
zero against WSR at .10 and against SMT at .05 (and P5r at .05, narrowly). At T = 64 the interval against the best fit-selected
comparator includes zero at both alpha (HZ, CR and mSPRT exclude it; WSR and P5r exclude it at .05). At T = 32 it excludes zero
only against SMT. With a win as the latest label (LW) the CR / WSR / SMT / mSPRT columns follow the same pattern; against SMT at
(128, 6, .05) the interval then excludes zero.

## What was not run

* LW against HZ: complete at T = 32; 43 of 98 datasets at (128, 6, .10); none elsewhere. The HZ job was stopped on 2026-11-30 at
  about 17:20 by the author's decision (one worker reached 21 GB) and is not restarted. The LW "HZ" and "best fit-selected" columns at (128, 6, .10)
  are therefore partial: the datasets that had finished, not a random subset.
* W1, M2, G against the comparators: T = 32 only.
* Refitted comparators at B = 8: none under any rule (mSPRT and P5r only, from stage A).
* The unrestricted (U) head to head is not computed here. Stage 4 is finished; see `results/phase13/`.

## Notes

* At T = 32 the sparse and dense solvers give equal exact cost (8.5e-13) and a realised mean of 13.816 against 13.799. `EVIDENCE_TODO.md` 6.0
  traces almost all of the gap to private randomisation draws. Single draws at T = 32 carry noise (about +-0.035) as large
  as the gaps to most comparators, so no T = 32 conclusion should rest on them. From T = 64 up, RB-DP-U matches the stored rows exactly.
* The rules were run with these datasets already seen in Phase 13, so this is an ablation, not a pre-registered test.
* The lattice extension to finite evidence automata (`drafts/app_evidence_lattice.tex`) has an AI audit but no human review.
  In the manuscript from 2026-12-01: theorem, proof and tables in Appendix F (`app_evlattice.tex`), summary in Section 6.3.
