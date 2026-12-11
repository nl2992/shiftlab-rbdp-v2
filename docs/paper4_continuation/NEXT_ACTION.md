# Next action

**Current (2026-12-11):** the live plan is `rbdp/FINALISATION_CHECKLIST.md`; everything below is history.

1. A3 timing campaign is running in the background → `results/a3_campaign_v1.json`. Then write A3/A5 in
   `ENGINEERING_AUDIT.md`.
2. After the campaign (CPU quiet): D4 bounded test of the value of pending-outcome visibility, comparing V* with a
   pending-visible null against a released-only null on small cells.
3. WP E: source-grounded comparison for the surviving characterisation results (Z1/W, N1, S1, Zc, corrected C3, B1-S).
4. WP G: final fresh-context adversarial review of the decision package. HKUSTDial tech-paper-template and
   pre-submission-reviewer on the final report.
5. Final completion audit → `FINAL_DECISION.md`.

## Current (appended 2026-11-10; items above are stale — see TASK_LEDGER corrections)

Superseded: item 1 (campaign finished; read in `theory_v2/ENGINEERING_COMPLETION.md`), item 3 (done, `510aad8d`),
item 4 tech-paper-template (done, `b1215242`). The live plan is `theory_v2/MASTER_PLAN.md`; the live next action is
`theory_v2/NEXT_ACTION.md` (written at the end of theory_v2). Open carried-over item: D4 pending-asymmetry value test.

## Current (appended 2026-11-27): ICML pre-submission review fixes

Fixes 1-5 of the 2026-11-27 pre-submission review (abstract trim, Figure 2 size, contribution 4 premium range,
three/four-state sentence, Conclusion scope) are present as uncommitted edits to `paper/p4_tmlr/main.tex` made outside
the session that wrote this note (body still fits 8 pages; the Impact Statement now starts on page 8). Commit them once
confirmed by their author.

DONE 2026-11-29 (was PENDING; detached driver `scripts/paper4_continuation/rbdp/phase13/stage4_driver.sh`,
ETA by 2026-11-29 04:30):
- Add the final Stage 4 longer-horizon replay results to Appendix `app:sota` of `paper/p4_tmlr/main.tex`: one compact
  table, one row per configuration (T, B, alpha; datasets covered of those with a window), RB-DP mean realised cost and
  RB-DP minus each method's fit-selected variant (HZ, CR, WSR, SMT, best) with dataset-clustered 95% CIs
  (`results/phase13/stage4_summary.json`, `summarize_stage4.py`). Add one clause to the Section 5 sentence "Seven recent
  anytime-valid tests ..." (e.g. that RB-DP's held-out advantage grows at T = 64 and 128). Do not touch Section 6;
  keep the body within 8 pages.
- Done so far (committed): T = 64, B = 6, alpha 0.1 and 0.05 (100 datasets each); T = 128, B = 8, alpha 0.1
  (31 datasets, capped).

- Regenerate `paper/p4_tmlr/figures/fig_gap.py` (Figure fig:gap in Appendix app:sota; it reads stage4_summary.json live) so
  panel (b) shows the final Stage 4 coverage, and cite Figure fig:gap in the Section 5 clause.

Reminder: the paper uses `icml2026.sty`; switch to the next year's ICML style file when it is released.

Stage 4 outcome (2026-11-29): all eight configurations run and tabulated (Table tab:sota64, app:sota).
Figure fig:gap regenerated; its caption no longer claims growth with horizon.

Standing rule (author, 2026-11-29): Stage 4 is finished. Agents and assistants must not re-run or recompute Stage 4
(`stage4.py`, `stage4_driver.sh`, `summarize_stage4.py`, or the same calculation on `stage4.jsonl`) without the author's explicit permission.
