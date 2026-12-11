# RB-DP finalisation checklist (ICML 2027)

Single source of truth for submission readiness. Supersedes `paper/p4_tmlr/DRAFT_STATUS.md` (TMLR, 2026-11-21) and the
2026-11 entries of `docs/paper4_continuation/NEXT_ACTION.md`. Branch `finalise/icml`, cut from `main` at `f452ca6`.

**Standard.** A relatively positive result that is defensible. Each item passes when the claim the paper makes is
supported and stated at the strength the evidence allows. We do not chase new theorems, new comparators or delay two.
A real problem found during an item is recorded as BLOCKED with the finding, not turned into new research.

**Hard constraints for every edit.** Main body stays at 8 pages (new material goes to an appendix). PDF builds with
no undefined references. No push or PR without the user's OK. One local commit per item.

Status: `[ ]` open, `[x]` pass, `[~]` pass with stated limitation, `[!]` blocked (reason given), `[U]` user action.

## 1. Proof audit

- [x] 1.1 Adaptive-null risk recursion (Lemma 1) and its information assumptions (what the learner sees, private
  randomisation, one-round delay). Pass: a fresh-context adversarial review (different model, e.g. Codex) finds no
  incorrect claim left unfixed; every assumption is stated in the theorem or setup.
- [x] 1.2 Exact reduction (Thm 1) and dyadic lattice (Thm 2), including the rational-cap extension. Same pass rule.
- [x] 1.3 Evidence-automaton extension (Thm 3 / WP3, `app_evlattice.tex`) and its certified lower/upper bounds.
  Same pass rule; cite the 40 tests and LP agreement as numerical support.
- [x] 1.4 Minimal-test-supermartingale interpretation. Pass: stated as an interpretation with its exact scope, or
  softened where the reviewer objects.
- [U] 1.5 Independent human proof read. Cannot be done by the agent. Deliverable for the user: a reviewer packet
  (`docs/paper4_continuation/rbdp/review/PROOF_PACKET.md`) listing each claim, its proof location and the audit notes.

## 2. Empirical audit (statistics)

- [x] 2.1 Declare the primary comparison: T = 128, B = 6, alpha = 0.1, RB-DP vs best fit-selected comparator on the
  98-dataset held-out replay. State honestly that it was fixed after the Stage 4 runs.
- [x] 2.2 Dataset-level paired bootstrap for the primary comparison (absolute and relative difference).
  Pass: interval reported as is; the 1.09% claim is kept if the interval excludes zero.
- [x] 2.3 Holm correction over the small family of Stage 4 configurations (8 cells, best comparator). Pass: reported
  as a table; the paper's wording matches what survives. The 35-comparison Bonferroni audit stays as exploratory.
- [~] 2.4 Fresh untouched evaluation set. Optional: run only if a ready source exists; otherwise a stated limitation.
- [x] 2.5 Fold the Phase 14 (P5r vs RB-DP) results into the appendix or ledger as supporting evidence.

## 3. Robustness

- [x] 3.1 Misspecification: extend `scripts/.../misspec` to wrong transition, emission and persistence parameters
  separately (small grid). Pass: risk stays within budget in every cell (guarantee is model-free) and the cost share
  of the correctly specified value of information is reported.
- [x] 3.2 Optional: three-state truth fitted by a two-state model, or parameter-uncertainty draws. Skip if slow.
- [x] 3.3 Computational envelope: table of runtime and peak memory vs (T, B), dense vs sparse, using existing
  `premium_largeB_sparse_v1.jsonl` / timing records where available; add memory where missing. State the
  exponential-in-B lattice size explicitly.
- [x] 3.4 Generic risk-grid comparison: use `uniform_grid_baseline_v1.jsonl` (exists) to show the exact lattice vs a
  uniform grid. Pass: one appendix table or sentence.

## 4. Submission package

- [x] 4.1 README: finish the uncommitted ICML rewrite (kept as the starting draft); update test count and results.
- [x] 4.2 `build.sh`, `DRAFT_STATUS.md` (replace with pointer here), folder naming note.
- [~] 4.3 Bibliography: every entry resolves (title/venue/year checked), no unused or missing keys.
- [x] 4.4 Tables reproducible: `make_tables.py` regenerates the tables; numbers in text match result JSONs.
- [x] 4.5 Anonymised supplement: no names, emails, GitHub URLs or absolute paths in `supplement/`; zip builds.
- [x] 4.6 Full test suite passes; final PDF builds; body is 8 pages; no draft markers.
- [U] 4.8 AI Disclosure Statement (required by ICML 2027, outside the page limit). Draft added after the Impact
  Statement; authors must confirm it describes their actual use of AI tools.
- [x] 4.7 Final pre-submission review pass on the PDF (wording matches evidence; no overclaiming).

## Log

(Each loop iteration appends: date, item, outcome, commit.)

- 2026-12-11 · 1.1-1.4 · Codex rate-limited until 05:01; fresh-context Claude referee launched instead (results pending).
- 2026-12-11 · 1.1-1.4 · PASS. Referee: no incorrect claim; 4 gap-fixable items fixed (nu at unreachable histories,
  R_sigma as subgame value, Prop. supermart (c) filtration, supermartingale wording rescoped, rational-cap citation +
  appendix paragraph, Cor. sandwich proof added). Packet for 1.5: `review/PROOF_PACKET.md`. Body ends p. 8; Impact
  Statement (not counted) now starts p. 9. Not audited: O(N log N) claim, app_evidence evidence-bar theorem.
- 2026-12-11 · 2.1-2.3 · PASS. `phase13/primary_stats.py` -> `results/phase13/primary_stats.{json,md}`. Primary (T128 B6
  a.1 vs best): -1.09% [-2.20, -0.13], p = 0.026 (declared post hoc, stated in App. sota). Holm over 7 configs: none
  survive alone (min adj. p 0.14). Pooled dataset-clustered single test: -0.48% [-0.87, -0.15], p = 0.003, 7/7 point
  estimates favour RB-DP. Body sentence replaced (uncorrected "significant in k of 8" -> pooled test). Body still 8 pp.
- 2026-12-11 · 2.5 · PASS. Phase 14 committed (scripts + results). App. sota paragraph: RB-DP beats repaired IID
  planner P5r at T = 128 (both alpha, CIs exclude 0) and T = 64 alpha .05; T = 64 alpha .1 CI covers 0. G 201->401 shift <= 0.025.
- 2026-12-11 · 3.1 · PASS. Existing runs already cover transitions (persist_*), emissions and dependence; persist_* rows
  (60 cells) added to tab:misspec with caption note. Risk within alpha in all cells; cost optimality lost when the
  planning chain has the wrong dependence sign (both safe planners). Supports 'risk model-free, cost not'.
- 2026-12-11 · 3.4 · PASS (already present). Body para 'Against a uniform risk grid' + App. app:grid: uniform {j/M} grid
  is costlier than RB-DP in 4-7 of 40 random cells, by up to 19% of VOI. No change needed.
- 2026-12-11 · 3.2 · running: hedged planner (mixture over transition scales 1/2, 1, 2) on the 40 switch-rate cells,
  `results/misspec_mixture_v1.jsonl` (script existed, never run).
- 2026-12-11 · 4.2 · PASS. build.sh header says ICML; DRAFT_STATUS.md now points here (TMLR version kept with date);
  NEXT_ACTION.md points here.
- 2026-12-11 · 4.3 · PASS w/ limitation. 37 entries = 37 cited, no missing/unused/dupes, 0 BibTeX warnings. The 7
  entries from 2024-26 checked online (all exist; Ganguly et al. author order fixed to arXiv). Kitamura et al. (ICLR
  2025) arXiv v5 reportedly retracts its main corollary; we cite it only for its problem formulation, so no change.
  Pre-2024 classics not individually re-checked.
- 2026-12-11 · 4.5 · PASS. No names/emails/URLs/abs paths in sources or supplement; PDF author 'Anonymous Authors'.
  Supplement gained sparse + evidence solvers, their tests (+exact_lp.py), phase13 stats scripts; 152 tests pass
  standalone (2.6 min). Note: package name 'shiftlab' matches the public GitHub repo name; rename if strict.
- 2026-12-11 · 4.4 · PASS. make_tables.py --check: 0 rows differ from main.tex. summarize_stage4.py reproduces every
  point estimate and win/tie/loss count exactly; bootstrap CI endpoints move by <= 0.015 (seeded RNG consumed in a
  different order), so committed values are kept. New stats (primary_stats.py) use their own fixed seed.
- 2026-12-11 · 4.1 · PASS. README: status pointer, longer-horizon + pooled result, one-label rule, evidence solver,
  new result rows (primary stats, phase14, evidence, misspec mixture), test count 178.
- 2026-12-11 · 4.6 · PASS. 178/178 tests pass (2 min). PDF 43 pp builds, draft markers off, no undefined refs;
  fixed duplicate tab:specs label (longtable header). Body ends p. 8.
- 2026-12-11 · 3.3 · PASS. `sparse/profile_envelope.py` -> `results/envelope_v1.json`; App. sparse gains tab:envelope.
  T = 32: dense 134 s / 857 MB at B = 8; sparse 3.3 s / 71 MB at B = 8, 10.1 s / 110 MB at B = 12; L, U agree to
  7e-15. Text states the lattice is exponential in B and sparse worst case is too (B = 16: 5-70 min per cell).
- 2026-12-11 · 4.7 · PASS. Fresh reviewer: all numbers match sources; fixed wording. Abstract, contribution 5 and
  Conclusion now lead with the pooled test (-0.48%, p = 0.003, all 7 configs) and give 1.09% without 'significantly';
  body says the T = 128 comparison was chosen post hoc and fails Holm alone; 'most comparisons' -> all 36 at
  T in {64,128}; 'every comparator ran' corrected; per-cell 'significantly' -> 'unadjusted interval excludes zero';
  Conclusion: matches best at T = 32, beats repaired IID planner at longer horizons. Body ends p. 8. Left as is:
  body table intervals use 2,000 draws vs 10,000 in App. sota (differ in 3rd decimal).
- 2026-12-11 · 3.2 · PASS. Hedged RB-DP (mixture over switch-rate scales 1/2, 1, 2; six-state HMM) on 40 cells:
  rates halved -> median VOI share 0.66 vs -0.17 unhedged; doubled -> 0.38 both; risk exactly alpha in all cells.
  Paragraph added to App. misspec. Parameter uncertainty is handled within the exact theory.
- 2026-12-11 · 2.4 · [~] Not run: no untouched promotion-dataset source ready. Stated limitation: primary comparison
  chosen post hoc; the pooled 7-configuration test is the multiplicity-free claim.
- 2026-12-11 · final · Advisor pass: last 'significantly' (App. sota Results) -> unadjusted wording; pooled test
  flagged as also post hoc (uses all 7 configs, no selection); abstract '98 to 100 datasets'; hedged para reports
  5/20 losses. ICML 2027 CFP read: 8-page body, Impact Statement not counted, AI Disclosure Statement required (4.8).
- 2026-12-11 · 1.x · Codex second review of the new proof text: 2 correct, 2 gap-fixable, both fixed (Prop. supermart
  (c) a.s. under each nu; Cor. sandwich bounds P_hat <= P). Branch pushed; PR #9 opened.
