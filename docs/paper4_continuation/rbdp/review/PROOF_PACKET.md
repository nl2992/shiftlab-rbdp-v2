# Proof packet for an independent human read (checklist 1.5)

Fresh-context model referee audit, 2026-12-11 (Claude subagent; Codex was rate-limited). Verdict: **no incorrect
claim**; four gap-fixable items, all fixed in `paper/p4_tmlr/main.tex` on branch `finalise/icml`.

| claim | where | audit verdict | change made |
|---|---|---|---|
| Def. 1 adaptive null; Lemma 1 risk recursion (public history, hidden coins, d = 1) | main.tex Def 1, Lemma 1; proof in App. proofs | correct; nu must be defined at unreachable histories; R_sigma must be a subgame value | Def 1: "nu maps every public history, reachable or not, to [0,q]"; R_sigma defined as subgame value |
| 5/8 counterexample (coins visible to null) | App. proofs | correct | none |
| Prop. supermart (a), (b) | main.tex Prop; App. proofs | correct | none |
| Prop. supermart (c) minimality | same | gap: timing of the coin used at t | filtration pinned to coins used *before* the decision at t (otherwise fails: T = 1, promote w.p. alpha) |
| "smallest test supermartingale" (intro, novelty table) | intro bullet, novelty table | over-broad | rescoped: fixed gate, risk-to-go / alpha is the pointwise smallest certifying supermartingale |
| Thm 1 exact reduction; one-constraint corollary | Sec. 3; App. proofs | correct | none |
| Thm 2 dyadic lattice | Sec. 3; App. proofs | correct | none |
| Rational cap q = a/b | intro bullet; App. proofs | gap: cited Cor. finite (q = 1/2 only) | citation -> Thm lattice; appendix paragraph "Rational cap" (b^B divides N) |
| Cor. sandwich L <= V* | Sec. 3 | gap: grid exactness for the interpolated programme | proof paragraph added after the proof of Cor. finite |
| Thm evlattice (a)-(d), automata extension | app_evlattice.tex | correct, self-contained | none |

**Not covered by this audit (for the human reader):** the O(N log N) per-row cost claim in Cor. sandwich; the
evidence-bar theorem in `app_evidence.tex`.

**Numerical support:** 40 tests in `tests/paper4/test_risk_budget_dp_evidence.py` (exact risk, admissibility,
strategy-tree LP agreement ~1e-15); 760 cells / 41,162 value rows checked for lattice violations
(`results/lattice_assumptions.json`); earlier review `PROOF_REVIEW.md`.

**Ask of the human reader:** confirm or reject each "correct" row; in particular Prop. supermart (c), the
rational-cap paragraph and the proof of Cor. sandwich, which are the newest text (proposed by the model reviewer,
not independently reviewed).

## Second review (Codex, 2026-12-11)

Reviewed only the newly inserted text. Null definition / subgame risk-to-go: correct. Rational cap: correct.
Prop. supermart (c): gap-fixable (pointwise minimality on unreachable histories does not follow); fixed to 'almost
surely under each nu' with a pasting argument via the maximiser of (b). Cor. sandwich lower bound: gap-fixable (the
grid-computed post-promotion value P also needs a lower-bound argument); fixed by a backward induction showing
P_hat <= P. All four now reviewed by two different models; the human read (1.5) is still open.
