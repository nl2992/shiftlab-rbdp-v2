# AI proof audits of WP3 and WP2 (2026-11-30)
Two fresh reviewer agents, two phases each: the problem/statement first, the draft proof only afterwards. They report reading only their
packets (instruction, not a technical block); the session auto-loaded memory and git-status text into their context.
This is an AI audit, not independent human review. Reports: `wp{2,3}_phase{1,2}.md`; scripts alongside.

## Verdicts
WP3 (`drafts/app_evidence_lattice.tex`): (a)-(c) true as written, both nulls, all k, c >= 0; (d) true at q = 1/2, needs scope.
All seven points confirmed or repaired (sandwich and state count are wording/scope fixes).
WP2 (`drafts/app_evidence_v2.tex`): evidence2 parts 1-3, evidence3 parts 1-4 and the query-cost paragraph confirmed; no step false.

## Edits (items 1-9, O1-O4 and the Kuhn sentence applied to the drafts 2026-11-30)
Statement changes
1. WP3 (d): for q = a/b, grid {j/N} with b^B | N; "at most T(B+1)G(N+1)|Z|". [checked: q = 2/3, B = 1, N = 20 gives 1.104 > 1.08]
2. WP2 evidence2(2): last sentence under "B = 1 or (E.8)". [checked: g=.5, r=.6, B=4, alpha=.5: gap .04219 < .046875]
3. WP2 evidence3(3): m <= B. [checked: otherwise bound exceeds B v_1]
Remarks and wording
4. WP3: "may also read t and the query decisions" needs delta_t(z,o), o in {none,0,1}. [checked by hand: 1 vs 9/5]
5. WP3: belief rules "can" break concavity. [checked by hand: chord .492 > W(.75) = .3]
6. WP3: hypothesis line and X; numerical-checks paragraph says adaptive risk, true for the causal solution.
Proof text
7. WP3 sandwich: w-grid is lossless for the interpolated programme; P is interpolated too.
8. WP2 betting gate: "If M < 1 and fewer than two labels are left, stop querying and never promote."
9. WP2: the "queries all B labels" remark should say the leaf bound does not use the latest label.
10. Optional clarity: WP2 O1-O4 and the Kuhn sentence (WP3).
Strengthening (applied): lim VOI_causal = alpha B v_1 for every alpha in (0,1] is already proved by the draft (the alpha <= 1/2 is
needed only for the exact Delta_1).

## Current manuscript (not edited)
`prop:supermart`, last sentence of the proof of (c), and the line after it: "e-process gate" should be a test supermartingale
(a general e-process need not satisfy alpha E_t >= M_t; q = alpha = 1/2, E = (1/2, 2Y) gives 1/4 < 1/2). [checked by hand]

## Notes on the applied edits
* Item 6: the test asserts the adaptive risk only for the adaptive policies, so the sentence now says that.
* Item 7: the sentence that the grid leaves the hull unchanged (controls at breakpoints lie in L_{n-1}) was written while editing, from
  the phase-1 argument; it has not been re-audited. The reviewer's exact tests of that fact: 40 cells, b^B intervals exact.
* main.tex not edited.
* Strengthened claims added 2026-11-30 at the author's request, checked by hand: VOI_causal limit alpha B v_1 for every alpha under
  (E.9) (B-2 in place of B-1; E.8 implies it); T-limits exist; pi-bar multiplies the ar/(1-r^2) term in evidence3(2); WP3 lattice depth
  min(n, T-t). `check_e9.py`: VOI/limit never above 1 under (E.9) in 12 (cell, alpha) pairs at T = 12, 40; above 1 in some cells outside it.
