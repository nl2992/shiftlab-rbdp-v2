# Phase 2: draft.tex against phase1.md

Verdict: (a),(b),(c) of the theorem are true for both nulls and all k>=0,c>=0. (d) is true for q=1/2 with the base grid (N a multiple of 2^B); read
for the general rational q allowed by (c) it needs b^B | N, and is false with the base's N=10*2^B (counterexample at (e)). No base step is broken by z.

## Seven points
1 State. CONFIRMED. Same argument as mine: admissible set depends on (t,n,z) only. "So W_X is well defined" ok; many histories per z are covered.
  Kuhn sentence true, argument terse: "the equivalent behavioural strategy has the same support" holds at histories the mixed strategy reaches;
  elsewhere it is undefined. Optional (proof text only): append
    \emph{At histories the mixed strategy does not reach we set $\pi=0$; a pure strategy that never promotes first outside $A$ contributes none there, so the behavioural strategy is admissible.}
2 Risk recursion. CONFIRMED (proof). Statement: "Let $d=1$." vs the base's "Under the assumptions of Lemma lem:risk". The fresh-private-coin assumption is not
  restated; Definition def:null already hides the coins, and behavioural strategies toss fresh coins, so nothing false; align the hypothesis (statement, cosmetic):
    \emph{Let $X\in\{\mathrm{causal},\mathrm{IID}\}$ and assume the conditions of Lemma~\ref{lem:risk} ($d=1$, fresh private coins).}
  This also supplies the missing quantifier on X. "C_Q built from" omits the constraint m(w_0,w_1)<=w' and C_Q=+infty at n=0; add "as in Theorem~\ref{thm:reduction}".
3 Convexification. CONFIRMED, including the missing point (1,P) and nonincreasing f. The draft makes no claim that W(.,1) is the unconstrained value, so the w=1 pitfall
  is avoided. W allowances vs attainable risk: definition "risk-to-go at most w" is the right one; base's "taken with equality" is not repeated.
4 Concavity. CONFIRMED. (Infimum of linear functions over a beta-free set; z fixed.)
5 Lattice. CONFIRMED. Steps (ii),(iii),(v) indeed use only the listed properties, plus convexity of C_Q (provided by the hull paragraph) and L_{n-1} subset L_n. Nothing missing.
6 Sandwich. True statement (q=1/2), FIXABLE GAP in the proof; scope of q changes the STATEMENT.
  Quote: "Interpolation in $\beta$ bounds a concave function from below for each $z$, the Bellman operator is monotone". Missing: (i) the w-grid must be exact for the
  INTERPOLATED programme (otherwise restricting budgets raises the number and it is not a lower bound); (ii) P is interpolated too. Both true. Same omission in the base.
  Replacement (proof): 
    \emph{Interpolation in $\beta$, at fixed $(t,n,w,z)$, bounds a concave function from below, for $W_X$ and for the post-promotion value inside $P$. The interpolant is a convex combination, at the same $(n,z)$, of convex nonincreasing functions of $w$ with breakpoints in $L_n$, so the lattice argument applies to the interpolated programme and restricting budgets to a grid containing $L_B$ loses nothing. The Bellman operator is monotone, and $n$ and $z$ are tracked exactly, so the extracted policy is admissible; on branches of zero alternative probability it never promotes.}
  Upper-bound clause "its exactly evaluated cost is an upper bound if its risk is at most alpha": CONFIRMED.
7 States. See (c): true as the size of the programme / bound, not the exact needed count. FIXABLE wording, statement.

## Extra questions
(a) "The automaton may also read $t$ and the query decisions, since both are public; only finiteness is used, for the size of the programme."
  True remark, but not covered by the text as written: delta(z,y) acts only at released labels, A is a subset of Z x {0..B}, and C_N, the State step and the lattice step
  all keep z on a no-query step. Literally applied it gives a wrong value: rule "promote only after an unqueried round", Z={no,yes}, one regime e=9/10,c=k=0,T=2,w=1: true optimum
  skip then promote = 9/10+1/10 = 1; formula with z unchanged on skip = 9/5. With the definition amended the theorem is true, same proof
  (verified: 120 random cells with delta_t(z,o), o in {0,1,no query}, A_t, k,c>0, both nulls: DP=LP to 1e-15, breakpoints in L_n).
  Definition-level fix. Replacement:
    \emph{The automaton may also read $t$ and the query decisions, which are public: let $z'=\delta_t(z,o)$ with $o\in\{\varnothing,0,1\}$ ($\varnothing$: no query) and $A_t\subseteq Z\times\{0,\dots,B\}$, and use $W_X(t+1,\beta',n,\cdot,\delta_t(z,\varnothing))$ in $C_N$. The proof is unchanged: it uses only that the state is a function of the public history that is updated recursively. Finiteness of $Z$ affects the size of the programme.}
  (Finite horizon makes the reachable Z finite anyway. Nothing about the null changes.)
(b) "Constraints that depend on the belief would break part (b): the feasible set would depend on $\beta$."  Right reason, slightly overstated:
  only the concavity clause of (b) (hence the lower bound in (d)) can fail; (a),(c), convexity and monotonicity in w remain; some belief rules are harmless (always true).
  Counterexample to concavity: T=1,k=0,w=1,e=(.1,.9), rule beta>=3/4: W(.74)=.692,W(.76)=.292, chord .492 > W(.75)=.3. Replacement:
    \emph{A rule on the current belief can destroy concavity in $\beta$, and with it the lower bound in (d), because the feasible set then depends on $\beta$; the other parts do not use concavity.}
(c) "with $T(B+1)G(N+1)|Z|$ states." Valid upper bound and the size of the full table; not the exact number needed. Exact: reachable triples (t,n,z) number
  sum_{t=1}^T sum_{j=0}^{min(B,t-1)} |Z_j| (j labels released, Z_j = states reachable by exactly j labels), times G(N+1); e.g. ones-count automaton with B=6,T=64,|Z|=7: 1680 vs 3136.
  Post-promotion tables (2T(B+1)G) are separate, as in the base count. Replacement (statement): "with at most $T(B+1)G(N+1)|Z|$ states (only $z$ reachable after exactly $B-n$ labels, $B-n\le t-1$, are needed)".
(d) "the released count from $n$": HANDLED. n and B-n are in bijection, the count after i more labels is B-n+i, so A's second coordinate along any continuation is determined by (n, word). Correct; W carries n and (z,B-n) is tested. n is not replaced by min(n,T-t).
(e) The phrase "cannot be lowered to f(1)" does not occur in the draft; the actual words are "Step (iv) holds whether or not $f(1)$ is lowered to $P$, since $1\in L_n$." CORRECT: if P is present the only discontinuity is at 1, an endpoint in L_n; if absent f is
  continuous and there is nothing to check. (Step (iv) treats x in (0,1) anyway.)
  General-q sandwich: the draft's (d) cites cor:sandwich, whose grid is cor:finite with q=1/2, N=10*2^B. Since (c) is for rational q=a/b, (d) should say which grid.
  Counterexample to "N=10*2^B" at q=2/3: B=1,N=20,T=2, one regime e=9/10,c=k=0, last label must be a win (Z={loss,win}, A={(win,1)}), alpha=2/3, both nulls. Exact W=27/25=1.08 (generic DP and LP); grid-restricted value 138/125=1.104 > V, so it is not a lower bound (one regime: no belief error).
  With N a multiple of 3 it is exact (27/25). Replacement in (d):
    \emph{For $q=a/b$ and a budget grid $\{j/N\}$ with $b^B\mid N$ ($2^B\mid N$ for $q=1/2$), the certified sandwich of Corollary~\ref{cor:sandwich} holds, with at most $T(B+1)G(N+1)|Z|$ states.}
  This is true for general q (phase1 point 5: the restricted programme has the exact W after the hull).
(f) Both nulls: yes. Draft's proof invokes (ii) (iid) and (iii) (adaptive) with z-free hypotheses. k>0 enters only through P, c>0 only as a constant in C_Q; neither interacts with z. Verified k>0,c>0 in the 120 cells above and, with random k,c, in phase 1.

## Numerical-checks paragraph (not verified: I may not open the tests)
"the exact adaptive risk is at most alpha" holds for policies of the causal programme; the i.i.d. programme's policy need not satisfy it (its risk under its own null is <= alpha).
The sentence covers "both nulls", so say "the risk under the null solved for". "a stronger rule never lowers the optimal cost" is a true theorem (smaller admissible set, product automaton).

## What changes what
Theorem statement: (d) grid/q scope (real); "at most" (wording); hypotheses line/X quantifier/n=0 convention (cosmetic). Definition-level: remark (a) on t and query decisions.
Proof text only: sandwich omission, Kuhn on unreached histories. Remark text: (b) wording. Nothing in (a),(b),(c) of the theorem is false.
Wrong statements: (d) with q != 1/2 if the base grid is used; the t/query remark under the literal definition. Incomplete arguments for true statements: sandwich; Kuhn (terse).
Convention shared with the base: 0*W=0 when P(y|beta)=0 (beta_y undefined); harmless.
Files: draft.tex (this phase); own scripts check.py, check3.py; check.py is read by check3.py.
