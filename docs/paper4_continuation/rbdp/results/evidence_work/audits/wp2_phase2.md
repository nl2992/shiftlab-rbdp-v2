# Phase 2: the draft's own proofs, step by step

No step is FALSE. Two statement-level wording changes (S1, S2), two proof-text wording fixes (P1, P2). The rest is optional clarity (O1-O4).

## Posterior bounds: CONFIRMED
|psi_s(x)|<=(|x|+a)/(1+a|x|)<=|x|+a; xi_i<=a/(1-r); a|x_i|<=kappa; D_m<=(1+kappa)^{m-1}.

## (i-a) CONFIRMED
Leaf decomposition per seed is right. x_n+a>=0: (g+ax_n)r^2/(1-r^2)<=G_1+kappa r^2/(1-r^2). x_n+a<0: a|x_n+a|=a|x_n|-g<=kappa-g; r(kappa-g)<=gr^2+kappa r^2 iff kappa r(1-r)<=gr+gr^2; LHS=gr^2. OK. Loss version: sum=Sigma(a rho^j(x_n-a))^+<=ar(|x_n|+a)/(1-r^2) whatever the sign, also the factor 1-ax_n<=1+kappa; n=1 gives G_0.

## (i-b) CONFIRMED (proof); S1 on the statement
- Induction. The weights: R(h)=pi+(1-pi)[(1-kq)R_0+kq m], so each branch's risk averages to w and the saving is bounded branchwise: mixing is fine, at the root too. Relaxing w_+<=1 is safe for an upper bound. Vertices (0,0),(w,0),(w,w),(0,2w), nonnegative coefficients: correct.
- (0,2w): (u+v)^+<=u^++v^+ covers x<-a and x>0 uniformly. For x<=0 the condition is LHS<=0<=v_1-G_1. For x>0, n<=B-1 and ax<=kappa on reachable states; (E.9) gives (B-2)v_1<=1+(1-r)/(2(1+r)), enough. ((E.9) with B-2 in place of B-1 would do.)
- (E.8)=>(E.9): sum=(1+r-2r^2)/(2(1-r^2))=(1+2r)/(2(1+r))<1. OK.
- (E.10): |x_i|<=r^L a/(1-r)<=a for all r<1; then the increment (E.4) is linear, E|x_{i+1}|=r^L a, T-u_i>=L. OK, confirmed by exact enumeration (r to .97).
- A_2<=A_1 is exactly (E.8). A_n formula and h right; kappa h<=2r^2/(1-r^2) iff kappa<=r/(1-r). OK (also checked on 3*10^5 random parameter points).
- Attainment for alpha<=1/2 right (O2 on spacing).
- S1 (statement; was W1). Wording: "then $\lim_T\mathrm{VOI}_{\mathrm{causal}}=\dots$. For $\alpha\in(0,1]$, $\liminf_T\Delta_1\ge\dots$". The proof uses (E.8) or B=1 for the last sentence (max A_n=A_1). So the proof is right; the statement should say so, since read alone it is false (g=.5,r=.6,B=4,alpha=.5: Delta_1<=.04219<.046875). Replacement:
  `Under the same condition ($B=1$ or \textup{(E.8)}), $\liminf_T\Delta_1\ge\dfrac{\alpha gr}{2(1+r)}$ for every $\alpha\in(0,1]$.`
  Optional strengthening: lim VOI_causal = alpha B v_1 is proved here for all alpha in (0,1].

## (i-c) CONFIRMED.

## (ii) CONFIRMED
- (E.11). p_i>=0: positive x_{i+1} needs even gap, <=r^2. p_i<0 => x_i<-a, 0<f_i<1, f_i|p_i|=|x_i|-a, f_if_{i+1}<=1-a|x_i|+ar(|x_i|-a)<1. Run: f_i..f_{j-1}<1 and f_jf_{j+1}<1. Runs cannot contain 1 (p_1=a). Run blocks {i..j+1} are disjoint (p_{j+1}>=0 by maximality, so j+1 starts no run); any other l has p_{l-1}>=0 or l=1. A run ending at k has no successor; then all its factors are <1 anyway (O3). 6*10^4 random paths (r to .9999, a to .01, 47577 runs, 10909 with p_k<0): no violation.
- Leaves/mixing: pure plan = one leaf; Kuhn mixture, sum mu_i2^{-k_i}<=alpha (only i.i.d. risk needed); Jensen with the remaining weight at 0; p*_k<=1/2; V(h)<=ar/(1-r^2)+Bv_1 (|x_h|<=1, worst parity). Share: the numerator over VOI<=Bv_1 (if the numerator is negative the O(1/B) claim is vacuous since the share is >=0).

## (iii-a) CONFIRMED in substance; P1 wording
- Risk: 1+lambda(2p-1)<=1 for p<=1/2. OK. Unbet labels have factor 1.
- Win probability: before a pair |x|=O(r^L); after a win ar^2 -> (1+gr^2)/2; after a loss (gap 1) ar -> (1+gr)/2>=(1+lambda)/2. Full-history conditional up to O(r^L). Correct (no last-label fallacy).
- Wald: limit law has i.i.d. pairs, bounded increments, positive drift => EN finite; KL>=lambda^2/2; overshoot log M<=log(1+lambda)<log 2. EN<=N_alpha/2.
- Truncation: {N=n}, 2n<=B, depends on at most B/2 pairs; saving is a bounded function of finitely many labels, so laws converge for fixed B. 2N>B: saves 0>=(B-2N)v_1. OK. T first, then L.
- Waiting is free (c=k=0) and takes at most one more round as signs alternate. T>=(B+1)(L+3) suffices.
- P1. "If fewer than two labels are left, never promote." Literally this also blocks promotion if M>=1 is reached with 0 or 1 label left. On {2N=B-1} the claimed saving v_1 would then be lost. The intended order (stop rule first) is clear; say it:
  `If $M<1$ and fewer than two labels are left, stop querying and never promote.`

## (iii-b) CONFIRMED for m<=B; S2 statement, P2 proof text
- S2 (statement; was W2): confirmed against the wording. "For every $B$" and part 3 put no limit on m. For m>B, no leaf exists, Delta_m=VOI_causal<=Bv_1, and the bound fails for m large. The draft's "$V(h)\le\dots+(B-m)v_1$, total probability at most one" also needs B>=m. Replacement:
  `\item (Bars above the needed evidence.) For $m\le B$, $\liminf_T\Delta_m\ge\dots$`
  (Part 4 needs no such change; B<m is covered under (iii-c).)
- P2. "A test that queries all $B$ labels first has $m=B$, whatever its latest label." By the definition, evidence bar B requires the latest label to be a win. The leaf bound does not use it. Replacement:
  `The leaf bound does not use the latest label, so it also covers a test that queries all $B$ labels before it decides, with $B$ in place of $m$.`

## (iii-c) CONFIRMED
M rises only on a bet win, at most 1+lambda per pair, so at least ceil(log(1/alpha)/log(1+lambda)) pairs; hence at least that many labels (in fact twice as many: the bar is 2*ceil(.)). It waits without querying, so the latest label at promotion is the win. Bar m holds on every path (never-promoting paths vacuous), B<m included: then 2N>=2m>B surely, the gate never promotes, and 0>=B-2EN still holds. Delta_m<=N_alpha v_1 follows for every B. My phase-1 caution about lambda near 1 does not apply: this gate bets on pairs and needs only EN<=N_alpha/2.

## (iv) CONFIRMED (m<=B in part 3)
Envelope with v_1-c>0; (B-2N)(v_1-c)-2Nc=B(v_1-c)-2Nv_1; on {2N>B}: -Bc>=B(v_1-c)-2Nv_1. Pre-promotion costs only lower a restricted gate's saving. Share uses VOI_causal<=B(v_1-c).

## Optional clarity (proof text, no gap)
O1 (iii-a), after "up to $O(r^L)$": `Since $B$ is fixed, the law of the at most $B/2$ pairs converges to that of independent pairs, so below $N$ is computed under the limit law.`
O2 (2, gate; 1, gate): say that the first post-promotion query is also L rounds after the last label ("at $1+L,1+2L,\dots$"). At round 3 the increment would be v_1(1-r^2).
O3 (E.11): `(runs are taken among $i\le k-1$, so the successor exists; $p_1=a>0$)`.
O4: (E.9) may be weakened to $(B-2)v_1$ (B>=2). Part 1: "and $\rho<0$" is not needed for the formula for x_h, only for the parity of j.

## Changes to theorem statements: S1, S2. Proof text only: P1, P2 (O1-O4 optional).

## Numerics: chk3.py (E.11 runs, E.8=>E.9 and A_n, E.10 enumeration, 2E[N]/N_alpha<=.83).
## Files opened in phase 2: audit/wp2_2/draft.tex (path as allowed) and my own wp2_work files. The script path named in the draft's header was not opened. phase1.md unchanged.
