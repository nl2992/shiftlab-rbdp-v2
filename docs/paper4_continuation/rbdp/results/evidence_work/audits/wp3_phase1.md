# Phase 1: independent derivation (evidence automaton added to the risk-budget DP)

Notation. m = B-n = labels released. `z` after a word u: delta*(z,u). Ok(n,z) means (z,B-n) in A.
m(.,.) the risk combiner of Lemma lem:risk. P(t,n,beta) as in base; W = W_{X,A}(t,beta,n,z,w).
R(h) = worst-case risk-to-go. rho(t,n,z) = largest worst-case risk of any admissible continuation:
rho(T+1)=0; rho=1 if Ok(n,z); else max{rho(t+1,n,z), m(rho(t+1,n-1,d(z,0)), rho(t+1,n-1,d(z,1)))} (second term only if n>0).
"live" = rho>0, "dead" = rho=0.

Headline theorem. V*_{X,A}=W(1,beta_1,B,z0,alpha); W(T+1)=0; W(t,beta,n,z,.) is the lower convex hull on [0,1] of
 f(w)=min{C_N(w),C_Q(w)} for w<1 and f(1)=min{C_N(1),C_Q(1),P if Ok(n,z)},
 C_N(w)=pos(beta)+W(t+1,beta',n,z,w),
 C_Q(w)=pos(beta)+c+min_{m(w0,w1)<=w} sum_y P(y|beta) W(t+1,beta_y,n-1,delta(z,y),w_y)  (+inf if n=0; 0*W:=0 if P(y|beta)=0).
All seven points hold, with the changes noted. No counterexample found to any of them when stated with z.

## 1. State: (t,beta,n,z,w). PROVED (and z cannot be dropped)
Continuation strategy at h = map from continuation words (over {∅,0,1}, length < T-t+1, at most n labels) to (pi,kappa), plus a
post-promotion plan. Such a word g leads to count m(h)+|g|_labels and state delta*(z(h), labels of g). So the admissibility
condition "pi(hg)=0 unless (z(hg),B-n(hg)) in A" is a condition on (g, n(h), z(h)) only. Histories with the same (t,n,z) therefore
have literally the same set Sigma(t,n,z) of admissible continuations, however many histories reach z, whatever their beliefs.
Base step (b)'s sentence "two histories with the same (t,n) admit the same continuation strategies" is FALSE here; with (t,n,z) it is true.
- Cost from h: for a fixed element of Sigma it is a function of beta(h) only (filter). z carries no information on S_t beyond beta;
  z matters only through Sigma. P does not depend on z (nothing is restricted after the first promotion).
- Risk of a fixed element of Sigma is independent of beta and of h.
- Continuations at distinct successors are chosen independently: admissibility is a product (historywise) constraint, pi=0 at some nodes.
- Kuhn: if every pure strategy in the support of a mixed one is admissible, the equivalent behavioural strategy has
  pi(h)=conditional probability of "promote at h"=0 at inadmissible h; at h unreachable under the learner's own moves set pi=0.
  Conversely a behavioural admissible strategy is a mixture of admissible pure ones. So behavioural strategies suffice.
- Counterexample to dropping z: T=2,B=1,k=c=0, one regime e=9/10, z=last label, A={(1,1)}. After one query, histories "0" and "1" have
  identical (t,beta,n)=(2,.,0) but W(2,n=0,z=1,w=1)=1/10 and W(2,n=0,z=0,w=1)=9/10.
- n cannot be dropped unless Z encodes the count: A and the remaining label budget use it. Replacing n by
  min(n,T-t) is valid for P and for the lattice depth, but not as a state reduction for W, since A reads B-n (the base does not do this merge).
- Zero alternative probability. "Never promotes" should be read pathwise (pi(h)=0 at every inadmissible h). An "a.s. under the alternative"
  reading gives the same value: such h contributes 0 to cost, and replacing the plan there by never-promote cannot raise risk.
  beta_y is undefined when P(y|beta)=0; its term is 0 and w_y=0 (never promote) is always feasible. The *null* may give such an h positive
  probability, so an executable policy must still specify something admissible there (never promote is safe, risk 0).
- Never-promote is admissible, so the feasible set is nonempty for all w>=0 and all z. Attainment: the product of [0,1]'s (some pi fixed
  at 0) is compact, risk and cost continuous.
- W is defined for every (beta,n,z), reachable or not; that is what the induction and the belief grid need.
Sufficient, not minimal: z's equivalent for all futures (layered Myhill-Nerode) can be merged.

## 2. Risk recursion. PROVED, verbatim
R(h)=pi+(1-pi)[(1-kappa)R(h∅)+kappa m(R(h0),R(h1))], with pi(h)=0 when not Ok. The base proof uses: null class is a product over
histories (unchanged); linearity in p on [0,q]; private fresh coins; d=1. The constraint is on the learner only, and is itself a product
over histories. z is a function of the public history, so the null "seeing z" adds nothing. Null-probability-zero histories: R is the
risk of the continuation plan, so no conditioning issue; p in {0,q} handles them.
In budget form: dR needs only w_∅=w', m(w0,w1)<=w'. d=1 is also what makes "released count = B-n".
What changes: actual risk attains exactly [0,rho(t,n,z)], (scale all promotion probabilities continuously), not always [0,1]. rho in
L_{min(n,T-t)} by its recursion. Budgets must be read as ALLOWANCES (risk <= w). With that reading nothing else changes.

## 3. Convexification. PROVED
Lemma weights (pi,(1-pi)(1-kappa),(1-pi)kappa) fill the 3-simplex if Ok, and the face pi=0 (2 points, weights 1-kappa,kappa) otherwise.
- Promotion missing: the candidates are two convex nonincreasing functions on all of [0,1]; W=hull(min(C_N,C_Q)). The hull is still needed
  (they cross). No discontinuity at 1 remains. Put P=+inf and the base text applies.
- Nonincreasing: f nonincreasing on [0,1) and f(1)<=f(1-), so the hull g has min at 1 and, being convex, is nonincreasing; hence
  "mean abscissa <= w" equals "= w" for allowances. It is continuous on [0,1] (line from (0,f(0)) to (1,f(1)) above, f(1) below).
- C_Q convex: sum of two convex functions in SEPARATE variables over the convex set {m(w0,w1)<=w}. Using W(...,delta(z,0),.) and
  W(...,delta(z,1),.) breaks nothing: no step compares the two (the base already has beta_0 != beta_1).
- Two budgets on the same branch: R of a mixture <= mixture of R's (Kuhn + convexity of sup), and W convex, so redundant/safe.
- Value at w=1. W(.,1)=f(1)=min over *admissible* strategies without risk limit. It equals the base unconstrained DP only if restrictions are
  not binding. A=∅: W(w)=never-promote cost for every w incl. 1. In general W is flat on [rho(t,n,z),1]; if alpha>=rho(1,B,z0) the risk
  constraint is void. Base wording "risk constraint may be taken with equality" is then only true of allowances
  (already true in the base at T+1, where risk is 0 but the allowance ranges over [0,1]).
- w=0: W(.,0)=never-promote cost. With q in (0,1) every label word has positive probability under p=q, so risk 0 forces promotion
  probability 0 at every node the strategy can reach. Same for all z.

## 4. Concavity in beta at fixed (t,n,z,w). PROVED
W=min over {sigma in Sigma(t,n,z): R(sigma)<=w} of a function linear in beta (sigma is a map on words, not on beliefs; includes
post-promotion plan). The index set depends on (t,n,z,w), not beta. Infimum of linear functions on the simplex: concave; also
Lipschitz/continuous. No relation across different z is claimed, none is needed, and interpolating across z would be meaningless.
The proof would fail if admissibility read the belief (then Sigma depends on beta); an automaton on labels does not.

## 5. Lattice. PROVED: breakpoints of W(t,beta,n,z,.) lie in L_n for every z
Properties used, all z-free: (a) continuation functions convex, nonincreasing, PL on [0,1] with breakpoints in L_{n-1}; (b) split weights
(1-q),q from the null. g_0,g_1 are never compared.
Independent proof (no staircase or crossing analysis). Say "envelope(S)" for the lower convex envelope of a finite point set whose
abscissas include 0 and 1. Claim: W=envelope of finitely many points with abscissas in L_n.
 - N: shift of the envelope at (t+1,beta',n,z): abscissas in L_n.
 - Q: let g_y=P(y|beta)W(t+1,beta_y,n-1,delta(z,y),.), breakpoint sets X_y (with 0,1) in L_{n-1}; l=(1-q)w0+qw1.
   Monotonicity makes l=w' wlog: raise w1 to equality or to 1, then w0 (if w1=1 and l<w' then w0<(w'-q)/(1-q)<=w', so the cap is kept).
   With l=w', the adaptive cap w0<=w' is the same as w0<=w1. So C_Q-pos-c=min{g0+g1 : (w0,w1) in D, l=w'},
   D=square (iid) or triangle w0<=w1 (adaptive). The lines w0=x (x in X_0), w1=y (y in X_1) cut D into convex cells on which g0+g1 is affine.
   A minimiser is a convex combination of vertices of its cell, so (w',C) is in the hull of {(l(v),(g0+g1)(v))}; by joint convexity no hull
   point is below C. Hence C_Q is the envelope of the vertex points. Vertices: (x,y), l=(1-q)x+qy in L_n; on the diagonal (x,x),(y,y),
   l=x or y in L_{n-1} subset L_n.
 - Promote: point (1,P) if Ok; 1 in L_n.
 - Hull: hull of a union of envelopes is the envelope of the union of the point sets. Breakpoints are among the abscissas. QED.
 n=0: X={0,1}, so {0,1}=L_0 whether or not Ok; not Ok forever => constant.
The base staircase proof also transfers word for word; dropping P only removes the discontinuity at 1. I checked (ii)-(v) including ties,
zero weights (flat unit piece), w_1 pinned at 1, and the crossing argument, and found no gap that z opens.
Sharper, also proved: L_{min(n,T-t)} (a label bought at T is useless, so W(T) is linear), and the z-dependent set
S(t,n,z)={0,1} if dead, else S(t+1,n,z) ∪ {(1-q)x+qy: x in S(t+1,n-1,d(z,0)), y in S(t+1,n-1,d(z,1))} ∪ [adaptive] both of those sets.
Grid corollary: let the budget grid G contain L_B (e.g. {j/N}, b^B | N). The programme restricted to G budgets, with the hull taken, has
value exactly W on [0,1], for EVERY rational q, not only 1/2. Proof: by induction continuation values are exact on G; at each vertex above
(x,y,diagonal in G) restricted f is exact; elsewhere restricted f >= f; so the hulls agree. Caveat: for q != 1/2 the restricted C_Q itself can exceed the
true C_Q at a grid point (the best split is off-grid: seen in 23/40 cells in my mix of q); only its hull/W is exact. So implementations
must hull (or merge PL functions), and claims about "C_Q exact at every grid point" are for q=1/2 only.
Grid-size: N=10*2^B is for q=1/2; general q needs b^B | N. alpha off G: linear interpolation, exact.

## 6. Sandwich. PROVED, with conditions
Lower. Let I be interpolation on the belief grid, separately for each (t,n,z,w). Define W^L_t=T_t(I W^L_{t+1}) on grid beliefs, P^L likewise.
Induction at fixed z: W^L<=W, so I W^L<=I W<=W (concavity, point 4); T (min, hull, adding nonneg multiples, feasible sets unchanged)
is monotone, and z'=delta(z,y) is exact, so T(I W^L)<=T W=W. Also P^L<=P (post-promotion value is concave; interpolate it too).
 Needed and not said in the base: the w-minimisation must be exact FOR THE INTERPOLATED programme, otherwise w-restriction raises the number.
 It is: I W^L(.,beta,n,z,.) is a convex combination, over grid beliefs at the same (n,z), of convex nonincreasing PL functions with breakpoints in
 L_n, so point 5 applies verbatim. (Interpolating across z or n would break both.)
 Root: evaluate T at beta_1 (or interpolate); w=alpha by linear interpolation.
Upper. The extracted policy carries (beta exact,n,z exact,w): hull of f_z at the current beta with continuation I W^L, mix two hull vertices,
 pass w_∅ or (w0,w1). (i) admissible: (1,P) is a candidate only if Ok(n,z), and (n,z) is exact; (ii) R<=allowance by backward induction from
 Lemma lem:risk (hidden coin between two budgets on a branch: R(mix)<=mix of R, still fine); so risk<=alpha automatically in exact arithmetic
 and U=exact cost >= V*_{X,A}. Conditions: evaluated post-promotion plan must be an actual plan; behaviour on zero-alt-probability branches must
 be defined and within (A, w_y), e.g. never promote; floating-point: check evaluated risk<=alpha and treat L as rigorous only up to rounding.
 The base's hypothesis "if its risk is at most alpha" is a harmless runtime check; add "and it is admissible" (which must be strict, not numerical).
 No statement V*_X<=... is lost: V*_X<=V*_{X,A}<=C_0, monotone in A; V_causal,A>=V_iid,A.
U=L is not implied; gap is the belief grid only (in exact arithmetic).

## 7. Number of states. PROVED, exact counts
Z_j={z reachable from z0 by exactly j labels}; Z_0={z0}, Z_{j+1}=delta(Z_j,{0,1}); |Z_j|<=min(|Z|,2^j).
Reachable (t,n,z): exactly n=B-j, z in Z_j, 0<=j<=min(B,t-1) (query in rounds 1..j then skip; every word of length j occurs, with positive
null probability; a word may have zero alternative probability, in which case it can be pruned too). So
  states = G(N+1) * sum_{t=1}^T sum_{j=0}^{min(B,t-1)} |Z_j|   <=  G(N+1) T sum_{j=0}^B |Z_j|   <=  T(B+1)|Z| G(N+1).
(The T sum_j |Z_j| form is the natural analogue of the base's T(B+1)G(N+1), which itself ignores j<=t-1; safe as upper bounds.) In a word: extra factor = average
|Z_j|, not |Z|; e.g. ones-count automaton |Z_j|=j+1, sum=(B+1)(B+2)/2.
If Z encodes the count, (n,z) reduces to reachable z. Further exact reductions: dead (rho=0) triples need no w and no belief grid (closed
form never-promote cost sum_{s>=t} E pos, linear in beta); merge future-equivalent z. Live and reachable = (t,j,z) with z in Z_j and some
word y, |y|<=min(n,T-t), with (delta*(z,y), j+|y|) in A.
Add, outside the factor: post-promotion tables 2*T(B+1)G (deployed model 0/1; no z, no w); lower order. Cost per backward step and belief row per (n,z) is as in
the base: O(N) merges + hull (O(N log N) certainly). z adds only the two lookups delta(z,0),delta(z,1).

## Base proofs: what I doubt
Mathematically solid for Lemma lem:risk, thm:reduction, thm:lattice (i)-(vi), cor:finite (also true for general q as above), cor:sandwich. The 5/8 remark
is right if "plan" = two independent pre-drawn coins for the two labels (1/4*(0+1/2+1+1)=5/8). Minor:
 a. (b): same (t,n) -> must become (t,n,z) in the extension. Correct in the base.
 b. (d) "risk constraint may be taken with equality": true for allowances, not actual risk (false at T+1 already; pervasive with A).
 c. Prop supermart, last sentence: min(1,alpha E_t) is a supermartingale under every nu if E is a test supermartingale (and stopped at promotion), but not for a general
    e-process, which has no conditional guarantee. Counterexample, q=1/2, alpha=1/2: query at t=1 only, promote iff Y=1; the test martingale-type
    process U=(1,2Y) is a supermartingale under every nu; the e-process E=(1/2,2Y) (dominated by U) promotes at E>=1/alpha, but alpha E_1=1/4 < M_1=1/2. With an
    intermediate time the same happens with E_1=1. (Definition used: E>=0 with E_nu[E_tau]<=1 for all
    stopping times tau and all nu; here E[2Y]=2p<=1. N=min(1,alpha E) has N_1=1/4 < E[N_2]=p=1/2 under p=1/2.) Outside the seven points. Wording "wealth" suggests test supermartingale; say so. Not used in the seven points.
 d. cor:sandwich does not say that P is interpolated too (lower bound holds by concavity of the post-promotion value), nor that the lattice holds for the
    INTERPOLATED programme; both are true (point 6) and one sentence fixes it. State count omits post-promotion tables and the time restriction.
 e. Not a fault of the base: there W(.,1) equals the unconstrained optimum; that fact must not be reused in the extension (point 3).

## Numerical checks (exact Fractions DP vs HiGHS LP on realisation-weight sequence form; scripts check.py, check2.py here)
 - 240 random cells (T<=4,B<=3,|Z|<=3, random delta/A, iid and adaptive, q in {1/2,1/3,2/3,2/5}, some e in {0,1}): DP=LP to 1e-15; breakpoints in
   L_{min(n,T-t)} and in S(t,n,z) at every solved state (exact test); nonincreasing; flat from rho; 1144 solved states have rho<1; concavity in beta at fixed
   (t,n,z,w) exact; L<=V*<=U with admissible policy, exact risk<=alpha, 4-point belief grid (gap up to 0.087, strictly positive in 43 cells); interpolated
   programme's breakpoints in the lattice too. Interior breakpoints are not plentiful in the first batch (98); a second batch has 60 cells
   each with root kinks (T=4,B=3; 122 kinks): DP=LP to 1e-15, all in L_3.
 - Restricted w-grid {j/b^B}, 40 cells with root kinks, q in {1/2,1/3,2/3}: W exact at all tested w in all 40; with b^B+1 intervals, worse in all 40.
 - State count formula equals enumeration in 300 random automata; ones-count automaton (B=6,T=64, A={ones>=4}): 1680 reachable, 1060 live, vs 3136 = T(B+1)|Z|,
   448 = base T(B+1).
Not covered numerically: K>2 regimes, d>1 (out of scope), large T.
Files opened: problem.md, base_paper.tex (in wp3_1). Own scripts only otherwise.
