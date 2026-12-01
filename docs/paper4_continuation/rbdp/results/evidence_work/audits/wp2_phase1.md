# Phase 1: independent audit of evidence2 / evidence3

Verdict: everything is proved, subject to wording repairs (W1, W2 below).
(W1) evidence2 part 2, last sentence, needs "(E.8) or B=1" to be read as still in force; without it the sentence is false (counterexample).
(W2) evidence3 part 3 needs m<=B.

Notation. A path with n labels: unnormalised filter D_n (likelihood ratio to i.i.d. 1/2), U_n = D_n x_n, x_n = spin mean at the last query time just after its sign.
With z=rho^gap: D' = D + a s z U, U' = zU + a s D; |U|<=D; D_0=D_1=1, U_0=0. Phi(x)=sum_{j>=1}(a rho^j x)^+ = a|x| r^2/(1-r^2) if x>0, a|x| r/(1-r^2) if x<0.
F_t(x_t) <= Phi(x_n) for every promotion time t>=u_n+1 (it is a tail of the same sum).
M: for a fixed private seed, change of measure gives gain <= E_iid[ 1{first prom.} D_n (F + (B-n) v_1) ] (*) by Step 3. Since the DP risk of the seed-averaged strategy is the averaged risk, seeds average out.
Limits: V's are nondecreasing in T (play the T-strategy then stay at the incumbent, k=0) and bounded by Bv_1, so lim_T exists for VOI_causal and every VOI_m, VOI^s. So lim = liminf = limsup throughout.

## (v) Steps 1-3: proved
E.2/E.3: spins are initial spin times i.i.d. transition signs; odd moments vanish by the symmetric start. Times are fixed on a cylinder once the seed is fixed.
Step 2: x=B^2 r < B^2/(16(B+2)H_B) <= 1/528 (max at B=1). C(B,2q)<=B^{2q}. Older singletons: sum_{i<m} sum_{n>u_m} r^{n-u_i}/r <= r/(1-r)^2 <= 2Br (only needed for B>=2). Odd sets of size 2q+1: <= C(B,2q+1) g^q r^q/(1-r), summed <= 4B^3 r. (This bounds the NUMERATOR of (E.3), the division by D_m is separate.)
E.4: z^+=(z+|z|)/2, E psi = x, E|psi| = sum_s |x+as|/2 = max(|x|,a). Holds for |x|>a too (RHS 0).
Envelope: induction as written; b=0: W=F. The query on the promotion round is covered, the terminal query is worthless. With query cost c<v_1: v_1 -> v_1-c.

## (i-a) evidence2 part 1: proved, all r,g in (0,1), alpha in (0,1]
Majorants d_n, y_n (d_n>=D_n, y_n>=|U_n|): d_{n+1}=d_n+a r y_n, y_{n+1}=r y_n+a d_n, d_0=1,y_0=0 (d_1=1).
a r y_n = sum_{i<=n} g r^{n-i+1} d_{i-1} <= kappa d_{n-1}. So d_{n+1}<=(1+kappa)d_n, d_n<=(1+kappa)^{n-1}, n>=1. That handles D_n (B-n)v_1.
For n>=2 set d=(1+kappa)^{n-2} >= D_{n-1}, and Z=zU_{n-1}, a|Z| <= a r y_{n-1} <= kappa d. Last label a win: U_n=Z+aD_{n-1}.
- U_n>=0: D_nPhi = aU_n r^2/(1-r^2) <= (g d+kappa d) r^2/(1-r^2).
- U_n<0 (possible: r>a): D_nPhi = (a|Z|-gD_{n-1}) r/(1-r^2) <= kappa d r/(1-r^2), and kappa r = kappa r^2 + kappa r(1-r) = kappa r^2+g r^2. Same bound.
Both = d[G_1+kappa r^2/(1-r^2)]. Last label a loss: |U_n|<=g-version, worst parity r: d[G_0+kappa r/(1-r^2)].
n=1: D_1=1, Phi=G_1 (or G_0). Then (*) and P_iid(promotion)<=alpha. Only the i.i.d. risk is used. Brute force over 2*10^5 random paths (r to 0.999, gaps of both parities): no violation.

## (i-b) evidence2 part 2: proved (and slightly more)
Upper bound VOI_causal <= alpha B v_1, every T, every alpha in (0,1], whenever (B-2)v_1<=1 (weaker than E.8, which gives (B-2)v_1 <= 1/2):
L(h)=D(F_t(x)+(B-n)v_1). Step 3 gives (L(h1)+L(h0))/2 <= L(h), and L does not increase while waiting.
Claim L(h1)<=L(h). n=0: x=0, G_1+(B-1)v_1<=Bv_1. n>=1, x = belief at the query round:
 x>=0: sum_{j>=1}(a rho^j(x+a))^+ = sum_{j>=1}(a rho^j x)^+ + G_1, so (L(h)-L(h1))/D >= ax + v_1-G_1 - ax(B-n-1)v_1 >= 0.
 -a<=x<0: numerator Phi(x+a)<=G_1, likelihood 1+ax<1: fine. x<-a: |x+a|<|x|, same sign: fine. (Truncation at T only helps.)
So there is p(h) in [L(h1)/2L(h), 1/2] with 1-p>=L(h0)/2L(h) (take 1/2 if L(h)=0). This p is a function of public history only, so nu is in N_causal,
and 2^{-n}L(h)/nu(h) <= L(root) = Bv_1 on every path. Gain <= Bv_1 P_nu(prom) <= alpha Bv_1. The null does not depend on sigma, so private coins are harmless.
Lower bound: promote at t=1 with probability alpha (risk alpha), then B widely spaced queries: -> alpha Bv_1. 
Bar 1: max_n A_n=A_1 under E.8 (see i-c) so VOI_bar1<=alpha A_1, all alpha. Attained for alpha<=1/2: query once, on a win promote with prob 2alpha, two rounds after the query; R(0)=0,R(1)=2alpha, risk max(0,alpha)=alpha; gain (1/2)(2alpha)(G_1+(B-1)v_1). Difference alpha(v_1-G_1)=alpha g r/(2(1+r)).
alpha>1/2: 2alpha>1 blocks attainment, only liminf. Correct. NB lim VOI_causal=alpha Bv_1 holds for all alpha in (0,1], so alpha<=1/2 is needed only for the exact Delta_1.
W1. The sentence "For alpha in (0,1], liminf Delta_1>=..." is true under B=1 or E.8. Without it false. Hand check: g=.5, r=.6, B=4, alpha=1/2 (E.8 fails; (B-2)v_1=.75<=1 so lim VOI_causal = alpha Bv_1=.75 exactly).
 v_1=.375, G_1=.28125. Bar-1 strategy: query; win -> promote w.p. 1/2; loss -> query next round, promote on a win. R(1)=1/2, R(0)=1/2, risk 1/2.
 Gain (1/4)(G_1+3v_1)+(1/4)[(1+gr)2v_1+gr^2/(1-r)] = .35156+.35625=.70781. Delta_1<=.04219 < .046875 = alpha g r/(2(1+r)).
 (DP: at g=r=.9, B=3,4, alpha<=1/2 Delta_1 is numerically 0.)
DP in the risk variable (T=inf, gaps 1,2,3,inf, exact dyadic grid) confirms both limits at all E.8 cases tried (B<=4).

## (i-c) evidence2 part 3: proved
A_1-A_2 = v_1[1-kappa(B-2)-2r^2/(1-r^2)] >= 0 iff E.8 exactly.
n>=2 (so B>=3): A_n-A_{n+1} prop. to (1+kappa)v_1(1-kappa(B-n-1)) - kappa C, C=G_1+kappa r^2/(1-r^2)=2v_1 r/(1-r^2). E.8: 1-kappa(B-3) >= kappa+2r^2/(1-r^2). Then
 (1+kappa)(kappa+2r^2/(1-r^2)) - 2kappa r/(1-r^2) >= kappa^2 + kappa(1-r)/(1+r) + 2r^2/(1-r^2) > 0.
The rest follows from i-a and the (all-alpha) lower bound alpha Bv_1. Formula at m=B correct for B>=2.

## (ii) evidence3 part 2: proved
All-wins path: query belief x always lies in [-r, r^2]. Start x=0. After a win x'=(x+a)/(1+ax) >= x >= -r and x'<=1. Next belief rho^gap x': x'>0: even gap <=r^2, odd gap in [-r,0]. x'<0, |x'|<=r: odd gap <= r*r, even gap negative. Induction closes (covers r>a, where x' can be negative after a win, and any gaps).
So P_alt(k wins) <= (1/2)((1+ar^2)/2)^{k-1} = 2^{s-1}2^{-sk}, and <=1/2. On the all-wins line the times are fixed by the seed; K(seed)=number of wins at first promotion (inf if never), i.i.d. risk E2^{-K}<=alpha, so P_alt(prom)<= 2^{s-1}E(2^{-K})^s <= 2^{s-1}alpha^s (Jensen, s in (0,1)); and <=1/2.
F<=ar/(1-r^2) since |x_t|<=r. VOI^s <= pi-bar (Bv_1+ar/(1-r^2)). With part 1: the claim, in fact with pi-bar in front of the last term. Share: divide by VOI_causal<=Bv_1. pi-bar valid for all alpha in (0,1) (=1/2 near 1).

## (iii-a) evidence3 part 1: proved with exactly the constant N_alpha
Strategy: exact-filter bet b_i=a y_i, factors 1+-b_i, y_i>=0 the query belief; after label i with posterior x_i use gap 1 if x_i<0, gap 2 otherwise, so y_{i+1}>=r^2|x_i|. First label unbet. Promote when wealth>=1/alpha. b>=0 so wealth is a supermartingale under every nu in N_causal (p<=1/2): risk<=alpha (Ville).
Alt drift c_i=k(b_i), k(b)=KL(Bern((1+b)/2)||Bern(1/2))>=b^2/2. E|psi_S(y)|=max(y,a)>=a so by Jensen E[c_{i+1}|H_{i-1}] >= lambda^2/2 (lagged drift; needed since the drift after a loss with y near a can be ~0).
N'=N^M: E sum_{i<=N'} c_i = E sum_{i<=N'} c_{i+1} - E c_{N'+1} (c_1=0), {i<=N'} is H_{i-1}-measurable => (lambda^2/2)E N' <= E log W_{N'} + log 2 <= log(2/alpha)+log 2 <= 2 log(2/alpha). So E N' <= N_alpha. Overshoot: factor <=2.
Then wait for a positive-gain round, promote, use B-N spaced labels: liminf_T VOI >= E(B-N)^+ v_1 >= (B-N_alpha)v_1. Upper bound: envelope, W_{1,B}(0)<=Bv_1.
(A naive Wald argument that treats P(win|history)=P(win|last label) would be wrong; this one uses the full filter.)

## (iii-b) part 3: proved for m<=B
Gain <= ar/(1-r^2)+(B-m)v_1; subtract from part 1. The win condition is not used, so it covers "query all B, then decide".
W2. For m>B, VOI_m=0 and Delta_m=VOI_causal<=Bv_1, while the claimed bound grows with m; false for large m. Add m<=B.

## (iii-c) part 4: proved
Same strategy with bets b=min(lambda, a y): wealth grows by at most 1+lambda per label, so crossing needs >= ceil(log(1/alpha)/log(1+lambda)) labels >= m and occurs on a win. Promote at the first positive-gain round after crossing with no further query: bar m, risk<=alpha.
E[N]: drift>=k(b)>=b^2/2 as 0<=b<=ay. Lagged: after a win b=lambda; after a loss from y<=a, b>=lambda(1-y/a)/(1-ay). With y=au, E[b_{i+1}^2|H_{i-1}]>=lambda^2 q, q=min(.5[1+gu+(1-u)^2/(1-gu)], (1+g)/2 for y>a) >= q(g):=max(1/2,(1+g-g^2/4)/2), increasing, g>=lambda.
(q lambda^2/2) E N' <= log((1+lambda)/alpha)+lambda^2/2. Suffices (E N' <= N_alpha): 2q log(2/alpha) >= log((1+lambda)/alpha)+lambda^2/2. As 2q>=1 it suffices at alpha=1: 2q(lambda)log2 >= log(1+lambda)+lambda^2/2. q=1/2 works for lambda<=.63; [.63,.8],[.8,.93],[.93,.97],[.97,1]: left-end q times 2log2 = 1.061,1.137,1.188,1.202 vs right-end RHS .908,1.090,1.149,1.193. OK (grid min slack .0199).
A draft that uses q=1/2 only would fail for lambda near 1; worth checking in phase 2. Bar with B<m: m-1 < log(1/alpha)/log(1+lambda) <= N_alpha, so B<=N_alpha and Delta_m<=Bv_1<=N_alpha v_1: "every B" is fine. Ratio -> 0: limsup_T ratio <= N_alpha/(B-N_alpha).

## (iv) query cost: proved (m<=B in part 3)
Envelope with v_1-c; part 1: E[(B-N)^+](v_1-c)-cE[N^B] = B(v_1-c)-v_1E[N^B] >= B(v_1-c)-N_alpha v_1. VOI_causal<=B(v_1-c). Part 2: (1-pi)B(v_1-c)-N_alpha v_1-ar/(1-r^2). Part 3: m(v_1-c)-N_alpha v_1-ar/(1-r^2). k=0 is used for free rollback. (Part 4's first half also survives.)

## Numerics
wp2_work/chk.py (A_n brute force; DP), chk2.py (all-wins belief <= r^2: max ratio 1; E[N]/N_alpha max .72 simulated for both tests; part 4 inequality; E.4).
## Files opened
audit/wp2_1/statement.tex only (plus my own files in wp2_work).
