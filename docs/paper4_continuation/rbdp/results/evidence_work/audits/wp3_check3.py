from fractions import Fraction as F
src=open('check.py').read().replace('\nmain()\n','\n')
# --- 1. automaton reading t and query decisions: z'=D[t][z][o], o in {0,1,2=no query}; A_t
g=src
def rep(a,b):
    global g
    assert a in g,a; g=g.replace(a,b)
rep("s.IW(t+1,s.prop(b),n,z)]","s.IW(t+1,s.prop(b),n,s.DT[t][z][2])]")
rep("s.IW(t+1,bb,n-1,s.d[z][y])]","s.IW(t+1,bb,n-1,s.DT[t][z][y])]")
rep("build(t+1,s.prop(b) if b else None,pr,n,z)","build(t+1,s.prop(b) if b else None,pr,n,s.DT[t][z][2])")
rep("build(t+1,bb,pr*p,n-1,s.d[z][y])","build(t+1,bb,pr*p,n-1,s.DT[t][z][y])")
rep("if (z,s.B-n) in s.A: out","if (t,z,s.B-n) in s.A: out")
rep("if (z,s.B-n) not in s.A: bd","if (t,z,s.B-n) not in s.A: bd")
ns={'__name__':'g'};exec(g,ns); import random
r=random.Random(11);mx=0;lit=0
for it in range(120):
    q=r.choice([F(1,2),F(1,3),F(2,3)]);T=r.randint(2,4);B=r.randint(1,min(3,T));nz=r.randint(2,3)
    C=ns['Cell'](r,q,bool(it%2),T,B,nz); C.k=F(r.randint(1,4),20); C.c=F(r.randint(1,3),50)
    C.DT={t:[[r.randrange(nz) for _ in range(3)] for _ in range(nz)] for t in range(1,T+1)}
    pA=r.choice([.3,.6]); C.A={(t,z,m) for t in range(1,T+1) for z in range(nz) for m in range(B+1) if r.random()<pA}
    al=F(r.randint(1,19),20); v=ns['ev'](C.W(1,C.b1,B,0),al); d=abs(float(v)-C.lp(al)); mx=max(mx,d); assert d<1e-7
    Lq=ns['lat'](q,B)
    assert all({p[0] for p in h}<=ns['lat'](q,n) for (t,b,n,z),h in C.memo.items())
print('generalised delta_t(z,o),A_t, k>0,c>0: 120 cells max|DP-LP|',mx)
# --- 2. q=2/3, N=20=10*2^B, B=1: restricted value above V (one regime, e=9/10,c=k=0,T=2, last label must be a win)
def C(w1): return F(9,5)-F(18,25)*w1        # cost with w0=0, w1 allowance after a win
def exact(w): return C(min(F(1),w*F(3,2)))
def restricted(N,w):
    G=[F(i,N) for i in range(N+1)]
    pts=[(x,min(C(y) for y in G if F(2,3)*y<=x)) for x in G]   # w0=0 optimal: label 0 can never lead to promotion
    e=src2['env']([(a,b,None) for a,b in pts]); return src2['ev'](e,w)
src2={'__name__':'g'};exec(src,src2)
a=F(2,3)
for N in (20,30,9,3): print('N',N,'restricted',restricted(N,a),'exact',exact(a))
# cross-check exact with generic DP
Cx=src2['Cell'](random.Random(1),F(2,3),True,2,1,2)
Cx.e=[F(9,10)]*2;Cx.c=Cx.k=F(0);Cx.b1=(F(1),F(0));Cx.d=[[0,1],[0,1]];Cx.A={(1,1)};
for cau in (True,False):
    Cx.cau=cau;Cx.memo={};Cx.pm={};print('generic DP',src2['ev'](Cx.W(1,Cx.b1,1,0),a),'LP',Cx.lp(a))
# --- 3. query-reading rule "promote only after an unqueried round": T=2,B=1,e=.9
print('query-reading example: true', F(9,10)+F(1,10),' literal (z unchanged on skip)', F(9,5))
# --- 4. belief rule beta>=3/4, T=1,k=0,w=1,e=(.1,.9)
W=lambda b:(F(1,10)+F(4,5)*b) if b<F(3,4) else min(F(1,10)+F(4,5)*b,F(9,10)-F(4,5)*b)
x,y=F(37,50),F(38,50);print('belief rule: W(mid)',W((x+y)/2),'chord',(W(x)+W(y))/2)
