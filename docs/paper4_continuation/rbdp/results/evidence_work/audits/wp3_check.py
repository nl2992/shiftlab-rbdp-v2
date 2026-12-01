import random,sys,itertools
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
def env(pts):
    """lower convex envelope; pts: list (w,v,tag)"""
    best={}
    for p in pts:
        if p[0] not in best or p[1]<best[p[0]][1]: best[p[0]]=p
    h=[]
    for p in sorted(best.values(),key=lambda p:p[0]):
        while len(h)>=2 and (h[-1][1]-h[-2][1])*(p[0]-h[-1][0])>=(p[1]-h[-1][1])*(h[-1][0]-h[-2][0]): h.pop()
        h.append(p)
    return h
def ev(h,w):
    for a,b in zip(h,h[1:]):
        if a[0]<=w<=b[0]: return a[1]+(b[1]-a[1])*(w-a[0])/(b[0]-a[0])
    raise ValueError
class Cell:
    def __init__(s,r,q,cau,T,B,nz,ext=True,grid=None):
        f=lambda lo,hi:F(r.randint(lo,hi),20)
        s.T,s.B,s.q,s.cau=T,B,q,cau
        s.M=[[None]*2,[None]*2]
        for i in range(2):
            x=f(1,19); s.M[i]=[x,1-x]
        s.e=[f(0,9),f(11,20)]
        if r.random()<.3: s.e[r.randint(0,1)]=F(r.choice([0,1]))
        s.b1=(lambda x:(x,1-x))(f(0,20))
        s.c=F(r.randint(0,3),50); s.k=F(r.randint(0,12),20)
        s.Z=range(nz); s.d=[[r.randrange(nz),r.randrange(nz)] for _ in s.Z]
        pA=r.choice([.2,.5,.8,1])
        s.A={(z,m) for z in s.Z for m in range(B+1) if r.random()<pA}
        s.grid=grid # belief grid list or None
        s.memo={}; s.pm={}
    def pos(s,b): return b[0]*s.e[0]+b[1]*s.e[1]
    def prop(s,b): return tuple(b[0]*s.M[0][j]+b[1]*s.M[1][j] for j in range(2))
    def obs(s,b):
        out=[]
        for y in (0,1):
            l=[b[i]*(s.e[i] if y else 1-s.e[i]) for i in range(2)]; p=sum(l)
            out.append((p,s.prop([x/p for x in l]) if p else None))
        return out
    # interpolation helper: list of (weight, gridpoint)
    def ip(s,b):
        if s.grid is None: return [(F(1),b)]
        x=b[1]; g=s.grid
        for u,v in zip(g,g[1:]):
            if u<=x<=v:
                lam=(x-u)/(v-u); return [(a,(1-y,y)) for a,y in ((1-lam,u),(lam,v)) if a]
    def U(s,a,t,b,n): # post promo, currently deployed a (before decision t)
        if t>s.T: return F(0)
        key=(a,t,b,n)
        if key in s.pm: return s.pm[key]
        v=min((s.k if a2!=a else 0)+s.Uq(a2,t,b,n) for a2 in (0,1))
        s.pm[key]=v; return v
    def IU(s,a,t,b,n): return sum(l*s.U(a,t,g,n) for l,g in s.ip(b)) if t<=s.T else F(0)
    def Uq(s,a,t,b,n):
        l=s.pos(b) if a==0 else 1-s.pos(b)
        v=s.IU(a,t+1,s.prop(b),n)
        if n: v=min(v,s.c+sum(p*s.IU(a,t+1,bb,n-1) for p,bb in s.obs(b) if p))
        return l+v
    def P(s,t,b,n): return s.k+s.Uq(1,t,b,n)
    def IW(s,t,b,n,z):
        if t>s.T: return [(F(0),F(0),None),(F(1),F(0),None)]
        L=s.ip(b); hs=[(l,s.W(t,g,n,z)) for l,g in L]
        xs=sorted({p[0] for _,h in hs for p in h})
        return env([(x,sum(l*ev(h,x) for l,h in hs),None) for x in xs])
    def pts(s,t,b,n,z):
        q=s.q; ps=s.pos(b)
        out=[(w,ps+v,('N',w)) for w,v,_ in s.IW(t+1,s.prop(b),n,z)]
        if n:
            hs=[]
            for y,(p,bb) in enumerate(s.obs(b)):
                h=[(F(0),F(0),None),(F(1),F(0),None)] if p==0 else [(w,p*v,None) for w,v,_ in s.IW(t+1,bb,n-1,s.d[z][y])]
                hs.append(h)
            X=[p[0] for p in hs[0]]; Y=[p[0] for p in hs[1]]
            V=[(x,y) for x in X for y in Y]
            if s.cau: V=[v for v in V if v[0]<=v[1]]+[(x,x) for x in X+Y]
            for x,y in V:
                out.append(((1-q)*x+q*y,ps+s.c+ev(hs[0],x)+ev(hs[1],y),('Q',x,y)))
        if (z,s.B-n) in s.A: out.append((F(1),s.P(t,b,n),('P',)))
        return out
    def W(s,t,b,n,z):
        key=(t,b,n,z)
        if key not in s.memo: s.memo[key]=env(s.pts(t,b,n,z))
        return s.memo[key]
    def lp(s,al):
        nodes=[];idx={}
        def build(t,b,pr,n,z):
            i=len(nodes); nodes.append(None)
            ch={}
            if t<s.T:
                ch['e']=build(t+1,s.prop(b) if b else None,pr,n,z)
                if n:
                    for y in (0,1):
                        p,bb=s.obs(b)[y] if b else (0,None)
                        ch[y]=build(t+1,bb,pr*p,n-1,s.d[z][y])
            nodes[i]=(t,b,pr,n,z,ch); return i
        build(1,s.b1,F(1),s.B,0)
        m=len(nodes); nv=5*m # s,N,Q,R per node ; x
        S,N,Q,R,X=(lambda i:5*i),(lambda i:5*i+1),(lambda i:5*i+2),(lambda i:5*i+3),(lambda i:5*i+4)
        c=np.zeros(nv);Ae=[];be=[];Au=[];bu=[];bd=[(0,None)]*nv
        def row(d):
            v=np.zeros(nv)
            for k,x in d: v[k]+=float(x)
            return v
        Ae.append(row([(X(0),1)]));be.append(1)
        for i,(t,b,pr,n,z,ch) in enumerate(nodes):
            Ae.append(row([(X(i),1),(S(i),-1),(N(i),-1),(Q(i),-1)]));be.append(0)
            if (z,s.B-n) not in s.A: bd[S(i)]=(0,0)
            if n==0: bd[Q(i)]=(0,0)
            if b: 
                c[S(i)]=float(pr*s.P(t,b,n));c[N(i)]=float(pr*s.pos(b));c[Q(i)]=float(pr*(s.pos(b)+s.c))
            base=[(S(i),1),(R(i),-1)]
            if ch:
                Ae.append(row([(X(ch['e']),1),(N(i),-1)]));be.append(0); base.append((R(ch['e']),1))
            if 0 in ch:
                for y in (0,1): Ae.append(row([(X(ch[y]),1),(Q(i),-1)]));be.append(0)
                Au.append(row(base+[(R(ch[0]),1-s.q),(R(ch[1]),s.q)]));bu.append(0)
                if s.cau: Au.append(row(base+[(R(ch[0]),1)]));bu.append(0)
            else: Au.append(row(base));bu.append(0)
        bd[R(0)]=(0,float(al))
        r=linprog(c,np.array(Au),bu,np.array(Ae),be,bd,method='highs')
        assert r.status==0,r.message
        return r.fun
    def rollout(s,t,b,n,z,w):
        """extracted policy at exact belief b (None: zero alt prob -> never promote) : (cost, risk)"""
        if t>s.T: return F(0),F(0)
        if b is None: return F(0),F(0)
        h=env(s.pts(t,b,n,z)); mix=None
        for p,p2 in zip(h,h[1:]):
            if p[0]<=w<=p2[0]:
                lam=(w-p[0])/(p2[0]-p[0]); mix=[(1-lam,p[2]),(lam,p2[2])]
        C=R=F(0)
        for l,tg in mix:
            if l==0: continue
            if tg[0]=='P':
                assert (z,s.B-n) in s.A
                cc,rr=s.exact.P(t,b,n),F(1)   # post-promotion played optimally
            elif tg[0]=='N':
                cc,rr=s.rollout(t+1,s.prop(b),n,z,tg[1]); cc+=s.pos(b)
            else:
                cc=s.pos(b)+s.c; rs=[]
                for y,(p,bb) in enumerate(s.obs(b)):
                    x,rr=s.rollout(t+1,bb,n-1,s.d[z][y],tg[1+y]); cc+=p*x; rs.append(rr)
                rr=(1-s.q)*rs[0]+s.q*rs[1]
                if s.cau: rr=max(rr,rs[0])
            C+=l*cc;R+=l*rr
        return C,R
def lat(q,n):
    L={F(0),F(1)}
    for _ in range(n): L={(1-q)*x+q*y for x in L for y in L}
    return L
def main():
    r=random.Random(7); mx=0;cnt=0;nk=0;smx=0;flat=0;strict=0
    Ls={(q,n):lat(q,n) for q in (F(1,2),F(1,3),F(2,3),F(2,5)) for n in range(4)}
    for it in range(240):
        q=r.choice([F(1,2),F(1,3),F(2,3),F(2,5)]);cau=bool(it%2);T=r.randint(2,4);B=r.randint(1,min(3,T))
        C=Cell(r,q,cau,T,B,r.randint(1,3))
        al=F(r.randint(0,20),20)
        v=ev(C.W(1,C.b1,B,0),al); l=C.lp(al); mx=max(mx,abs(float(v)-l)); assert abs(float(v)-l)<1e-7,(it,float(v),l)
        # lattice at all solved states, with the sharper min(n,T-t) index; monotone; rho_max flatness; refined z lattice; dead states
        @lru_cache(None)
        def rho(t,n,z):
            if t>T: return F(0)
            if (z,B-n) in C.A: return F(1)
            x=rho(t+1,n,z)
            if n:
                a,b=rho(t+1,n-1,C.d[z][0]),rho(t+1,n-1,C.d[z][1]); y=(1-q)*a+q*b
                x=max(x,max(a,y) if cau else y)
            return x
        @lru_cache(None)
        def Sz(t,n,z):
            if t>T or rho(t,n,z)==0: return frozenset({F(0),F(1)})
            s=set(Sz(t+1,n,z))
            if n:
                a,b=Sz(t+1,n-1,C.d[z][0]),Sz(t+1,n-1,C.d[z][1])
                s|={(1-q)*x+q*y for x in a for y in b}
                if cau: s|=a|b
            return frozenset(s)
        for (t,b,n,z),h in C.memo.items():
            xs={p[0] for p in h}
            assert xs<=Ls[q,min(n,T-t)] and xs<=Sz(t,n,z); nk+=len(xs)-2
            assert all(a[1]>=c[1] for a,c in zip(h,h[1:]))
            rm=rho(t,n,z)
            assert ev(h,rm)==h[-1][1]
            if rm<1: flat+=1
            if rm==0: assert len({p[1] for p in h})==1
        # concavity in beta at fixed (t,n,z,w)
        for _ in range(4):
            t=r.randint(1,T);n=r.randint(0,B);z=r.choice(C.Z);w=F(r.randint(0,30),30)
            x,y,l3=[F(r.randint(0,12),12) for _ in range(3)];m=l3*x+(1-l3)*y
            g=lambda u:ev(C.W(t,(1-u,u),n,z),w)
            assert g(m)>=l3*g(x)+(1-l3)*g(y)
        # sandwich
        rs=random.getstate()
        C.grid=None
        D=Cell.__new__(Cell); D.__dict__.update(C.__dict__); D.memo={};D.pm={};D.grid=[F(i,3) for i in range(4)]; D.exact=C
        lo=ev(env(D.pts(1,C.b1,B,0)),al)
        for (t,b,n,z),h in D.memo.items(): assert {p[0] for p in h}<=Ls[q,min(n,T-t)]
        up,rk=D.rollout(1,C.b1,B,0,al)
        assert lo<=v<=up and rk<=al,(lo,v,up,rk,al); smx=max(smx,float(up-lo)); strict+= up>lo
        cnt+=1
    print('cells',cnt,'max|DP-LP|',mx,'interior breakpoints',nk,'states with rho_max<1',flat,'max U-L',smx,'strict',strict)
main()
