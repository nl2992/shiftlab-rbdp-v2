import sys
sys.argv=['x']
src=open('check.py').read().replace('\nmain()\n','\n'); exec(src)
# (A) restricted w-grid programme (budgets only in grid; hull over grid) vs exact, general q
class RG(Cell):
    def pts(s,t,b,n,z):
        q=s.q; ps=s.pos(b); G=s.G; out=[]
        hN=s.IW(t+1,s.prop(b),n,z)
        out=[(w,ps+ev(hN,w),('N',w)) for w in G]
        if n:
            hs=[]
            for y,(p,bb) in enumerate(s.obs(b)):
                hs.append([F(0)]*len(G) if p==0 else [p*ev(s.IW(t+1,bb,n-1,s.d[z][y]),w) for w in G])
            for w in G:
                best=None
                for i,x in enumerate(G):
                    if s.cau and x>w: continue
                    for j,y in enumerate(G):
                        if (1-q)*x+q*y<=w:
                            v=hs[0][i]+hs[1][j]
                            if best is None or v<best: best=v
                out.append((w,ps+s.c+best,('Q',))); s.cq.setdefault((t,b,n,z),{})[w]=ps+s.c+best
        if (z,s.B-n) in s.A: out.append((F(1),s.P(t,b,n),('P',)))
        return out
r=random.Random(3); bad=0;cqdiff=0;n_int=0; badN=0
def cells(r,q,cau,T,B):
    while True:
        C=Cell(r,q,cau,T,B,r.randint(1,3)); C.k=F(r.randint(0,4),20)
        h=C.W(1,C.b1,B,0)
        if len(h)>2: return C,h
for it in range(40):
    q=r.choice([F(1,2),F(1,3),F(2,3)]);cau=bool(it%2);B=2;T=3
    C,h=cells(r,q,cau,T,B); n_int+=len(h)-2
    N=q.denominator**B
    for NN in (N,N+1):
        D=RG.__new__(RG);D.__dict__.update(C.__dict__);D.memo={};D.pm={};D.cq={};D.G=[F(i,NN) for i in range(NN+1)]
        g=D.W(1,C.b1,B,0)
        diff=[ev(g,w)-ev(h,w) for w in [F(i,60) for i in range(61)]]
        assert min(diff)>=0
        if NN==N:
            bad+=max(diff)>0
            # is restricted C_Q strictly above the exact C_Q at some grid point?
            full=env([p for p in C.pts(1,C.b1,B,0) if p[2][0]=='Q'])
            cqdiff+=any(D.cq[1,C.b1,B,0][w]>ev(full,w) for w in D.G)
        else: badN+=max(diff)>0
print('restricted grid multiple of b^B: mismatches',bad,'of 40 (cells with root kinks, total',n_int,'); restricted C_Q itself > exact in',cqdiff,'; grid b^B+1 mismatches',badN)
# (B) z needed: single regime e=.9, T=2, after 1 label; state (t,beta,n) identical
print('z needed: W(2,n=0,z=1,w=1)=',min(F(9,10),F(1,10)),' W(2,n=0,z=0,w=1)=',F(9,10))
# (C) count reachable (t,n,z): enumerate vs formula, and live ones
def count(d,z0,A,T,B):
    reach=set();st=[(1,0,z0)]
    while st:
        x=st.pop()
        if x in reach: continue
        reach.add(x);t,m,z=x
        if t<T:
            st.append((t+1,m,z))
            if m<B: st+=[(t+1,m+1,d[z][y]) for y in (0,1)]
    Zs=[{z0}]
    for m in range(B): Zs.append({d[z][y] for z in Zs[-1] for y in (0,1)})
    assert len(reach)==sum(len(Zs[m]) for t in range(1,T+1) for m in range(min(B,t-1)+1))
    live=[x for x in reach if co(x,d,A,T,B)]
    return len(reach),len(live),[len(Z) for Z in Zs]
def co(x,d,A,T,B):
    t,m,z=x
    if (z,m) in A: return True
    return t<T and m<B and any(co((t+1,m+1,d[z][y]),d,A,T,B) for y in (0,1))
for _ in range(300):
    nz=r.randint(1,4);d=[[r.randrange(nz),r.randrange(nz)] for _ in range(nz)]
    T=r.randint(1,6);B=r.randint(0,5);A={(z,m) for z in range(nz) for m in range(B+1) if r.random()<.3}
    count(d,0,A,T,B)
B=6;T=64;d=[[z,min(z+1,B)] for z in range(B+1)];A={(z,m) for z in range(B+1) for m in range(B+1) if z>=4 and m>=4}
R=count(d,0,A,T,B);print('ones-count automaton: reachable',R[0],'live',R[1],'|Z_m|',R[2],'naive T(B+1)|Z|',T*(B+1)*(B+1),'base T(B+1)',T*(B+1))
# (D) richer LP/DP + kinks stress
mx=0;nk=0
for it in range(60):
    q=r.choice([F(1,2),F(1,3),F(2,3),F(2,5)]);cau=bool(it%2)
    C,h=cells(r,q,cau,4,3); L=lat(q,3)
    assert {p[0] for p in h}<=L; nk+=len(h)-2
    al=F(r.randint(1,39),40); mx=max(mx,abs(float(ev(h,al))-C.lp(al)))
print('stress cells with interior root kinks: kinks',nk,'max|DP-LP|',mx)
