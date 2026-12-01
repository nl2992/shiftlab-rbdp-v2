# Infinite-horizon DP in the risk variable (exact on dyadic grid K=2^B) plus checks of each bound.
import numpy as np, itertools, sys
from math import log,log2,sqrt,ceil
def Phi(a,r,x):  # sum_{j>=1} (a rho^j x)^+ , x = posterior at last label
    return a*abs(x)*(r*r if x>0 else r)/(1-r*r)
def hull(v):
    # least concave majorant on grid
    st=[]
    for i,y in enumerate(v):
        while len(st)>=2 and (st[-1][1]-st[-2][1])*(i-st[-2][0])<=(y-st[-2][1])*(st[-1][0]-st[-2][0]): st.pop()
        st.append((i,y))
    return np.interp(np.arange(len(v)),[s[0] for s in st],[s[1] for s in st])
def solve(a,r,B,mode,bar,K,gaps):
    g=a*a; v1=g*r/(2*(1-r)); R=np.arange(K+1)
    def V(x,n,last):   # x posterior at last label; n labels used
        b=B-n; out=np.zeros(K+1)
        ok=(n>=bar and (bar==0 or last==1))
        if ok: out=np.maximum(out, R/K*(Phi(a,r,x)+b*v1))
        if b>0:
            for d in (gaps if n>0 else [0]):
                y=0. if d==0 else (-r)**d*x
                q=out
                V1=V((y+a)/(1+a*y),n+1,1); V0=V((y-a)/(1-a*y),n+1,0)
                q=np.zeros(K+1)
                for i in range(K+1):
                    lo=max(0,2*i-K); hi=min(i if mode=='c' else K,2*i)
                    j=np.arange(lo,hi+1)
                    q[i]=((1+a*y)/2*V1[2*i-j]+(1-a*y)/2*V0[j]).max()
                out=np.maximum(out,q)
        return hull(out)
    return V(0.,0,None),v1
def A(n,B,g,r,win=True):
    v1=g*r/(2*(1-r));k=2*v1;G0=g*r/(1-r*r);G1=r*G0;G=G1 if win else G0
    if n==1: return (B-1)*v1+G
    return (1+k)**(n-2)*((1+k)*(B-n)*v1+G+k*(r*r if win else r)/(1-r*r))
if __name__=="__main__":
    # (i-a) brute-force A_n including large r
    rng=np.random.default_rng(0); worst=[0,0]
    for it in range(200000):
        g,r=rng.random(2)
        if it%3==0: r=1-10**(-3*rng.random())
        a=sqrt(g);B=rng.integers(1,9);n=rng.integers(1,B+1);D=1.;U=0.;gap=rng.random()
        for i in range(n):
            z=0. if i==0 else (-r)**(1+int(rng.random()>.6)+2*int(rng.random()>.9))
            s=1 if rng.random()<.5 else -1
            if i==n-1 and it%2: s=1
            D,U=D+a*s*z*U, z*U+a*s*D
        x=U/D; val=D*(Phi(a,r,x)+(B-n)*g*r/(2*(1-r)))
        worst[1]=max(worst[1],val/A(n,B,g,r,False))
        if s==1: worst[0]=max(worst[0],val/A(n,B,g,r,True))
    print("A_n max ratio win/any",worst)
    # (i-b),(i-c): DP
    gaps=[1,2,3,0]
    for g,r,B in [(.5,.1,1),(.9,.95,1),(.3,.5,2),(.45,.2,3),(.4,.3,3),(.8,.3,3),(.9,.5,3),(.2,.2,4),(.9,.9,3),(.9,.9,4),(.5,.6,4),(.99,.97,4)]:
        a=sqrt(g);K=2**max(B,3)
        e8=B==1 or (B-2)*g*r*(1+r)<=1-3*r*r
        C,v1=solve(a,r,B,'c',0,K,gaps)
        bars=[solve(a,r,B,'c',m,K,gaps)[0] for m in range(1,B+1)]
        for al in (.125,.25,.5,.75,1.):
            i=int(al*K); tgt=al*g*r/(2*(1+r)); d=[C[i]-b[i] for b in bars]
            lb=[al*(B*v1-A(m,B,g,r)) for m in range(1,B+1)]
            print(f"g{g} r{r} B{B} E8={e8} weak={(B-2)*v1<=1} al{al} C/aBv1={C[i]/(al*B*v1):.5f} D1={d[0]:.5f} tgt={tgt:.5f}",
              "" if not e8 else ("lb_ok" if all(x>=y-1e-9 for x,y in zip(d,lb)) else "LBFAIL"), "D1<tgt" if d[0]<tgt-1e-9 else "")
