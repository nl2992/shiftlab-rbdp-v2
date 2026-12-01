import numpy as np
from math import log,log2,sqrt,ceil
rng=np.random.default_rng(1)
# (ii) all-win bound under random/optimised gaps
bad=0;mx=0
for it in range(60000):
    a,r=rng.random(2); 
    if it%3==0: r=1-10**(-3*rng.random())
    x=0;p=.5;x=a
    for k in range(2,9):
        y=(-r)**rng.integers(1,5)*x; mx=max(mx,y/(r*r)); x=(x+a)/(1+a*y) if False else (y+a)/(1+a*y)
print("max y/r^2 on all-win paths",mx)
# parts 1 and 4: E[N] for full-filter bets and capped bets vs N_alpha (vectorised, exact filter sampled under alternative)
def EN(a,r,al,cap,M=3000,n=4000):
    g=a*a; lam=g*r*r; y=np.zeros(n); L=np.zeros(n); alive=np.ones(n,bool); N=np.zeros(n); W=0;ml=10**9
    for i in range(M):
        b=a*y
        if cap: b=np.minimum(b,lam)
        s=np.where(rng.random(n)<(1+a*y)/2,1,-1)
        L=np.where(alive,L+np.log1p(b*s),L); N+=alive
        x=(y+a*s)/(1+a*s*y)
        new=alive&(L>=-log(al)-1e-12)
        if new.any(): ml=min(ml,i+1); assert (s[new]==1).all()
        alive&=~new
        y=np.where(x<0,-r*x,r*r*x)
        if not alive.any(): break
    return N.mean(),ml
w=[0,0]
for lam_g in (.3,.5,.65,.8,.9,.99,.9999):
  for r in (.6,.8,.9,.99,.9999):
    for al in (.999,.8,.5,.2,.05):
      a=sqrt(lam_g);lam=lam_g*r*r;Na=4*log(2/al)/lam**2
      if lam<.12: continue
      e1,_=EN(a,r,al,False); e2,ml=EN(a,r,al,True)
      w=[max(w[0],e1/Na),max(w[1],e2/Na)]
      assert ml>=ceil(-log(al)/log(1+lam))
print("max E[N]/N_alpha uncapped, capped:",w)
# analytic condition used for part 4: 2*kap(g)*log2 >= log(1+lam)+lam^2/2 at g=lam (kap>=max(1/2,(1+g-g^2/4)/2))
l=np.linspace(1e-4,1,200001); print("min slack part4", (2*np.maximum(.5,(1+l-l*l/4)/2)*log(2)-np.log1p(l)-l*l/2).min())
# E.4
x=rng.uniform(-1,1,10**5);a=rng.random(10**5);z=sum((1+a*s*x)/2*abs((x+a*s)/(1+a*s*x)) for s in(1,-1)); print("E.4 err",abs(z-np.maximum(abs(x),a)).max())
