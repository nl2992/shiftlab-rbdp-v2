import numpy as np, itertools
from math import *
rng=np.random.default_rng(3)
mx=0;runs=0;neg_last=0
for it in range(60000):
    a=10**(-2*rng.random()); r=1-10**(-4*rng.random()); x=0.;D=1.;k=rng.integers(1,12);ps=[];fs=[]
    for i in range(k):
        f=1+a*x; D*=f; p=(x+a)/f; ps.append(p);fs.append(f)
        x=(-r)**(rng.integers(1,4) if rng.random()<.6 else (2 if p>0 else 1))*p
    mx=max(mx,log(D)-(k-1)*log1p(a*r*r)); neg_last+=ps[-1]<0
    i=0
    while i<k:                         # draft's run argument
        if ps[i]<0:
            j=i
            while j+1<k and ps[j+1]<0: j+=1
            pr=np.prod(fs[i:min(j+2,k)]); assert i>0 and pr<1 and all(f<1 for f in fs[i:j+1]); runs+=1; i=j+2
        else: i+=1
print("E.11 max log ratio",mx,"runs",runs,"last p<0",neg_last)
# E.8=>E.9, A monotone
for _ in range(300000):
    g,r=rng.random(2); B=rng.integers(2,40)
    if (B-2)*g*r*(1+r)<=1-3*r*r:
        v=g*r/2/(1-r);k=2*v; assert (B-1)*v<=1+(1-r)/2/(1+r)
        C=g*r*r/(1-r*r)+k*r*r/(1-r*r); A=[(B-1)*v+g*r*r/(1-r*r)]+[(1+k)**(n-2)*((1+k)*(B-n)*v+C) for n in range(2,B+1)]
        assert all(A[i]>=A[i+1]-1e-12 for i in range(B-1))
print("E.8 ok")
# E.10 exact enumeration
for a,r,B in [(.3,.5,4),(.9,.9,4),(.2,.97,3)]:
    L=ceil(log(1-r)/log(r)); T=B*L+1; v=a*a*r/2/(1-r); tot=0
    for S in itertools.product([1,-1],repeat=B):
        x=0.;p=1.;G=0
        for s in S:
            p*=(1+a*s*x)/2; x=(x+a*s)/(1+a*s*x)
            for j in range(L): x*=-r; G+=max(a*x,0)
        tot+=p*G
    print("E.10",tot,">=",B*v*(1-r**L)**2)
# induction (0,2w) inequality incl. x<-a ; exact EN of pair gate in the limit law
w=0
for lam_g in (.3,.5,.8,.95,.9999):
  for r in (.6,.8,.95,.9999):
    for al in (.999,.9,.5,.2,.05):
      lam=lam_g*r*r
      if lam<.2: continue
      p=(1+lam_g*(r*r+r)/2)/2; M=np.full(20000,log(al));N=np.zeros(20000);al_=np.ones(20000,bool)
      for _ in range(4000):
        N+=al_; M=np.where(al_,M+np.where(rng.random(20000)<p,log1p(lam),log1p(-lam)),M); al_&=M<-1e-12
        if not al_.any(): break
      w=max(w,2*N.mean()/(4*log(2/al)/lam**2))
print("max 2E[N]/N_alpha (pair gate)",w)
