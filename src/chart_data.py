"""Rebuild both panels and check the dual certificates, using the standard library."""
from math import log,log1p,exp,expm1,sqrt,tanh,atanh,cosh,comb,fsum,pi
from decimal import Decimal as D, getcontext
from itertools import product
from pathlib import Path
q=.25
u=2*q*(1-q); ell=-log1p(-u); cap=u*log(2); k=cap/ell

def bisect(fn,a,b):
    assert fn(a)<=0<=fn(b)
    for _ in range(80):
        m=(a+b)/2
        if fn(m)<0:a=m
        else:b=m
    return (a+b)/2

def f(d):return ((1+d)*log1p(d)+(1-d)*log1p(-d))/2

def gibbs(n,q,d):
    # At fixed auxiliary population y, solve r*sinh b=d*(1-r+r*cosh b).
    def params(y):
        A=y*y+(1-y)**2; t=A**n; r=-expm1(n*log(A)); a=log(y/(1-y))
        w=d*t/r; b=log((w+sqrt(w*w+1-d*d))/(1-d)); c=cosh(b); Z=t+r*c
        mean=(c*y+(1-c)*y*y*A**(n-1))/Z
        return mean,a,b,Z
    y=bisect(lambda y:params(y)[0]-q,1e-6,.500000000001)
    mean,a,b,Z=params(y); assert abs(mean-q)<2e-12
    C=b*d-log(Z)-2*n*(q*log(q/y)+(1-q)*log((1-q)/(1-y)))
    return C,a,b

def verify(n,q,d,C,a,b):
    # Direct sum over all detector words, using a sign parity of even 11 labels to change the decoder.
    words=list(product(range(4),repeat=n)); rev=lambda w:tuple(x if x<2 else 5-x for x in w)
    def weight(w):
        s=next((5-2*x for x in w if x>=2),0)*(-1)**w.count(1)
        return exp(a*(2*w.count(1)+w.count(2)+w.count(3))+b*s)
    Z=fsum(map(weight,words)); P={w:weight(w)/Z for w in words}
    assert abs(1-fsum(min(P[w],P[rev(w)]) for w in words)-d)<1e-11
    for j in range(n):assert abs(fsum(P[w]*(0,1,.5,.5)[w[j]] for w in words)-q)<1e-11
    T=((1-q)**2,q*q,q*(1-q),q*(1-q))
    assert abs(C-fsum(P[w]*(log(P[w])-sum(log(T[x]) for x in w)) for w in words))<1e-11

def slopes():
    # Decimal grid test for a fixed trial tangent, with interpolation remainder.
    getcontext().prec=55
    q=D('.25'); T=[(1-q)**2,q*q,q*(1-q)]; B=[D('.5625000135796'),D('.0877296400448')];B.append(1-sum(B))
    g=[(b/t).ln() for b,t in zip(B,T)]; lo=D('.535544'); N=8192
    def score(x):return (1-x)**2*g[0]+x*x*g[1]+2*x*(1-x)*g[2]+lo*(1-2*x*(1-x)).ln()
    margin=min(score(D(i)/N) for i in range(N+1))-(2*abs(g[0]+g[1]-2*g[2])+8*lo)/(8*N*N)-D('1e-30')
    assert margin>0
    r=D('.325375'); U=[1-q*(2-r),q*r,2*q*(1-r)];hi=sum(b*(b/t).ln() for b,t in zip(U,T))/(-q/r*(1-2*r*(1-r)).ln())
    assert hi<D('.537373');print('trial margin',float(margin),'trial ratio',float(hi));return float(lo),float(hi)

if __name__=='__main__':
    lo,hi=slopes();print('q u ell k uln2',q,u,ell,k,cap)
    with open('boundary.dat','w') as out:
        print('n L sep all floor trial',file=out)
        for n in range(1,21):
            d=-expm1(-n*ell);C,a,b=gibbs(n,q,d)
            assert f(d)-1e-12<=C<=d*log(2)+1e-12
            print(n,n*ell,n*cap,C,f(d),d*log(2),file=out)
            if n<=6:verify(n,q,d,C,a,b)
            if n in (1,2,5,10,20):print(n,n*ell,n*cap,C,f(d),d*log(2))
    for q0,n in product((.01,.1,.4,.5),range(1,6)):
        for d in (.13*min(1,2*n*q0),.93*min(1,2*n*q0)):
            verify(n,q0,d,*gibbs(n,q0,d))
    print('46 exhaustive word checks passed')
    with open('slopes.dat','w') as out:
        print('L floor low high independent',file=out)
        for i in range(201):
            L=i/10;print(L,f(-expm1(-L)),lo*L,hi*L,k*L,file=out)
    with open('noise.dat','w') as out:
        print('eps all sep product',file=out)
        for i in range(1,401):
            e=i/1000;rho=1-2*e;z=1-2*sqrt(e*(1-e));mu=-log1p(-u*z)
            print(e,1/rho**2-1,cap/mu,1/rho**2,file=out)
