"""Finite tests of the conditional-noise and low-temperature inequalities."""
from math import log,exp,fsum,sqrt,prod,cos,pi,log1p
from random import Random
from itertools import product
rng=Random(638831)
for i in range(600):
    m=rng.randrange(1,8); n=1<<m; r=rng.uniform(.02,.999);e=(1-r)/2
    a=[rng.random()**rng.uniform(1,10) if rng.random()<.7 else 0 for _ in range(n)];a[0]+=1e-3;P=[x/fsum(a) for x in a];D=fsum(p*log(n*p) for p in P if p)
    for j in range(m):P=[(1-e)*p+e*P[k^(1<<j)] for k,p in enumerate(P)]
    L=-log(fsum(map(min,P,reversed(P))));lower=max(0,sqrt((1-r*r)*(L+log(2)))-sqrt(log(2)))**2/r**2
    assert D+1e-10>=lower
print('600 noisy conditional-law bounds passed')
for i in range(250):
    q=rng.uniform(.005,.5);e=rng.uniform(.005,.495);r=1-2*e;z=1-sqrt(1-r*r);u=2*q*(1-q);xi=-log1p(-u*z);n=rng.randrange(1,5)
    rows=[]
    for j in range(n):
        x,y=rng.random(),rng.random();h=2*sqrt(x*y*(1-x)*(1-y))*cos(rng.random()*pi);v=x+y-2*x*y
        rows.append(((1-x)*(1-y),x*y,(v+r*h)/2,(v-r*h)/2))
    X=-sum(log(a+b+2*sqrt(c*d)) for a,b,c,d in rows)
    P=[prod(w) for w in product(*rows)];Q=[prod(w) for w in product(*[(a,b,d,c) for a,b,c,d in rows])]
    L=-log(fsum(map(min,P,Q)));assert X-1e-10<=L<=X+2*sqrt(X)+1e-10
    lam=.5*log((1-e)/e);plus=(1-e)*exp(-lam)+e*exp(lam);minus=(1-e)*exp(lam)+e*exp(-lam)
    t=1-(-u*log(plus)-xi)/(u*log(minus/plus));assert 0<t<1 and -u*((1+t)*log(plus)+(1-t)*log(minus))/2>xi
print('250 noisy product overlaps and strict fixed-length rate improvements passed')
for c in (.2,.5,.68,.693):
    M=-log((2-exp(c))/2);K=M+c+4;delta=exp(-K/c);q=(2-exp(c)-exp(-M))/(2*exp(4));assert (1-q)**2+q*q*exp(4)+q*(1-q)*(exp(c)+exp(-M))<1
    for _ in range(5000):
        x,y=rng.random(),rng.random();p=(x+y)/2;v=(x-y)/2;u=2*p*(1-p);h=2*sqrt(x*y*(1-x)*(1-y))*cos(pi*rng.random());z=(u+2*v*v-h)/2
        t=delta*rng.uniform(.0001,1);deficit=2*z+(1-u-2*v*v)*t;score=4*x*y+c*(u+2*v*v-z)-M*z
        assert score+1e-11>=c*log(t/deficit)
print('20000 joint-limit score increments passed')

# S3.D: coarse divergence versus progress at second-moment ratio above 1/2.
for q in (.01,.1,.25,.4,.49,.5):
    T=((1-q)**2,q*q,2*q*(1-q))
    def coarse(r):
        return fsum(p*log(p/t) for p,t in zip((1-2*q+q*r,q*r,2*q*(1-r)),T))
    benchmark=.5+coarse(.5)/(2*q*log(2))
    for j in range(1,1001):
        r=.5+j/2002
        a=coarse(r)+2*q*(1-r)*log(2)
        bound=4*q*(1-r)*log(2)
        assert a/bound>=benchmark-1e-12
        assert abs((coarse(r+1e-7)-coarse(r-1e-7))/2e-7-q*log((1-2*q+q*r)*r/(q*(1-r)**2)))<1e-6
print('6000 coarse-divergence derivative and progress comparisons passed')
