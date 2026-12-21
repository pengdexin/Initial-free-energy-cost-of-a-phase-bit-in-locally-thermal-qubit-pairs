"""Exact mesh and interpolation certificate for the quarter-filling bracket."""
from fractions import Fraction as F

def log_bounds(x,m=18):
    assert x>0
    y=(x-1)/(x+1)
    z=y*y
    value=F(0)
    for i in reversed(range(m)):
        value=F(1,2*i+1)+z*value
    value*=2*y
    rem=2*abs(y)**(2*m+1)/((2*m+1)*(1-z))
    return value-rem,value+rem

q=F(1,4); N=8192; c=F('0.535544')
T=((1-q)**2,q*q,q*(1-q))
B=tuple(map(F,['.5625000135796','.0877296400448','.3497703463756']))
assert sum(B)==1
logs=[log_bounds(b/t) for b,t in zip(B,T)]
g,h=zip(*logs)
curv=2*max(abs(g[0]+g[1]-2*h[2]),abs(h[0]+h[1]-2*g[2]))+8*c
# All logarithms multiplied by nonnegative coefficients on the mesh.
def lower(i):
    p=F(i,N);a=2*p*(1-p)
    return (1-p)**2*g[0]+p*p*g[1]+a*g[2]+c*log_bounds(1-a)[0]
margin=min(map(lower,range(N+1)))-curv/(8*N*N)
assert margin>F('1e-8')
r=F('.325375'); law=(1-q*(2-r),q*r,2*q*(1-r))
num=sum(x*log_bounds(x/t)[1] for x,t in zip(law,T))
den=-q/r*log_bounds(1-2*r*(1-r))[1]
assert num>0 and den>0 and num/den<F('.537373')
print('8193 rational nodes, 18 terms per log. Lower margin exceeds 1e-8. Upper ratio below 0.537373.')
print('Approximate margin and upper ratio:',float(margin),float(num/den))
