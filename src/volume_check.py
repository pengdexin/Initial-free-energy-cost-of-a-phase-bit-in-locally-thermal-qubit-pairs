"""Check the fixed-type trial by direct log moment evaluation on central counts."""
from math import ceil, floor, log, log1p, tanh, cosh, sqrt, lgamma
for e in (.01,.05,.1,.2,.35):
    r=1-2*e; v=1-r*r; alpha=v/(r*r)
    for L in (200,1000,5000,20000):
        B=L+log(2); u=.375; N=ceil(L*L/u); costs=[]
        for m in {floor(N*u),ceil(N*u)}:
            s0=sqrt(2*alpha*B/m); lam=r*s0/v
            a=log(cosh(lam))+log1p(-r*tanh(lam)); b=log(cosh(lam))+log1p(r*tanh(lam))
            k=ceil((m*b+B)/(b-a));assert m/2<=k<=m and k*a+(m-k)*b<=-B+1e-8
            costs.append(m*log(2)-lgamma(m+1)+lgamma(k+1)+lgamma(m-k+1))
        print('eps %.3f L %5d alpha %.8f larger conditional sign cost/L %.8f'%(e,L,alpha,max(costs)/L))
