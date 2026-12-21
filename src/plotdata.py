from math import comb,fsum,exp,log
from itertools import product
from pathlib import Path
def binom(n,p):return [comb(n,k)*p**k*(1-p)**(n-k) for k in range(n+1)]
def conv(P,Q):
 x=[0.]*(len(P)+len(Q)-1)
 for i,j in product(range(len(P)),range(len(Q))):x[i+j]+=P[i]*Q[j]
 return x
P=binom(100,.6);F=[int(k==60) for k in range(101)];A=binom(100,.58);B=conv(binom(60,.9),binom(40,.1))
with open('hist.dat','w') as f:
 print('x iid fixed outiid outfix',file=f)
 for i in range(101):print(2*i-100,P[i],F[i],A[i],B[i],file=f)
for p,u,v in zip([P,F,A,B],[20,20,16,16],[96,0,97.44,36]):
 assert abs(fsum(p)-1)<1e-12 and abs(fsum((2*i-100-u)**2*x for i,x in enumerate(p))-v)<1e-10
 print('mean',u,'variance',v,'error',fsum(p[:50])+.5*p[50])
with open('time.dat','w') as f:
 print('t all trial',file=f)
 for j in range(101):print(j/125,exp(2*j/125)-1,exp(2*j/125),file=f)
