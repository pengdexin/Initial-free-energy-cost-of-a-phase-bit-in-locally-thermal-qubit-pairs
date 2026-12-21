"""Exact six-qubit certificate. Standard library only. No solver required."""
from fractions import Fraction as F
from itertools import product
from math import prod
# 00, 11, +, - in this order
V={'E':(2,2,0,0),'J':(0,0,2,2),'P':(1,1,2,0),'R':(1,1,0,2)}
W=dict(PRE=1,EEP=1,EEJ=12,EPE=1,REE=1,PPR=49,EJE=1,JRR=13,EJR=12,PRP=37,ERR=1,EPP=37,PJE=10,JPP=25,EEE=9,RJR=11,PEP=11,JRJ=12,JEE=1,JEJ=1,RPJ=1,JJE=2,RPP=10,RJJ=13,JRE=11,JER=11)
assert sum(W.values())==294 and min(W.values())>=0

def orient(w):
    signs=[5-2*k for k in w if k>=2]
    return -prod(signs) if len(signs)==3 else next(iter(signs),0)

if __name__=='__main__':
    for word in product(range(4),repeat=3):
        sign=orient(word)
        numerator=sum(v*prod(V[key][x] for key,x in zip(row,word)) for row,v in W.items())
        assert numerator==8*(35 if not sign else 37+12*sign),(word,numerator)
    print('All 64 refined probabilities agree as integers. Weight sum',sum(W.values()))
    print('At q=1/2 bias =',F(7*12,294),'and phase multiplier sinh b =',F(12,35))
    for row,v in W.items():print(row,v)
