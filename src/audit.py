"""Independent tests of the manuscript table, filtered state, and pinching map."""
from fractions import Fraction as F
from itertools import product
from math import prod, log, isclose
from pathlib import Path
import re
from certificate import W,V
tex=Path('paper.tex').read_text()
table=tex.split(r'\label{weights}')[1].split(r'\end{table}')[0]
rows=re.findall(r'([EJPR]{3})\s*&\s*(\d+)',table)
assert len(rows)==26 and {w:int(n) for w,n in rows}==W
assert all(sum(v)==4 and (v[2]-v[3])**2<=4*v[0]*v[1] for v in V.values())
arrays=re.findall(r'A_[e+\-]&=\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}',tex)
assert len(arrays)==3
mat=[[int(x) for x in re.findall(r'\d+',a)] for a in arrays]
assert all(len(a)==9 for a in mat)
occ=(0,2,1,1); tag=(0,0,1,2); sig=(0,0,1,-1)
words=list(product(range(4),repeat=3))
def score(w,first):
    values=[sig[x] for x in w if sig[x]]
    if len(values)==3 and not first:return -prod(values)
    return values[0] if values else 0
for w in words:
    num=sum(n*prod(V[a][x] for a,x in zip(row,w)) for row,n in W.items())
    i,j,k=(tag[x] for x in w)
    assert num==mat[i][3*j+k]
print('Table I, local PPT inequalities, three displayed arrays and 64 entries agree.')
for y,q,d in [(F(1),F(1,2),F(2,7)),(F(1,3),F(4711,18694),F(2322,9347))]:
    for first in [True,False]:
        weights={w:y**sum(occ[x] for x in w)*{0:35,1:49,-1:25}[score(w,first)] for w in words}
        norm=sum(weights.values());law={w:v/norm for w,v in weights.items()}
        assert sum(v*score(w,first) for w,v in law.items())==d
        for i in range(3):
            assert sum(v*occ[w[i]] for w,v in law.items())==2*q
            for a,b in product(range(4),repeat=2):
                probs=[weights[(a,b)[:i]+(x,)+(a,b)[i:]] for x in range(4)]
                assert (probs[2]-probs[3])**2<=4*probs[0]*probs[1]
        thermal=((1-q)**2,q*q,q*(1-q),q*(1-q))
        cost=sum(float(v)*log(v/prod(thermal[x] for x in w)) for w,v in law.items())
        assert isclose(cost,.0473447605794854 if y==1 else .0412376113848161,abs_tol=1e-13)
        if y==F(1):
            Jmean=sum(v*prod(1 if x != 2 else -1 for x in w) for w,v in law.items())
            assert Jmean==(F(-1,294) if first else F(11,294))
            print('Recorded witness mean (%s) ='%('first' if first else 'three-sign'),Jmean)
    print('Both orientations and all conditional pairs checked at q =',q,'d =',d,'C = %.12f'%cost)
# Test both linear maps on all 16 matrix units. Use unnormalized odd vectors.
vecs=((1,0,0,0),(0,0,0,1),(0,1,1,0),(0,1,-1,0))
exc=(0,1,1,2);swap=(0,2,1,3)
for i,j,k,l in product(range(4),repeat=4):
    pin=sum(F(v[i]*v[j]*v[k]*v[l],sum(x*x for x in v)**2) for v in vecs)
    avg=F(int((i,j)==(k,l))+int((swap[i],swap[j])==(k,l)),2) if exc[i]==exc[j] else 0
    assert pin==avg
print('Common phase average followed by random swap equals pinching on 16 matrix units (256 entries).')

# Independent rational reconstruction after the diagonal local filter.
for lam in (F(1), F(1,3)):
    pair={a:tuple(F(v)*lam**k for v,k in zip(vec,occ)) for a,vec in V.items()}
    for t in pair.values():
        assert min(t)>=0 and (t[2]-t[3])**2<=4*t[0]*t[1]
    row_norm={row:prod(sum(pair[a]) for a in row) for row in W}
    total=sum(W[row]*row_norm[row] for row in W)
    mix={w:sum(W[row]*prod(pair[a][i] for a,i in zip(row,w)) for row in W)/total for w in words}
    assert sum(mix.values())==1
    for first in (True,False):
        raw={w:lam**sum(occ[i] for i in w)*{1:F(7,5),0:F(1),-1:F(5,7)}[score(w,first)] for w in words}
        Z=sum(raw.values()); P={w:p/Z for w,p in raw.items()}
        if not first:
            assert P==mix
            triple=[w for w in words if min(w)>=2]
            assert all(sum(P[w]*sig[w[i]] for w in triple)==0 for i in range(3))
            assert sum(P[w]*prod(sig[i] for i in w) for w in triple)==-F(12,37)*sum(P[w] for w in triple)
        J=(lam**2,F(1),-lam,lam)
        for r in (F(0),F(4,5),F(35,36),F(1)):
            flip=(1-r)/2
            val=F(0)
            for w,p in P.items():
                for ops in product(*[(0,1) if i>=2 else (0,) for i in w]):
                    val+=p*prod((flip if op else 1-flip)*J[5-i if op else i] if i>=2 else J[i] for op,i in zip(ops,w))
            assert val==8*lam**6/Z*(1+F(12,35)*(-3*r+(0 if first else r**3)))
            if first: assert (val<0)==(r>F(35,36)) and (val==0)==(r==F(35,36))
            if r==1:print('filter',lam,'first' if first else 'modified','ideal witness',val)
print('Exact filtered mixtures, triple moment and 16 visibility checks passed.')
