# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from collections import defaultdict
from math import log,isclose
p,q = F(3,4),F(1,4)
lab='AGBCDBAEF'
N=len(lab)
rates = {(i,j): F(0) for i in range(N) for j in range(N)}
for i in range(N):
    j=(i+1)%N
    rates[i,j],rates[j,i]=[(2*p,F(1)),(F(1),2*q),(p,q)][min(i,2)]
for i in range(N):
    rates[i,i]=-sum(rates[i,j] for j in range(N))
assert all(sum(rates[i,j] for i in range(N))==0 for j in range(N))
sigma = sum(float(v/N)*log(v/rates[j,i]) for (i,j),v in rates.items() if v>0)
for alphabet,expected in [('ABCDEFG',[1,1]),('ABCDEF',[.75,1.25]),('CDEF',[1,1]),('CE',[0,0])]:
    R=rates.copy()
    left=list(range(N))
    for i,s in enumerate(lab):
        if s in alphabet: continue
        left.remove(i)
        R={(a,b):R[a,b]-R[a,i]*R[i,b]/R[i,i] for a in left for b in left}
    paths={(i,j):R[i,j]/N for i in left for j in left if R[i,j]>0}
    assert all(lab[i]!=lab[j] for i,j in paths)
    prev=0
    for k,target in enumerate(expected,1):
        words=defaultdict(F)
        for path,w in paths.items():
            words[''.join(lab[i] for i in path)]+=w
        D=sum(float(w)*log(w/words[s[::-1]]) for s,w in words.items())
        ratio=(D-prev)/sigma
        print(alphabet,k,round(ratio,9))
        assert isclose(ratio,target,abs_tol=1e-10)
        prev=D
        paths={s+(j,):w*R[s[-1],j]/(-R[s[-1],s[-1]]) for s,w in paths.items()
               for j in left if R[s[-1],j]>0}
