# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as Q
from itertools import product
from math import log,exp
def nb(p):
    x,y=p
    return {(x+1,y),(x-1,y),(x,y+1),(x,y-1)}
def hole(L):
    path=[(x,0) for x in range(L)]
    removed={(x,y) for x in range(1,L+2) for y in range(-1,2)}-set(path)
    pin=(L,0)
    assert nb(pin)-removed=={path[-1]}
    for i in range(1,L):
        assert nb(path[i])-removed=={path[i-1]}|({path[i+1]} if i<L-1 else set())
    assert not removed.intersection(path)
for L in range(1,20):hole(L)
print('hole geometry verified for lengths 1 through 19')
for q in (3,4,6):
    t=5 # exp(beta)
    tau=Q(t-1,t+q-1)
    m=Q(2,7) # illustrative anchor magnetization, not an infinite-volume estimate
    for L in range(1,6):
        weights=[]
        for c in range(q):
            Z=0
            for spins in product(range(q),repeat=L):
                a=spins[0]
                p=Q(1-m,q)+m*(a==0)
                w=spins+(c,)
                Z+=p*t**sum(x==y for x,y in zip(w,w[1:]))
            assert Z==Q((t+q-1)**L,q)*(1+(q*(c==0)-1)*m*tau**L)
            weights.append(Z)
        assert len(set(weights[1:]))==1
        assert weights[0]>weights[1]
    print('q',q,'path partition functions verified by direct summation')
# Rounding the phase probabilities for illustrative bias sizes.
for eps in (.1,.01,.001):
    target=[.01,.22,.27,.50]
    counts=[round(log(x/min(target))/eps) for x in target]
    w=[exp(k*eps) for k in counts]
    probs=[x/sum(w) for x in w]
    assert max(abs(log(x/y)) for x,y in zip(probs,target))<=eps+1e-14
    print('log bias',eps,'counts',counts,'max weight error %.6g'%max(abs(x-y) for x,y in zip(probs,target)))
