def check(value):
    if not value: raise ArithmeticError("test failed")

# Exhaust the two-point kernel for every binary predicate, including tuple collisions.
from itertools import product
from fractions import Fraction as F
for r in [1,2,3]:
    B=list(product([-1,1],repeat=r))
    def character(x,m):
        p=1
        for j,a in enumerate(x):
            if m>>j&1:p*=a
        return p
    # Enumerate joint literal tuples for each possible Hamming distance on 3 spins.
    for h in range(4):
        R=F(3-2*h,3)
        pairs={}
        for I in product(range(3),repeat=r):
            for t in B:
                u=tuple(-s if i<h else s for i,s in zip(I,t))
                pair=(B.index(t),B.index(u))
                pairs[pair]=pairs.get(pair,0)+1
        for f in product([0,1],repeat=len(B)):
            emp=F(sum(w*f[i]*f[j] for (i,j),w in pairs.items()),6**r)
            coeff=[F(sum(v*character(x,m) for x,v in zip(B,f)),2**r) for m in range(2**r)]
            check(emp==sum(c*c*R**m.bit_count() for m,c in enumerate(coeff)))
    print(r,2**(2**r),"truth tables, four overlaps, exact covariance")
