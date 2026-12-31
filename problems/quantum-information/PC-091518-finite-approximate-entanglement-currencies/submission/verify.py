"""Auxiliary checks for the analytic estimates. No conversion rate is inferred from finite n."""
from fractions import Fraction as Q
from math import comb

def Lagrange(k,j):
    nodes=[Q(1,4)+Q(i,4*(k-1)) for i in range(k)]
    coeff=[Q(1)]
    for i,x in enumerate(nodes):
        if i==j: continue
        c=[Q(0)]*(len(coeff)+1)
        for a,v in enumerate(coeff):
            c[a]-=v*x
            c[a+1]+=v
        coeff=[w/(nodes[j]-x) for w in c]
    for i,x in enumerate(nodes):
        assert sum(v*x**l for l,v in enumerate(coeff))==(i==j)
    return sum(map(abs,coeff))

for k in [2,3,5,8,16]:
    rows=[Lagrange(k,j) for j in range(k)]
    assert sum(rows)<=36**(k-1)
    print('grid size',k,'inverse coefficient sum',float(sum(rows)))
# Loss budget at T=20 k. The expression decreases for k>=2
for k in range(2,65):
    T=20*k
    assert 128*(T+k)*36**(k-1)*2 < 2**T
print('tail vs inverse margin through grid size 64 passed')
for B in (1,2,5,9,16):
    for r in (Q(1,4),Q(1,32),Q(1,256)):
        p=r/B
        P=[comb(B,j)*p**j*(1-p)**(B-j) for j in range(B+1)]
        assert sum(P)==1 and P[1]>=r*(1-r)
        assert sum(j*P[j] for j in range(2,B+1))<=r*r
        assert P[1]<=r and sum(P[2:])<=r*r/2
        assert r/(1-P[0])<=2
print('block weights and tail checks passed')
