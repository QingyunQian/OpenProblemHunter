"""Input norm costs and the typical-mask truncation in a two-register channel."""
from fractions import Fraction as F
from itertools import product
from math import comb
branches=[(F(1,4),1),(F(1,4),2),(F(1,4),4),(F(1,4),8)]
for n in range(1,7):
    kept=loss=F()
    for pat in product(branches,repeat=n):
        p=d=1
        for r,b in pat:p*=r;d*=b
        if d*d<=2**(3*n+2):
            kept+=p*d
        else:loss+=p
    assert kept*kept<=2**(3*n+2)*(1-loss)**2
    print('registers',n,'truncated cost',kept,'lost mass',loss)
for n in (20,60,120,240):
    cutoff=n*3//5
    f=sum(comb(n,k) for k in range(cutoff+1,n+1))
    mass=sum(comb(n,k)*2**k for k in range(cutoff+1))
    assert mass<=2**cutoff*(2**n-f)
    print('half erasure',n,'tail',float(F(f,2**n)))

# A classical-output channel with noncommuting effects. For a rank-one
# effect its norm equals its trace. The full tetrahedral qubit POVM has
# four rank-one effects of trace 1/2 and sums to I. Keep a fraction 1-q.
for q in [F(0), F(1,3), F(1)]:
    L=4*(1-q)*F(1,2)
    trace_V=L+q
    assert trace_V==2-q and trace_V<=L+1
    print("tetrahedral effect cost, lost mass, completion",L,q,trace_V)
