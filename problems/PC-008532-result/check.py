def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as F
edges=[(0,1),(1,2),(2,3),(3,0),(0,2)]
spins=[(1,)+s for s in product([-1,1],repeat=3)]
states=[tuple(s[i]*s[j] for i,j in edges) for s in spins]
checks=0
for signs in product([-1,1],repeat=len(edges)):
    J=[s*3**i for i,s in enumerate(signs)]
    E=[-sum(x*y for x,y in zip(J,t)) for t in states]
    m=min(E); s=states[E.index(m)]
    f=[F(min(e for e,t in zip(E,states) if t[i]!=s[i])-m,2) for i in range(5)]
    for eps in [F(1,2),F(4),F(12),F(50),F(170)]:
        R=[F(sum(x!=y for x,y in zip(t,s)),5) for t in states]
        costs=[e-2*eps*r for e,r in zip(E,R)]
        for i,c in enumerate(costs):
            if c==min(costs):
                check(R[i]<=F(sum(x<=eps*R[i] for x in f),5))
                check(all(f[j]<=eps*R[i] for j in range(5) if s[j]!=states[i][j]))
                checks+=1
print("PY minimizing configurations tested",checks)
