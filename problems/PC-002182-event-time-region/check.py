"""Exact discrete analogues of the cost dual and independent shift arguments."""
from itertools import product,permutations
from fractions import Fraction as F
def check(b):
    if not b: raise ArithmeticError()
xs=list(product(range(-1,2),repeat=3))
for x,y in product(xs,repeat=2):
    v=min(sum((a-b)**2 for a,b in zip(x,p)) for p in permutations(y))
    check(v==sum((a-b)**2 for a,b in zip(sorted(x),sorted(y))))
    for k in (-2,1,3):
        w=sum((a-b-k)**2 for a,b in zip(sorted(x),sorted(y)))
        check(w==v+3*k*k+2*k*(sum(y)-sum(x)))
    # Assign Kantorovich potentials by shortest paths on the matched pairs.
    a,b=sorted(x),sorted(y)
    c=[[(u-v)**2 for v in b] for u in a]
    f=[0]*3
    for j in range(3):
        f=[min(f[i]+c[i][k]-c[i][i] for i in range(3)) for k in range(3)]
    g=[c[i][i]-f[i] for i in range(3)]
    check(all(g[i]+f[k]<=c[i][k] for i,k in product(range(3),repeat=2)))
    check(sum(g)+sum(f)==v)
for s in (F(1,5),F(1,2),F(3,2),F(5)):
    q=1/(2*s)
    check(s*q==F(1,2))
    for j in range(1,100):
        r=F(j,10)
        check(r*s*s+q*q/r>=1)
print('729 three-atom transport pairs with exact dual and shifts. Gaussian support bounds passed')
