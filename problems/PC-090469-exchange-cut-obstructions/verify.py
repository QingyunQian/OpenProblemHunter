if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
from itertools import product
# Unnormalized up-gauge states in the one-down basis (q1,q2,q3).
z=(-1,1,0)
o=(-1,-1,2)
pair=(-1,0,1)
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
def probability(a,b):
    return F(dot(a,b)**2,dot(a,a)*dot(b,b))
a,b=[probability(pair,u) for u in (z,o)]
assert (a,b)==(F(1,4),F(3,4)) and (a-b)**2==F(1,4) and 4*a*b==F(3,4)
M=[1-F(2*u[2]**2,dot(u,u)) for u in (z,o)]
assert M==[1,F(-1,3)]
for lam in (1,-3):
    K=[(1+lam*x*y)/2 for x,y in product(M,repeat=2)]
    print("sector",lam,*K)
    assert all(K)
assert sum(x*x for x in z)==2
possible=[c for c in product(range(10),repeat=5) if sum(c)<=9 and c[1]>=2
          and c[2]>=3 and c[3]>=2 and c[4]>=1 and (c[4]>=2 or c[0]>=2)]
assert possible==[(0,2,3,2,2)]
print("only surviving count vector through nine",possible[0])
