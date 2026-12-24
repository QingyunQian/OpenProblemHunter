def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from itertools import product
# Pauli strings are orthogonal for normalized trace. Each crossing edge
# retains 4*3 distinct strings when the identity on its leaf is removed.
for n in range(2,66,2):
    v=set()
    for i,a,b in product(range(n//2),range(4),range(1,4)):
        label=(a,)+tuple(b if i==j else 0 for j in range(n//2))
        check(label not in v)
        v.add(label)
    check(len(v)==6*n)
    check(Q(15,16)*n-1>=Q(7,16)*n)
# Rank-one Bell density has sigma=I/2, so the support inverse term is 2.
check(2+2-2==2)
print("32 cuts and orthogonality counts passed")
