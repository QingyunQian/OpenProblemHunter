def check(value):
    if not value: raise ArithmeticError("test failed")

from math import comb
from fractions import Fraction as Q

def u(k):
    return Q(comb(2*k,k),4**k)

def partial(n):
    return 1+sum((u(k)**2-u(k-1)*u(k+1))/2**k for k in range(1,n+1))

check(partial(12)**2<Q(870115,10**6))
lo,hi=partial(40)-Q(1,2**40),partial(40)
check(Q(87011484661,10**11)<lo**2<hi**2<Q(87011484663,10**11))
# Same support, distinct phases give |1+omega|^2=1.
# Different cyclic shifts share just one coordinate.
for k in range(1,10):
    purity=(1+Q(3,k))/4
    check((3*purity-1)/2 >= Q(9-k,64))
for r in range(3):
    check(4*(3-r)>=3+r-1)
print("SIC block deficits and all residue classes passed")
print("0.87011484661 < limiting score bound < 0.87011484663")
