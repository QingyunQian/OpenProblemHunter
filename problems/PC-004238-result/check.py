"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for n in [12,18,24]:
    mask=(1<<n)-1
    def shift(x):return ((x<<1)&mask)|(x>>(n-1))
    def back(x):return (x>>1)|((x&1)<<(n-1))
    for x in range(1,1<<(n//6)):
        a=sum(1<<(6*j) for j in range(n//6) if x>>j&1)
        b=a^back(a)
        for t in range(2*n):
            old=(a,b)
            b^=shift(a)^back(a)
            a^=b
            check((a,b)==tuple(map(shift,old)))
            check((a|b).bit_count()==2*x.bit_count())
r=1e-5
check(-r*log(r)-(1-r)*log1p(-r)+r*log(3)<log1p(3**-4)/6)
print("All selected Pauli products translated through two circuits of the ring and entropy budget checked")
print("PC-4238 passed")
