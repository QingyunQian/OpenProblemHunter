"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Exact Markov update of two-copy swap coefficients for small paths.
for n in range(2,7):
    full=(1<<n)-1
    data={0:F(1)}
    for i in range(0,n-1,2):
        data={k|(j<<i):v/5 for k,v in data.items() for j in (0,3)}
    def traces():
        return [sum(v*2**(2*n-(k^mask).bit_count()) for k,v in data.items()) for mask in (0,full)]
    start=traces()
    for step in range(4):
        old=sum(v for k,v in data.items() if k not in (0,full))
        for parity in (0,1):
            for i in range(parity,n-1,2):
                out={}
                for k,v in data.items():
                    t=(k>>i)&3
                    for l,w in ([(k,v)] if t in (0,3) else [(k&~(3<<i),2*v/5),(k|(3<<i),2*v/5)]):
                        out[l]=out.get(l,0)+w
                data=out
        check(traces()==start)
        check(sum(v for k,v in data.items() if k not in (0,full))<=F(4,5)*old)
        check(data.get(0,0)+data.get(full,0)<=F(4,2**n))
for h in range(1,7):
    for s,j in product(range(2**h+1),repeat=2):
        check(F(2**(h+1)-2*(s+2**h-j),2**(h+1))==F(j-s,2**h))
print("Swap twirls, trace conservation, mixed mass and equality gap checked")
print("PC-4809 passed")
