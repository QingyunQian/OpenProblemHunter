"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Signed permutations on (answer,control,target). Conjugated probe is Z or -X.
for a,c,t in product(range(2),repeat=3):
    z=1
    b,u=c,t
    for j in range(4):
        b^=1
        if a and b:
            z*=-1
            u^=1
        else:z*=(-1)**u
    check((b,u,z)==(c,t,(-1)**a))
for r in range(101):
    p=F(r,100)
    if p<=F(1,3) or p>=F(2,3):
        vals=[1-2*p,1-2*(1-p)]
        check(sum(vals)==0 and sum(x*x for x in vals)/2>=F(1,9))
        check(all(((-1)**h*x<0)==(p>F(1,2)) for h,x in enumerate(vals)))
print("Echo action, complement, variance and sign decoding checked")
print("PC-7338 passed")
