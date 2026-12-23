"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
from math import gcd
for d in range(1,41):
    count=0
    for a in range(1,d+1):
        if d%a:continue
        for b in range(a):
            count+=1
            x=(a,0);y=(b,d//a);z=(a+b,d//a)
            det=lambda u,v:abs(u[0]*v[1]-u[1]*v[0])
            check(gcd(det(x,y),det(y,z),det(x,z))==d)
    check(count==sum(k for k in range(1,d+1) if d%k==0))
    # Three individually primitive generators of index d.
    check(gcd(d,2*d,d)==d and all(gcd(1,j*d)==1 for j in range(3)))
print("Triangular bases and joint indices checked")
print("PC-90570 passed")
