# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from itertools import product
a=F(1)
h=F(1,2)
lattice=list(product([j*h for j in range(-3,9)],repeat=3))
def active(center):
    return {p for p in lattice if sum((x-y)**2 for x,y in zip(center,p))<a*a}
for r in (F(5,2),F(2),F(2,5)):
    shared=active((0,0,0)) & active((r,0,0))
    if not (r<3*a and bool(shared)==(r<2*a)):raise ArithmeticError
    print('timelike, r/a =',r,'common spins',len(shared))
for d in range(1,5):
    w=F(2*(2**(d+1)-2),d+1)
    if d==3 and w!=7: raise ArithmeticError
    print('d',d,'W/(V a^(d+1))',w,'pair displacement volume/(V a^(d+1))',F(1,2**d))
