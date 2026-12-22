"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for r,p,d in [(4,7,88),(4,6,86),(3,5,46),(3,4,44)]:
 b=F(r,3*r-2)
 check(3*b*(1-b/r)*(1-F(1,r))==(1-b/r)**2)
 check(ceil((2*r*(r-b)+p*(1-b/r))/b)==d)
# Tangent compression with y and Xv living in orthogonal subspaces.
# Columns B_i=e_i and A_i=sum_j C_ji e_j + e_(i+3), so B* A=C.
for h in [0,1,2j,2-3j]:
 C=[[0,h,1j],[-h.conjugate(),0,-2],[1j,2,0]]
 T=[[C[i][j] if i<3 and j<3 else int(i==j+3) for j in range(6)] for i in range(6)]
 sq=lambda M:sum(abs(x)**2 for row in M for x in row)
 H=[[T[i][j]+T[j][i].conjugate() for j in range(6)] for i in range(6)]
 check(isclose(sq(H),2*(sq(T)-sq(C))))
print("PC-90312 passed")
