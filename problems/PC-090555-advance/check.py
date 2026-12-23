"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for a in range(1,6):
    j=3*a
    for l in range(j,j+9):
        check(2*l-2+2*a==2*(l+a-1))
        check(comb(l+j-j,j)*comb(l+6*a,6*a)==comb(l,j)*comb(l+2*j,2*j))
def det(A):
    A=[list(map(F,row)) for row in A]
    d=1
    for i in range(len(A)):
        t=next(j for j in range(i,len(A)) if A[j][i])
        if t!=i:A[i],A[t]=A[t],A[i];d=-d
        d*=A[i][i]
        for j in range(i+1,len(A)):
            f=A[j][i]/A[i][i]
            A[j]=[v-f*w for v,w in zip(A[j],A[i])]
    return d
for l,j in [(4,3),(5,3),(7,6)]:
    I=list(combinations(range(l),j))
    A=[[det([[(x+1)**p for p in P] for x in X]) for P in I] for X in I]
    check(det(A)==prod(factorial(i) for i in range(l))**comb(l-1,j-1))
print("Exterior Vandermonde determinants checked for three cluster sizes")
print("PC-90555 passed")
