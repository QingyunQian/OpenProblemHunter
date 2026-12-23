"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Rational certificates for all thresholds. Positive rational powers are cleared.
check(F(5,2)<F(1258,1000)**4)
check(F(1,2)>F(840,1000)**4)
check((F(1258,1000)-F(840,1000))/2<F(21,100))
check(F(1,2)<(1-F(15,96))**4)
check(F(85,100)**4<F(806,1000)**3)
check(((1+F(806,1000))/2)**3<F(929,1000)**4)
check(2<F(12,10)**4)
check(F(79,100)/8>F(71,1000))
check(F(79,100)**4*F(52,100)**2/(51**2*F(3,2))>F(71,1000)**4)
check((4*F(4712,1000))**4*F(929,1000)**2<F(478,10)**3)
check((4*F(4712,1000))**4<51**3)
print("Integration, Holder, branching and walk thresholds checked over rationals")
# Direct inverse vs the three coupled identities on a square and a graph with a triangle.
def inv(M):
    n=len(M)
    R=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(M)]
    for j in range(n):
        R[j]=[x/R[j][j] for x in R[j]]
        for i in range(n):
            if i!=j:R[i]=[a-R[i][j]*b for a,b in zip(R[i],R[j])]
    return [r[n:] for r in R]
for u,v,j in product([4,5,-6],[4,6,-5],[0,1]):
    M=[[u,1,1,0],[1,v,j,1],[1,j,5,1],[0,1,1,-4]]
    G=inv(M)
    D=inv([r[1:] for r in M[1:]])
    Z=inv([r[2:] for r in M[2:]])
    t=1-j*Z[0][0]-Z[0][1]
    a=Z[0][0]
    d=j*j*Z[0][0]+2*j*Z[0][1]+Z[1][1]
    B=-j*Z[0][1]-Z[1][1]
    check(G[0][0]==1/(u-a-t*t/(v-d)))
    check(D[0][2]==B/(v-d))
    check(D[1][2]==Z[0][1]+(t-1)*B/(v-d))
    check(G[0][3]==-G[0][0]*(D[0][2]+D[1][2]))
print("Direct Schur identities checked on eighteen rational resolvents")
print("PC-90637 passed")
