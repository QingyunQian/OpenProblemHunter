"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for a in [F(0),F(1,10000),F(1,100)]:
    T=[[1,1],[1,a]];A=T
    for l in range(2,7):
        A=[[sum(A[i][k]*T[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
        if l>=5:
            x,y=((8,5) if l==5 else (13,8))
            for i,j in product(range(2),repeat=2):
                R=F(11,10)*F([x,y][i]*[x,y][j],x)
                check(3*R/4<A[i][j]<R)
            print(a,l,A[1][1])
    check(a<F(9,16))
print("PC-90577 passed")
