"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
triples=[(0,1,2),(2,3,4),(4,5,0),(1,3,5)]
def rows(a):
    r=[]
    for l,(i,j,k) in enumerate(triples):
        row=[F(0)]*6
        row[i],row[j],row[k]=F(1),a[2*l],a[2*l+1]
        r.append(row)
    return r
def inverse(a):
    m=rows(a)
    piv=[]
    for j in range(6):
        k=len(piv)
        t=next((s for s in range(k,4) if m[s][j]),None)
        if t is None:continue
        piv.append(j)
        m[k],m[t]=m[t],m[k]
        m[k]=[v/m[k][j] for v in m[k]]
        for l in range(4):
            if l!=k:m[l]=[u-m[l][j]*v for u,v in zip(m[l],m[k])]
    check(len(piv)==4)
    free=[j for j in range(6) if j not in piv]
    C=[[-m[piv.index(i)][j] if i in piv else F(i==j) for j in free] for i in range(6)]
    def p(i,j):return C[i][0]*C[j][1]-C[i][1]*C[j][0]
    return [v for i,j,k in triples for v in (p(k,i)/p(j,k),p(i,j)/p(j,k))]
a=list(map(F,(2,3,5,7,11,13,17,19)))
for i in range(-1,8):
    b=a[:]
    if i>=0:b[i]=F(0)
    check(inverse(b)==b)
print("one generic point and eight deletion divisors inverted exactly")
print("Issue 5106 revision checks passed")
