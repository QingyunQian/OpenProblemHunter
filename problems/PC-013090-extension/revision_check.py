"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
def basis(vecs):
    piv={}
    for v in vecs:
        v=list(map(F,v))
        for j,w in piv.items():
            a=v[j]
            if a:v=[x-a*y for x,y in zip(v,w)]
        if any(v):
            j=next(i for i,x in enumerate(v) if x)
            piv[j]=[x/v[j] for x in v]
    return list(piv.values())
for d in range(3,6):
    def unit(i,j):return [int(t==i*d+j) for t in range(d*d)]
    def times(a,b):
        return [sum(a[i*d+k]*b[k*d+j] for k in range(d)) for i,j in product(range(d),repeat=2)]
    I=[int(i==j) for i,j in product(range(d),repeat=2)]
    for case in range(4):
        edges=[unit(i+1,i) for i in range(d-1)]
        p=unit(0,d-1)
        if case<2:
            if case:p=[int(i==0 and j>=d-2) for i,j in product(range(d),repeat=2)]
            else:p=[int(i==0 and j in (0,d-1)) for i,j in product(range(d),repeat=2)]
            A=list(map(sum,zip(*edges)))
            S=[A,[x+y for x,y in zip(A,p)]]
        else:S=edges+[p,unit(0 if case==2 else 1,0 if case==2 else 1)]
        check(len(basis(S))==len(basis(S+[p])))
        B=[I]
        g=None
        L=[];R=[]
        for k in range(d*d+2):
            col=basis([x[::d] for x in B])
            row=basis([times(p,x)[:d] for x in B])
            L=basis(L+col);R=basis(R+row)
            if g is None and any(sum(a*b for a,b in zip(p[:d],w)) for w in col):g=k+1
            if k==1:r=max(len(col),len(row))
            if case==3 and k<d:check(len(L)==len(R)==k+1)
            if len(B)==d*d:break
            B=basis([times(a,b) for a in S for b in B])
        check(len(B)==d*d and k<=g*(d-1)+d)
        if case==1:check(g==d-1 and k==g*(d-1)+d)
        if case>=2:check(g==d and r==(2 if case==2 else 1) and k<=1+d*(d-r)+d)
        print("dimension, example, return, branching, index",d,case,g,r,k)
print("Issue 5189 revision checks passed")
