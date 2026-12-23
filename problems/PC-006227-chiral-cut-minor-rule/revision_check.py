"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
# Homogeneous two-component arrays, all momenta outgoing on left.
def br(a,b):return a[0]*b[1]-a[1]*b[0]
def trees(w):
    # fixed angle spinors for the three cut legs
    ell=[(1,1),(1,2),(2,-1)]
    dot=[(5+2*w,3),(-3+7*w,4),(-1+5*w,6)]
    # check: 5*(1,1)-3*(1,2)-(2,-1)=(0,0)
    M=[[sum(a[i]*b[j] for a,b in zip(ell,dot)) for j in (0,1)] for i in (0,1)]
    # Wedge of the total momentum is linear in w. Supply its coefficient at zero.
    detdot=sum(br(ell[i],ell[j])*br([(2,3),(7,4),(5,6)][i],[(2,3),(7,4),(5,6)][j]) for i,j in combinations(range(3),2))
    result=[]
    for sign,x,y in [(1,(1,0),(0,1)),(-1,(2,3),(1,-2))]:
        det=br(x,y)
        u=[-sign*F(y[1]*M[0][i]-y[0]*M[1][i],det) for i in range(2)]
        v=[-sign*F(-x[1]*M[0][i]+x[0]*M[1][i],det) for i in range(2)]
        A=[x,y]+[(sign*a,sign*b) for a,b in ell]
        B=[u,v]+dot
        def pref(a,b):
            def pair(array,i,j):
                if not w and array is B and {i,j}=={0,1}:return F(detdot,det)*(1 if i==0 else -1)
                return br(array[i],array[j])
            def pt(order):return prod(pair(a,i,j) for i,j in zip(order,order[1:]+order[:1]))
            def term(i,j,k,l,m):
                return F(pair(a,i,j)*pair(b,i,j)*pair(a,k,l)*pair(b,k,l),pt([i,j,k,l,m])*pt([j,i,l,k,m]))
            return term(0,1,2,3,4)+(term(0,2,1,3,4) if w else 0)
        result.append((pref(A,B) if w else F(br(A[0],A[2])*br(B[0],B[2])*br(A[1],A[3])*br(B[1],B[3]),prod(br(A[i],A[j]) for order in ([0,2,1,3,4],[2,0,3,1,4]) for i,j in zip(order,order[1:]+order[:1]))),pref(B,A),br(x,y),br(u,v) if w else F(detdot,det)))
    L,R=result
    return L[0]*R[1]*(L[2]*R[3])**8,L[1]*R[0]*(L[2]*L[3])**8
a,b=trees(F(0))
print("leading terms",a,b,"sum",a+b)
check(a*b>0)
for j in (5,7):
    w=F(1,10**j)
    c,d=trees(w)
    check(abs((c+d)/w**7/(a+b)-1)<F(1,1000))
print("Issue 5035 revision checks passed")
