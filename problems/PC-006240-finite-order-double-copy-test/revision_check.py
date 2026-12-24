"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
for s,t in product(range(1,6),repeat=2):
    x=F(s*t,s+t)
    check(x*(F(1,s)+F(1,t))==1)
    check((s+t)*F(s+t,2)==s*t+F(s*s+t*t,2))
    for h in range(-2,3):
        check((s+h)+(t-h)==s+t)
        check((s+h)*s+(t-h)*t-s*s-t*t==h*(s-t))
for a,b in product(range(-3,4),repeat=2):
    check(a-(a+b)+b==0)
print("Issue 5103 revision checks passed")

import sympy as sy
s,t=sy.symbols('s t')
u=-s-t
ch=[s,t,u]
orient=[(0,1,2,3),(1,2,0,3),(2,0,1,3)]
def color(x):
    d=lambda i,j: int(x[i]==x[j])
    c=[d(i,k)*d(j,l)-d(i,l)*d(j,k) for i,j,k,l in orient]
    return c+[sum(d(i,j)*d(k,l) for i,j,k,l in orient)]
C=sy.Matrix([color(x) for x in product(range(3),repeat=4)])
check(C.rank()==3 and C[:,:3].rank()==2 and C[:,:3]*sy.ones(3,1)==sy.zeros(81,1))
B=C.extract(C.T.rref()[1],range(4))
def nums(h):
    return sy.Matrix([v*(h[(i+2)%3]-h[(i+1)%3])/3 for i,v in enumerate(h)])
N=nums(ch)
check(sy.expand(sum(N))==0)
table={}
for v,(i,j,k,l) in zip(ch,orient):
    for a,b in [(i,j),(k,l)]:
        table[a,b]=table[b,a]=v
for p in permutations(range(4)):
    cp=sy.Matrix([color([x[i] for i in p]) for x in product(range(3),repeat=4)])
    h=[table[p[i],p[j]] for i,j,_,_ in orient]
    for j,v in enumerate(h):
        k=ch.index(v)
        sign=int(cp[:,j]==C[:,k])*2-1
        check(cp[:,j]==sign*C[:,k] and sy.expand(nums(h)[j]-sign*N[k])==0)
    check(cp[:,3]==C[:,3])
Q=s*t*u
def coeff(v):
    return sy.Matrix([sy.Poly(sy.cancel(z),s,t).coeff_monomial(s**i*t**(k-i))
                      for z in v for k in range(5) for i in range(k+1)])
def amp(n):
    return B[:,:3]*sy.diag(t*u,s*u,s*t)*n
m=[1,s,t,s*s,s*t,t*t]
L=sy.Matrix.hstack(*(coeff(amp(sy.Matrix(h)*v)) for v in m for h in [(1,0,-1),(0,1,-1)]))
Z=sy.Matrix.hstack(*L.T.nullspace()).T
good=coeff(Q*(-t*B[:,0]+s*B[:,1]))
bad=coeff(Q*B[:,3])
check(coeff(amp(N))==good and (Z*good).is_zero_matrix and not (Z*bad).is_zero_matrix)
sewn=sy.cancel(sum(n*n/v for n,v in zip(N,ch)))
check(sy.expand(sewn+Q)==0)
w=sy.Symbol('w')
check(sy.solve(sy.Poly(sy.expand(sewn-w*Q),s,t).coeffs(),w)=={w:-1})
P=[(-1,0,0,-1),(-1,0,0,1),(1,1,0,0),(1,-1,0,0)]
E=[(0,0,1,0)]*4
def dot(x,y):return x[0]*y[0]-sum(a*b for a,b in zip(x[1:],y[1:]))
def K(e):
    def ff(i,j):
        return 2*(dot(P[i],P[j])*dot(e[i],e[j])-dot(P[i],e[j])*dot(e[i],P[j]))
    return sum(ff(i,j)*ff(k,l) for i,j,k,l in orient)
check(K(E)!=0 and all(K(E[:j]+[P[j]]+E[j+1:])==0 for j in range(4)))
print('SU(2): rank',C.rank(),'crossing 24/24, L',L.shape,'rank',L.rank(),'left nullity',Z.rows)
print('b=0, a unrestricted, sewing = -stu, Ward sample K =',K(E))
