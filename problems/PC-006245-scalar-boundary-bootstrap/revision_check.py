"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
# Direct angular reduction: q in [(C-P)/2,(C+P)/2].
# Compare a 3D weighted angular moment after q' substitution with the C integral.
def midpoint(f,a,b,n):
    h=(b-a)/n
    return h*sum(f(a+(j+.5)*h) for j in range(n))
for P in (1.,2.):
    M=6.
    def radial(q):
        lo=abs(q-P)
        hi=min(q+P,M-q)
        return 0 if hi<=lo else (exp(-q-lo)-exp(-q-hi))/P
    split=sorted({0.,P,(M-P)/2,(M+P)/2})
    total=sum(midpoint(radial,l,h,400) for l,h in zip(split,split[1:]))
    check(abs(total-(exp(-P)-exp(-M)))<3e-6)
def channel(A,B,P,mu):
    k=A+B
    t=2/(A+P) if A==B else 2*log((B+P)/(A+P))/(B-A)
    return (2/k*log(mu*mu/((A+P)*(B+P)))+t)/(32*pi*pi)
def bubble(ks,m):
    return sum(channel(a,b,p,m) for a,b,p in ks)
# Four closed vectors (1,0), (0,1), (-2,0), (1,-1).
v=((1,0),(0,1),(-2,0),(1,-1))
def shapes(v):
    k=[hypot(*x) for x in v]
    return [(k[0]+k[j],sum(k[i] for i in range(1,4) if i!=j),hypot(v[0][0]+v[j][0],v[0][1]+v[j][1])) for j in range(1,4)]
s=shapes(v)
for p in permutations(v):check(isclose(bubble(shapes(p),1.),bubble(s,1.),abs_tol=1e-12))
K=sum(hypot(*x) for x in v)
check(abs(bubble(s,e)-bubble(s,1.)-2/K*3/(16*pi*pi))<1e-12)
def member(a,b,d):return b==a*a and isfinite(d)
check(member(2,4,-1) and not member(2,3,-1))
def row(v):
    k=sum(v)
    return (-2/k,2*log(k)/k,4*sum(t*t for t in v)/k**3)
mat=[row(v) for v in ((1,1,1,1),(1,1,.5,1.5),(2,2,2,2))]
check(abs(sum((1 if (i-j)%3==2 else -1)*mat[0][i]*mat[1][j]*mat[2][3-i-j] for i,j in permutations(range(3),2)))>1e-5)
print("Issue 5101 revision checks passed")
