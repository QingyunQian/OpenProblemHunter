"""Exact checks for the compressed cubic interval and loss of fixed-source information."""
from fractions import Fraction as Q
from itertools import product

def dot(u,v):
    return sum(x*y for x,y in zip(u,v))

def mv(A,x):
    return [dot(r,x) for r in A]

def invcost(B,b):
    p,q=B[0]
    r,s=B[1]
    x,y=b
    assert q==r and p*s>q*r
    return (s*x*x-2*q*x*y+p*y*y)/(p*s-q*r)

# Distinct rational event spectra in a rotated four-state source basis.
signs=[[(-1)**sum(a*b for a,b in zip(i,j)) for j in product(range(2),repeat=2)]
       for i in product(range(2),repeat=2)]
count=0
for lam in product([Q(i,7) for i in (1,2,4,6)],repeat=4):
    A=[[sum(x*y*w for x,y,w in zip(r,s,lam))/4 for s in signs] for r in signs]
    u=mv(A,[1,0,0,0])
    v=mv(A,u)
    m2=dot(u,u)
    m3=dot(u,v)
    B=[r[:2] for r in A[:2]]
    C=[[int(i==j)-B[i][j] for j in range(2)] for i in range(2)]
    lo=invcost(B,v[:2])
    hi=m2-invcost(C,[x-y for x,y in zip(u[:2],v[:2])])
    assert lo<=m3<=hi and hi-lo<=dot(u[2:],u[2:])
    count+=1
# Constant Fourier coefficient for the cube of (cos 2t + cos 4t)/4.
c=Q(sum(sum(ks)==0 for ks in product((-4,-2,2,4),repeat=3)),8**3)
dm=[dot((-1,3,-3,1),[Q(i,3)**j for i in range(4)]) for j in range(4)]
assert dm[:3]==[0]*3 and dm[3]*c==Q(1,384)
print(count,"compressed intervals verified. Cubic slope",dm[3]*c)
