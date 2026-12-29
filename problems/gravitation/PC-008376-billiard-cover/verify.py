"""Rational checks of the pair estimate, Lorentz form and Kasner reflection."""
from fractions import Fraction as Q
from itertools import product

def reflect(x,k):
    return tuple(-v if i==k else v+2*x[k] for i,v in enumerate(x))

def lorentz(x):
    return sum(x)**2 - sum(v*v for v in x)

count=0
for x in product(range(-3,4),repeat=3):
    for k in range(3):
        y=reflect(x,k)
        assert lorentz(y)==lorentz(x) and reflect(y,k)==x
        count+=1
print("reflection tests",count)
for n in range(1,51):
    u=Q(n,7)
    p=tuple(v/(1+u+u*u) for v in (-u,1+u,u*(1+u)))
    assert sum(p)==1 and lorentz(p)==0
    r=reflect(p,0)
    q=tuple(v/sum(r) for v in r)
    assert q[0]>0 and sum(q)==1 and lorentz(q)==0
    for i in (1,2):
        assert (1-q[i])*(1+2*p[0])==1-p[i]
print("projective Kasner tests",50)
# Use y=sqrt(3)*Y, so the correction Y Z/(2 sqrt(3) S) becomes y Z/(6 S).
for n in range(2,42):
    x=Q(-3,4)
    y=Q(1,n)
    z=Q(1,2)
    S=Q(n+4)
    c=1-x*x-y*y/3
    d=z*z-c
    # Use n1 symbolically in the evolution, with d fixed by the constraint.
    n1=Q(1,n**2)
    alpha=-x*x-y*y/3-x
    yp=c*y-3*(S-n1)*z
    zp=alpha*z+S*y
    Sp=alpha*S+y*z
    direct=alpha+(yp*z+y*zp)/(6*S)-y*z*Sp/(6*S*S)
    rhs=-((1+x)**2+d)/2+n1*z*z/(2*S)+c*y*z/(6*S)-y*y*z*z/(6*S*S)
    assert direct==rhs
print("pair derivative polynomial identities",40)
