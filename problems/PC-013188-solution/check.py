"""Symbolic checks of focus rates, labels, and the projective local model.
The spectral and global topological assertions are proved in proof.md.
"""
import itertools
from fractions import Fraction as F
import sympy as sp

a,b,d,r,s,t=sp.symbols("a b d r s t",positive=True)
# Real coordinates (Re u, Im u, Re v, Im v), i_X omega=-dH.
E=sp.Matrix([[0,1],[-1,0]])
omega=sp.diag(2*a*E,2*b*E)
J=omega.inv()*sp.diag(-2*a,-2*a,2*b,2*b)
H=omega.inv()*sp.Matrix([[0,0,2*d,0],[0,0,0,-2*d],[2*d,0,0,0],[0,-2*d,0,0]])
assert J*H==H*J and J**2==-sp.eye(4) and H**2==(d*d/(a*b))*sp.eye(4)
assert sp.simplify((t*sp.eye(4)-s*J-r*H).det()-
                   ((t**2+s**2-r**2*d*d/(a*b))**2+4*s*s*r*r*d*d/(a*b)))==0
print("focus quadratic pair and joint characteristic polynomial verified")
# Meridional height critical equation
y,c=sp.symbols("y c")
assert sp.expand(y*(1+c*y)-c*(1-y*y))==2*c*y*y+y-c
# Fiber-coordinate moment maps are strictly increasing.
p,q,z=sp.symbols("p q z",positive=True)
assert sp.simplify(sp.diff(z*q/(p+z*q),z)-p*q/(p+z*q)**2)==0
print("height equation and radial moment derivative verified")

def rate_sq(groups,x,delta):
    Q=1+x*x
    A=F(groups[x],Q)
    B=1+sum(F(w*Q,(x-j)**2) for j,w in groups.items() if x!=j)
    return (1+delta*F(2*x,Q))**2/(Q**2*A*B)

def canonical(s):
    s=tuple(s)
    return min(s[j:]+s[:j] for j in range(len(s)))

tri={-1:1,0:1,1:1}
rates=[rate_sq(tri,x,F(1,10)) for x in sorted(tri)]
assert rates==[F(81,700),F(1,3),F(121,700)]
assert canonical(rates)!=canonical(rates[::-1])
print("triple squared rates",*(str(s) for s in rates))
for m in [1,2,3,4,6]:
    groups={s*x:j for j in range(1,m+1) for x in (2*j-1,2*j) for s in [-1,1]}
    words=[]
    for j in range(1,m+1):
        xs=sorted(x for x in groups if groups[x]==j)
        for denominator in itertools.count(10):
            labels=[rate_sq(groups,x,F(1,denominator)) for x in xs]
            if len(set(labels))==4:break
        flipped=[rate_sq(groups,x,F(-1,denominator)) for x in xs]
        assert flipped==labels[::-1]
        words.append((canonical(labels),canonical(flipped)))
    assert len(set(itertools.product(*words)))==2**m
    print(m,"bands,",2**m,"different ordered signatures")
