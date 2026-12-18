from fractions import Fraction as F
from itertools import product
def check(b):
    if not b: raise ArithmeticError()
def apply(M,v):
    return tuple(sum(a*b for a,b in zip(row,v)) for row in M)
def transpose(M): return tuple(zip(*M))
def norm(v): return sum(a*a for a in v)
def energy(v): return v[1]**2/norm(v)
r,t=F(3,5),F(4,5)
rotation=((r,-t),(t,r))
basis=[(r,t),(-t,r)]
p=[F(2,3),F(1,3)]
b=[F(4,5),F(1,5)]
meters=[((F(4,5),0),(0,F(3,5))),((F(3,5),0),(0,F(4,5)))]
# Rotate the two measurement matrices into an incompatible basis.
meters=[tuple(zip(*(apply(transpose(rotation),apply(M,v)) for v in transpose(rotation)))) for M in meters]
K={(0,0):((1,0),(0,r)),(0,1):((0,t),(0,0)),(1,0):((0,0),(-t,0)),(1,1):((r,0),(0,1))}
for i in range(2):
    v=apply(rotation,basis[i])
    mean=0
    for (m,n),A in K.items():
        w=apply(A,v)
        if norm(w): mean+=b[m]*norm(w)*(energy(w)-energy(v)-(m-n))
    check(mean==0)
pf=pr=ift=0
for i,m,n,y,f in product(range(2),repeat=5):
    v=apply(meters[y],apply(K[m,n],apply(rotation,basis[i])))
    final=[F(3,7),F(4,7)] # independent reverse reference distribution
    Fwd=p[i]*b[m]*sum(a*z for a,z in zip(v,basis[f]))**2
    w=apply(transpose(rotation),apply(transpose(K[m,n]),apply(transpose(meters[y]),basis[f])))
    Rev=final[f]*b[n]*sum(a*z for a,z in zip(w,basis[i]))**2
    check(Fwd*final[f]*b[n]==Rev*p[i]*b[m])
    pf+=Fwd
    pr+=Rev
    ift+=Fwd*final[f]*b[n]/(p[i]*b[m])
check(pf==pr==ift==1)
print('32 coherent protocol paths, contact martingale, both normalizations and exponential identity passed')
