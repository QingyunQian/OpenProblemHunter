# SPDX-License-Identifier: Apache-2.0
"""Exact finite checks of the five-point counterexample."""
from itertools import permutations, combinations
from fractions import Fraction
import sympy as s

# representatives modulo rotation and reversal
rings=[(0,)+w for w in permutations(range(1,5)) if w[0]<w[-1]]
assert len(rings)==12

def star(r):
    return tuple(r[(2*i)%5] for i in range(5))
def pt(r,x):
    v=1
    for i in range(5):
        v*=x[r[(i+1)%5]]-x[r[i]]
    return Fraction(1,v)

# Directed cycle of matrix units. ad(A) E_ij = A E_ij - E_ij A.
def adj(a,b):
    f=s.zeros(25)
    for j in range(5):
        f[5*a+j,5*b+j]+=1
        f[5*j+b,5*j+a]-=1
    return f

def row(r):
    f={r[i]:adj(i,(i+1)%5) for i in range(5)}
    out=[]
    for v in rings:
        z=s.eye(25)
        for j in v: z=z*f[j]
        out.append(z.trace())
    return out
assert s.Matrix([row(r) for r in rings])==5*s.eye(12)
print('PASS twelve independent SU(5) adjoint tensors')

x=(0,1,3,7,12)
for r in rings:
    for i in range(5):
        p=r[i:]+r[:i]
        assert pt(star(p),x)==pt(star(r),x)
        assert pt(star(p[::-1]),x)==-pt(star(r),x)
print('PASS cyclic and reflection covariance')
assert s.Matrix([[pt(r,x),pt(star(r),x)] for r in rings]).rank()==2
print('same external data, two different ratios',*[pt(star(r),x)/pt(r,x) for r in rings[:2]])
# Choose lambda_i=(1,x_i), enforce both dotted momentum constraints.
rows=s.Matrix([[1]*5,list(x)])
u=s.Matrix([2,-3,5,0,0])
v=s.Matrix([1,4,3,0,0])
for z in (u,v):
    z[3:5,0]=rows[:,3:5].inv()*(-rows*z)
    assert rows*z==s.zeros(2,1)
mom=[s.Matrix([1,x[j]])*s.Matrix([[u[j],v[j]]]) for j in range(5)]
for r in rings:
    X=[s.zeros(2)]
    for j in r[:-1]:
        X.append(X[-1]+mom[j])
    Gram=s.Matrix(5,5,lambda i,j:(X[i]-X[j]).det())
    assert Gram.det()!=0
    for m in (3,4):
        for cols in combinations(range(5),m):
            assert Gram.extract(cols,cols).rank()==(2 if m==3 else 4)
print('PASS generic one-mass quadruple cuts and nodal triple cuts for all rings')
