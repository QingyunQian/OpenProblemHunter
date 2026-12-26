# SPDX-License-Identifier: Apache-2.0
"""Conformal stress and anomaly, arbitrary first through third metric jets."""
from itertools import product
import sympy as s

# Pointwise polynomial data. Time is component 0.
D = range(4)
sign = [-1,1,1,1]
eta = s.diag(*sign)
x = s.symbols('t x y z')
zero = dict.fromkeys(x,0)
def grad(f):
    return s.Matrix([f.diff(t) for t in x])
def jet(f):
    return f.subs(zero)
def dot(u,v):
    return (u.T*eta*v)[0]
def box(H):
    return s.trace(H*eta)


def check(seed):
    # Arbitrary symmetric derivatives from a polynomial.
    w = sum(((3+i+seed*j+7*k+i*j+seed*i*k)%11-5)*a*b*c
            for i,a in enumerate((*x,1)) for j,b in enumerate((*x,1))
            for k,c in enumerate((*x,1)))
    w = w-jet(w)
    d = jet(grad(w))
    h = jet(s.hessian(w,x))
    def ricci(p,h):
        return -2*h-box(h)*eta+2*p*p.T-2*dot(p,p)*eta
    R = ricci(d,h)
    # Remove the conformal factor exp(-2w) from A and the factor -1/(2880 pi^2).
    def algebraic(r):
        return r*eta*r-2*box(r)*r/3-eta*box(r*eta*r)/2+eta*box(r)**2/4
    A = algebraic(R)
    assert box(A)==box(R)**2/3-box(R*eta*R)
    # For g=exp(2w)eta, div_g(exp(-2w)A) is proportional to div A - dw tr A.
    for b in D:
        div = s.S.Zero
        for a in D:
            u = s.Symbol('u')
            T = jet(s.hessian(w.diff(x[a]),x))
            r = ricci(d+u*h[:,a],h+u*T)
            div += sign[a]*s.expand(algebraic(r)[a,b]).coeff(u,1)
        assert div==d[b]*box(A)
    # State difference from the rank-one flat solution f.
    f = seed+2+3*x[0]+x[1]*x[2]+2*x[2]**2+2*x[0]**2+x[3]-x[2]
    p,H,z = jet(grad(f)),jet(s.hessian(f,x)),jet(f)
    assert box(H)==0
    def tensor(z,p,H,G):
        W = 2*(p*p.T+z*H)
        return p*p.T-eta*dot(p,p)/2+(z*z*G+eta*box(W)-W)/6
    # Hessian of exp(-w)f using the g connection where w=0.
    y = p-z*d
    cov = H-z*h+z*d*d.T-d*p.T-p*d.T-d*y.T-y*d.T+eta*dot(d,y)
    assert box(cov)==box(R)*z/6
    assert tensor(z,y,cov,R-eta*box(R)/2)==tensor(z,p,H,s.zeros(4))
    assert box(tensor(z,p,H,s.zeros(4)))==0


if __name__=="__main__":
    for j in [1,3,8,15]:
        check(j)
    print("Four polynomial metric tests: anomaly divergence, trace, field and improved stress pass")
