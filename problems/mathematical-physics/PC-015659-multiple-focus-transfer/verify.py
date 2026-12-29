"""Transfer and high-energy branch checks. SPDX-License-Identifier: Apache-2.0"""
import mpmath as mp
import sympy as sp

mp.mp.dps=60
def transfer(n,r,h):
    z=(1+abs(n)+1j*r)/2
    return (-1j)**abs(n)*mp.exp(1j*r*mp.log(2*h))*mp.gamma(z)/mp.gamma(mp.conj(z))

for h in (mp.mpf(1)/20,mp.mpf(1)/127):
    for n in (-9,-1,0,1,10):
        for r in (-32,0,1,95):
            c=transfer(n,r,h)
            assert abs(abs(c)-1) < mp.mpf('1e-55')
            assert abs(c*transfer(n,-r,h)-(-1)**n) < mp.mpf('1e-55')
print("Fourier factors: unit modulus and Fourier-square parity verified.")
a,b,c,d,e,f = sp.symbols("a b c d e f")
for factors in ((a*b,c*d),(a*b,c*d,e*f)):
    mat=sp.eye(len(factors))
    for i,t in enumerate(factors):
        mat[(i+1)%len(factors),i]=-t
    assert sp.simplify(mat.det()-(1-sp.prod(factors)))==0
print("Two- and three-pinch cyclic determinants verified.")
k,x=sp.symbols("k x",positive=True)
t=k**12+k**8*x
Q=1+(t-1)*(1-t/k**12)**3
assert sp.simplify(Q-(1-x**3*(1+x/k**4-k**(-12))))==0
print("Escaping high-energy polynomial identity verified.")
q1,q2,p1,p2=sp.symbols("q1 q2 p1 p2")
a0=sp.sqrt(2)
u=[(p+a0*q)/sp.sqrt(2*a0) for p,q in ((p1,q1),(p2,q2))]
v=[(p-a0*q)/sp.sqrt(2*a0) for p,q in ((p1,q1),(p2,q2))]
assert sp.simplify(a0*sum(U*V for U,V in zip(u,v)) -
                   ((p1**2+p2**2)/2-q1**2-q2**2))==0
assert sp.simplify(u[0]*v[1]-u[1]*v[0]-(q1*p2-q2*p1))==0
print("Spherical polar quadratic parts are the focus pair.")
