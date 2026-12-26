# SPDX-License-Identifier: Apache-2.0
"""Check contact mixing and the lowest two signed projections."""
import mpmath as m
m.mp.dps=40
# Multiplication by sqrt(1-z) in a chiral radial block
def F(h,z):
    return m.sqrt(1-z)*m.hyp2f1(.5,h,h+.5,z)
def second(a,h,j):
    def integrand(x):
        z=(a*m.exp(1j*x))**2
        return m.cos(2*x)*m.re(m.exp(1j*(h-j)*x)*F(h,z)*F(j,z.conjugate()))
    return m.quad(integrand,[0,m.pi])/m.pi
for a in (m.mpf('.02'),m.mpf('.005')):
    # Diagnostic dimensions, not fitted finite-coupling spectral data.
    d0=m.mpf('8.01')
    d2=m.mpf('10')
    s=second(a,d0/2,d0/2)
    t=second(a,(d2+2)/2,(d2-2)/2)
    print("r",a,"scalar/r^2",m.nstr(s/a**2,12),"tensor",m.nstr(t,12))
    assert abs(s/a**2+1/(2*(d0+1)))<a**3 and abs(t-m.mpf('.5'))<a**3
    u=s*a**d0
    v=t*a**d2
    gap=(u+v)**2-abs(u*m.exp(-1j*m.pi*d0)+v*m.exp(-1j*m.pi*d2))**2
    assert gap<0
    print("signed squared gap / |uv|",m.nstr(gap/abs(u*v),12))
# Symmetric two-particle wavefunctions, ordered tensor basis
for D in (3,4,5):
    b=[m.sqrt(m.rf(D,j)/m.factorial(j)) for j in range(3)]
    contact=m.matrix([b[j]*b[2-j] for j in range(3)])
    descendant=m.matrix([m.sqrt(2*D*(D+1)),2*D,m.sqrt(2*D*(D+1))])
    assert m.norm(descendant-2*contact)<m.mpf('1e-37')
    print("Delta",D,"rank-one contact vector parallel to scalar descendant")
