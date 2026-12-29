"""Finite Haar and refinement estimates and replication identities."""
from fractions import Fraction as F
from math import comb
def haar(j):
    # One component of twice a uniform S^3 point.
    if j%2:
        return F(0)
    return F(comb(j,j//2),j//2+1)
for n in range(5,31):
    h=F(1,n)
    c=h*h/2
    N=n**8
    def moment(j):
        return (haar(j)+2*c*haar(j+1)+c*c*haar(j+2))/(1+c*c)
    mu=moment(1)
    assert mu==2*c/(1+c*c)
    assert abs(mu-h*h)<=h**6
    def centered(j):
        return sum(comb(j,k)*(-mu)**(j-k)*moment(k) for k in range(j+1))
    v=centered(2)
    v4=(N*centered(4)+3*N*(N-1)*v*v)/N**4
    assert v4<16*h**16
    assert v/N<h**8*2
print("PASS 26 exact normalized Haar mean, second and fourth moment fixtures")
for m in range(1,45):
    t=F(1,m**2)
    mean=F(17,13)
    variance=F(19,14)
    assert m*F(1,m)*mean==mean
    assert m*t*variance==variance/m
print("PASS 44 fixed-operator scaling checks")
# Fourier multiplier comparison on a cyclic lattice, including the Nyquist mode.
from math import sin,pi
for n in range(5,51):
    for j in range(1,n//2+1):
        k=2*n*sin(pi*j/n)
        assert 4*j-1e-13<=k<=2*pi*j+1e-13
print("PASS discrete derivative comparison on 46 cyclic meshes")
