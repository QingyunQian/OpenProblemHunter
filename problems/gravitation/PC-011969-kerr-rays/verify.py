"""Exact algebra checks and a finite model of separating complex rays."""
import sympy as s
M, r, a, m, spin, w, z, t, q = s.symbols("M r a m spin w z t q")
D = r*r-2*M*r+a*a
def potential(W):
    K = (r*r+a*a)*W-a*m
    return ((K*K-2*s.I*spin*(r-M)*K)/D + 4*s.I*spin*W*r
            -a*a*W**2*(1-t*t)+2*a*m*W-2*a*W*spin*t)
P = ((r*r+a*a)**2/D-a*a*(1-t*t))
Q = -4*M*r*a*m/D+2*s.I*spin*(2*r-(r-M)*(r*r+a*a)/D)-2*spin*a*t
assert s.cancel(potential(w)-potential(z)-(w-z)*(P*(w+z)+Q)) == 0
print("PASS divided-difference weight")
# First-order radial expansion R''+(2s+2)R'/r+
# [w^2 + (4Mw^2+2isw)/r]R = O(r^-2)(R,R')
p = -1-2*spin+2*s.I*M*w
assert s.expand(2*s.I*w*p+(2*spin+2)*s.I*w+4*M*w*w+2*s.I*spin*w) == 0
print("PASS outgoing indicial power")
n = 0
for A in range(-20,21):
    for gamma in range(1,21):
        # cos(angle)=4/5, sin(angle)=3/5
        rates = [(4*gamma+j*3*A) for j in (-1,1)]
        assert max(map(abs,rates)) == 4*gamma+3*abs(A)
        assert max(rates)**2 >= 9*(A*A+gamma*gamma)
        n += 1
print("PASS",n,"two-ray growth cases")
# Correction example for exp(k r) using nodes r=L+log j.
# Coefficients kill k=1,...,N-1 and normalize k=N.
for N in range(1,9):
    V = s.Matrix([[j**k for j in range(1,N+1)] for k in range(1,N+1)])
    target = s.eye(N)[:,N-1]
    c = V.inv()*target
    assert V*c == target
    # At growth exponent N-1/2 each coefficient weighted by exp(-L/2)
    # times j^(N-1/2) tends to zero.
print("PASS 8 exact finite interpolation systems")

# Finite checks of domination by a common atomic measure.
from fractions import Fraction as F
for i in range(1,12):
    nu=[F((-1)**(k+i),1+i*k) for k in range(1,8)]
    b=F(1,2**i)/(1+sum(abs(a)*2**(i*k) for k,a in enumerate(nu)))
    x=[F(k-2,k+1) for k in range(7)]
    assert sum(a*y for a,y in zip(nu,x))**2*b<=sum(map(abs,nu))*sum(abs(a)*y*y*b for a,y in zip(nu,x))
print('atomic domination controls passed')
