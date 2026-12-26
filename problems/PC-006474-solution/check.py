# SPDX-License-Identifier: Apache-2.0
"""Exact polynomial end expansion and independent checks on the outgoing packet."""
import sympy as s

x,z,r=s.symbols("xi z r")
I=s.I
g=1+I/2 # exp(-g xi^2/2)
N=6
q=s.sqrt(1-z**2).series(z,0,N+1).removeO()
C=12*s.pi**2

def dx(P):
    return s.expand(s.diff(P,x)-g*x*P)

def solve(j):
    lam=s.Rational(2*j+1,2)
    def D(P):
        return s.expand((-I*lam-s.Rational(3,4))*P-z*s.diff(P,z)+x*dx(P)/2)
    def residual(P):
        # Coefficients after taking two scale derivatives at FIXED chi
        term=r*z**3*(D(D(P))-D(P))-2*I*q*D(P)-I*(2*q-z*s.diff(q,z))*P
        return s.expand(term-dx(dx(P))+(s.Rational(5,4)+4*z**2)*x**2*P)
    P=s.Integer(1) if j==0 else x*x-s.Rational(1,2)
    assert residual(P).coeff(z,0)==0
    for k in range(1,N+1):
        rhs=-residual(P).coeff(z,k)
        U=s.Integer(0)
        if rhs!=0:
            for t in range(s.degree(rhs,x),-1,-1):
                a=(rhs.coeff(x,t)+(t+2)*(t+1)*U.coeff(x,t+2))/(2*(t-j+I*k))
                U+=s.expand(a)*x**t
        P+=z**k*U
    R=residual(P)
    assert all(R.coeff(z,k)==0 for k in range(N+1))
    print("channel", j, "residual zero through", N, "degree",s.degree(P,x))
    return P

P,Q=solve(0),solve(2)
def K(f):
    return -s.re(dx(dx(f)).subs(x,0)/f.subs(x,0))
assert K((P+Q).subs(z,0))==-3
# Norm, current direction, and curvature from direct finite-order jets.
a,t,c=s.symbols("a t chi",real=True,positive=True)
R=(P+Q*s.exp(-2*I*t)).subs({z:1/a,r:1/C,x:s.sqrt(a)*c})
R=a**(-s.Rational(3,4))*s.exp(-g*a*c*c/2-I*t/2)*R
S=C*(a*a-1)**s.Rational(3,2)/3
R0=R.subs(c,0)
Kjet=-s.diff(R,c,2).subs(c,0)/R0/a
Jjet=-(s.diff(R0,a)+s.diff(R0,t)/a)/R0/s.diff(S,a)+I
for b in [1,2,3]:
    p={a:s.exp(b*s.pi), t:b*s.pi}
    y=s.re(Kjet.evalf(16,subs=p))
    w=s.im(Jjet.evalf(16,subs=p))
    print("jet at log a / pi =", b, "K/a, outward phase rate / Omega",round(float(y),10),round(float(w),10))
    assert -3.1<y<-2.9 and w>0.99
