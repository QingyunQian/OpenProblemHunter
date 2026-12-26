# SPDX-License-Identifier: Apache-2.0
"""Check the strict witness and the common rotated contour."""
import sympy as s
import mpmath as m
i = s.I
A, B = s.Rational(1, 6), s.Rational(1, 2)
X, Y = 2+A*A-B*B, 2*s.sqrt((1+A*A)*(1-B*B))
c = A-i*B
u = s.expand(-X/c)
P, Q = s.expand((X-c**2)/(2*c)), s.expand(Y/(2*c))
assert X**2-Y**2 == (A*A+B*B)**2
def zero(v):
    assert s.simplify(v) == 0
zero(P**2-Q**2+1)
assert s.im(P) > 0
t, N = s.symbols("t N", real=True)
S = N**3/6 + P*N**2/2 - X*N/2 + (Y*Q-X*P)/2
for n in (c, u):
    zero(s.diff(S,N).subs(N,n))
    x = s.expand(X+n**2*(t**2-1)+2*n*P*(t-1))
    y = s.expand(Y+2*n*Q*(t-1))
    zero(x.subs(t,0))
    assert (s.simplify(y.subs(t,0)) == 0) == (n == c)
    dx, dy = s.diff(x,t), s.diff(y,t)
    zero((dx**2-dy**2)/(4*n*n) + 1 - x)
    for w in (x+y,x-y):
        if n == c:
            w = s.cancel(w/t)
        assert s.gcd(s.re(w.expand()),s.im(w.expand())) == 1
    # Evaluate the mixed action directly, including the initial surface term.
    Sdirect = s.integrate(((dy**2-dx**2)/(4*n)+n*(1-x))/2,(t,0,1))
    Sdirect -= (dx*x-dy*y).subs(t,0)/(4*n)
    zero(Sdirect - S.subs(N,n))
delta = s.expand(S.subs(N,c)-S.subs(N,u))
assert s.im(delta)==s.Rational(1227,2000)
print("critical lapses",c,u,"action gap",delta)
m.mp.dps=44
d = m.mpf(37)/60+1j*m.mpf(27)/20
D = d*m.exp(-1j*m.pi/3)
h = m.mpf("0.2")
def ray(sign):
    z = sign*m.exp(-1j*sign*m.mpf("0.25"))
    def f(t):
        x = z*t
        return z*m.exp(-1j*(x**3/6-D**2*x/2)/h)
    return m.quad(f,[0,1,2,3,5,9,m.inf])
airy = 2*m.pi*(2*h)**(m.mpf(1)/3)*m.airyai(-D**2/(2*h)**(m.mpf(2)/3))
assert abs((ray(1)-ray(-1))/airy-1)<m.mpf("1e-30")
print("rotated contour agrees with Airy function",m.nstr(airy,15))
