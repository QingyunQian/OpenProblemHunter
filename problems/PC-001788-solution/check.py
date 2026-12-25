# SPDX-License-Identifier: Apache-2.0
"""Polynomial certificate for the exact pole sum and expanded stress."""
import sympy as s
w,k,c,m,a,b,d,e = s.symbols('w k c m a b d e', positive=True)
K = s.Matrix([[w**2-c**2*k**2, -(b*w+s.I*a)*k],
              [-(b*w-s.I*a)*k, w**2-k**2-m**2]])
P = s.expand(K.det())
adj = K.adjugate()
J = ((d+1)*w**2*adj[0,0]+((d+1)*w**2-m**2)*adj[1,1]
     +(s.I*a-(d+1)*b*w)*k*adj[0,1])
rem = s.expand(J-(d*w*s.diff(P,w)-k*s.diff(P,k))/2-2*P)
assert s.expand(rem+s.I*d*a*b*w*k**2) == 0
u,v = s.symbols("u v", positive=True)
poly = (w**2-u**2)*(w**2-v**2)
assert s.factor(sum(t/s.diff(poly,w).subs(w,t) for t in (u,v))) == 0
print("off-shell identity and cross-term cancellation verified")
# Independently assemble the stress coefficients in Eq. (87), Table 1.
q = 1-c**2
den = m**2+q*k**2
rows = [
    (6,-1,b**2*q*(d+1)),
    (4,-1,a**2*(d-1)+b**2*m**2*(3+d*(2-c**2))),
    (2,-1,a**2*m**2*(d+2)+b**2*m**4*(d+2)),
    (5,0,-b**2*c*q*(d+1)),
    (3,0,-a**2*q*(d-1)/c-b**2*c*m**2*(d+3)),
    (1,0,-a**2*m**2*(d+1)/c),
    (6,-3,-a**2*c**2*(d-1)),
    (4,-3,-a**2*c**2*m**2*d)]
mix = sum(k**i*e**j*h for i,j,h in rows)/(4*den**2)
dS = (b**2*k**2-a**2*k/(c*e))/(2*(c*k+e))
def stress(S):
    return (d*S+k*s.diff(S,k)+(k*k/e)*s.diff(S,e))/2

def verify(expr):
    # Work in the quotient ring with the massive dispersion imposed.
    num = s.cancel(expr).as_numer_denom()[0]
    residual = s.rem(num,e**2-k**2-m**2,e)
    print("remainder:",s.factor(residual))
    assert s.expand(residual)==0

verify(stress(c*k+e)-((d+1)*c*k+k**2/e+d*e)/2)
verify(stress(dS)-mix)
print("free and mixed rows agree with the radial derivative")
