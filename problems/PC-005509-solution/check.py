# SPDX-License-Identifier: Apache-2.0
"""Symbolic check of cancellation on nonuniform finite domains."""
import sympy as s
e,c,H,k,p,A=s.symbols('e c H k p A')
x=s.symbols('x')
def mean(F,J,a,b):
    integrate=lambda f:s.integrate(s.expand(f),(x,a,b))
    return integrate(F*J)/integrate(J)
def linear(f):
    return s.simplify(s.diff(f,e).subs(e,0))
# Active time-displacement convention, compensating clock with same sign.
S=c+e*(x**2+x)
T=1+x
clock=x/3
J=1+e*(2*x-1)
J2=J+e*(3*H*T+2*x)
for a,b in ((0,1),(1,2),(-2,1)):
    avg=mean(S-e*k*clock,J,a,b)
    transformed=mean(S+e*k*T-e*k*(clock+T),J2,a,b)
    shifted=mean(S+e*k*T-e*k*clock,J2,a,b)
    assert linear(transformed-avg)==0
    assert s.simplify(linear(shifted-avg)-k*(1+s.Rational(a+b,2)))==0
    print(a,b,"gauge change",linear(transformed-avg),"physical shift",linear(shifted-avg))
# A finite nonconstant volume ratio changes the first-order average.
delta=mean(c+e*x,1+x,0,1)-mean(c+e*x,1,0,1)
assert linear(delta)==s.Rational(1,18)
print("finite reweighting",linear(delta))
# Exact nonconstant scalar requires equal volume ratios in a two-cell test.
u,v,m,n,r,t=s.symbols('u v m n r t')
diff=(r*m*u+t*n*v)*(m+n)-(m*u+n*v)*(r*m+t*n)
assert s.simplify(diff-m*n*(u-v)*(r-t))==0
print("two-cell numerator",s.factor(diff))
