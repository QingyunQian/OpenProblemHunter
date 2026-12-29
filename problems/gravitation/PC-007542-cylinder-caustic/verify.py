"""PC-7542 algebra and sign certificate. SPDX-License-Identifier: Apache-2.0"""
from fractions import Fraction as Q
import sympy as s
p, h, u, z, d, m, n = s.symbols("p h u z d m n")
P = 1 - 9*p + 8*p*(p+1) - s.Rational(4,3)*p*(p+1)*(p+2)
p0 = s.Rational(9,7)
assert s.factor(P + s.Rational(4,3)*(p-s.Rational(1,2))*(p-1)*(p-s.Rational(3,2))) == 0
assert P.subs(p,p0) != 0 and s.Rational(7,2)*(1-p0)==-1
print("kernel Mellin polynomial =",s.factor(P),"value at 9/7 =",P.subs(p,p0))
a = d/2 - m**2
b = d*m
assert s.Matrix([a,b]).jacobian([d,m]).det()==d/2+2*m**2
assert s.expand((1-4*u**2)*z**2+(z**2+2*u*z)**2)==z**4+4*u*z**3+z**2
print("Leading area Jacobian and quartic energy verified.")
B = 2*p0-s.Rational(1,2)
assert s.Rational(1,2)-B == -s.Rational(11,7)
assert 2*B-s.Rational(1,2)==s.Rational(51,14)
# Exact rational sign of 2F1(-11/7,51/14;3/2;2/3).
a, b, c = Q(-11,7), Q(51,14), Q(3,2)
term = partial = Q(1)
for k in range(24):
    term *= Q(2,3)*(a+k)*(b+k)/((c+k)*(1+k))
    partial += term
# For n>=24 both numerator factors are positive.
# 2/3*(n+a)*(n+b)/[(n+c)*(n+1)] < 3/4 by positive coefficients.
bound = s.Poly(9*(n+c)*(n+1)-8*(n+a)*(n+b),n)
assert all(t>0 for t in bound.all_coeffs())
assert term>0 and Q(-411,1000)<partial<partial+3*term<Q(-409,1000)
print("Hypergeometric factor certified in (-0.411, -0.409)")
print("Positive remainder bound after term 24 =",float(3*term))
