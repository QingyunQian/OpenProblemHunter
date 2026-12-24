# SPDX-License-Identifier: Apache-2.0
from math import exp, sqrt, log, ceil

def C(x):
    if x >= 2:
        return 5/(6*x)
    return 1-5*x*x/12+5*x**3/32-x**5/192

def signal(u, v, w, t, q=.5):
    a, b, eps = 1-C(u), C(v)-C(v+u), 4*w
    B = a+max(a,b)+eps
    return (1-q)*(b*q*exp(-a*t)*(1-exp(-t)) - eps*t
                  - (2/3)*a*t*sqrt(2*B*t)-b*B*t*t/2)

from fractions import Fraction as F
from math import factorial, isqrt

# Rational certificate. Odd Taylor truncations bound exp(-x) below.
def lower(x):
    return sum((-x)**j/F(factorial(j)) for j in range(10))
def upper_sqrt(x):
    k = 10**12
    t = F(1+isqrt(int(x*k*k)),k)
    assert t*t >= x
    return t

u, v, w, t, q = F(1,5), F(21,10), F(1,10000), F(4,5), F(1,2)
assert min(u,v)>2*w and v-2*w>2
a,b,e = 1-C(u), C(v)-C(v+u),4*w
B = a+max(a,b)+e
one_minus_exp = 1-(lower(t)+t**10/factorial(10))
assert min(lower(a*t),one_minus_exp)>0
lo = (1-q)*(b*q*lower(a*t)*one_minus_exp-e*t
            -F(2,3)*a*t*upper_sqrt(2*B*t)-b*B*t*t/2)
assert lo > F(3,1000)
print("a, b, B:",*(f"{float(x):.9f}" for x in (a,b,B)))
print("certified > 0.003, rounded enclosure endpoint: %.9f" % float(lo))
for V in [1.,2.1,2.5,3.,4.]:
    print("v=%.1f, bound=%.9f" % (V,signal(.2,V,.0001,.8)))
for M, R in [(1e-15,5e-7),(1e-14,1e-6)]:
    k = 6*6.67430e-11*M*M/(5*R*1.054571817e-34)
    print("M=%.2e R=%.2e kappa=%.6g time=%.6g" % (M,R,k,.8/k))
print("sufficient trials for each of two preparations",ceil(16*log(100)/.003**2))
