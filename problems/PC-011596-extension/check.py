"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for R in [F(1,4),F(399,400)]:
 qa=(8+R)/2;qb=1/(2*R);Q=qa+R*R*qb
 a=qa/Q;b=-R*qb/Q
 check(a-R*b==1 and a*a/qa+b*b/qb==1/Q and Q==4+R)

# Additional tests
# Check the exact Cameron-Martin bridge against the signal equation.
for R in [.25,399/400]:
 C=1-R;qa=(8+R)/2;qb=1/(2*R);Q=qa+R*R*qb
 def bridge(t):
  u=min(t,1)
  a=qa/Q*(3*u**2-2*u**3)-4*qa*u*(1-u)**2
  ad=qa/Q*6*u*(1-u)-4*qa*(1-u)*(1-3*u)
  f=(1-R*exp(-C*t))/C
  g=(t+R*expm1(-C*t)/C)/C
  return g+a/(4*qa),(f+ad/(4*qa)-a)/R,a,g
 for t in [0,.25,.5,1.,2.,75.,4000.]:
  p,z,a,g=bridge(t)
  check(abs(p-a/(4*qa)-g)<1e-9)
  if not t:check(abs(z)<1e-10)
  if t not in [0,1]:
   slope=(bridge(t+.0001)[0]-bridge(t-.0001)[0])/.0002
   check(abs(slope-R*z-a)<.00002)
print("PC-11596 passed")
