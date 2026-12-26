"""Rational upper bounds, no floating point operations."""
from fractions import Fraction as F
def verify(b):
    if not b: raise ArithmeticError
# For 0<p<=q<=1/2, log(p/q) = -2 atanh((q-p)/(q+p)).
# Use six negative terms and a geometric majorant on the other log.
def upper(p,q):
    if not p:return q/(1-q)
    u=(q-p)/(q+p)
    v=(q-p)/(2-p-q)
    return 2*sum(((1-p)*v**j-p*u**j)/j for j in range(1,12,2))+2*(1-p)*v**13/(13*(1-v*v))
for i in range(2000):
    a=F(i,4000); x=a*F(157,100)
    p=(x-x**3/6)**2
    q=F(i+1,4000)
    verify(0<=p<q<=F(1,2))
    verify(upper(p,q)<F(47,1000))
print("2000 rational intervals: binary divergence < 47/1000 nats")
# log(18000)<10 and log(32000)<11 by positive exponential sums.
from math import factorial
for v,k in [(18000,10),(32000,11),(9,3)]:
    verify(sum(F(k**j,factorial(j)) for j in range(40))>v)
verify(F(2,3)*F(47,1000)+F(1,1999)+F(22,4000)<F(38,1000))
# log(2)>0.69 from its atanh series
verify(2*(F(1,3)+F(1,81))>F(69,100))
verify(F(38,1000)<F(57,1000)*F(69,100))
print("perturbed strength < 38/1000 nats < 57/1000 bits")
