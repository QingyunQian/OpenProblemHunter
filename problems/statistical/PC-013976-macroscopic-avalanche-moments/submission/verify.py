"""Check the exponents and cutoff of the size-biased one-avalanche law."""
from fractions import Fraction as F
import sympy as s
a,e,p=s.symbols('a e p', real=True)
# Var total >= c n^{2(a-e)}, after t ~ n^{a+e}, by conditional remixing.
assert s.expand(2*(a-e)-(a+e))==a-3*e
# E Z^2 on window [n^{a-4e}, n^{a+e}] forces a lower probability there.
assert s.expand(a-3*e-2*(a+e))==-a-5*e
assert s.expand(p*(a-4*e)-a-5*e)==s.expand((p-1)*a-(4*p+5)*e)
for k in range(5,81):
 # Window of radius k-1 survives unchanged outside, no escape if none of k-step targets are hit.
 for n in (2*k+1,2*k+2,3*k+1):
  i=(n+1)//2
  assert 1<=i-k<i+k<=n and (i+k-1)-(i-k+1)+1==2*k-1
print('Moment exponents and interval indexing checked.')
