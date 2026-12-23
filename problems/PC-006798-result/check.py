def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
A=[1,2]
B=[1,1,1]
check(sum(A)==sum(B)==3)
weights=[[F(a*b,9) for b in B] for a in A]
for i,a in enumerate(A):
 check(sum(weights[i])*3==a)
 for j,b in enumerate(B): check(weights[i][j]*3==F(a*b,3))
for j,b in enumerate(B): check(3*sum(w[j] for w in weights)==b)
check(F(4+2+3,12)==F(3,4))
check(2*(F(2,3)+3*F(1,3))==F(10,3))
import cmath
w=cmath.exp(2j*cmath.pi/3)
def terms(z,swap):
 groups=[[(2*z,1),(-z,2)],[(z,1),(z*w,1),(z*w*w,1)]]
 if swap: groups.reverse()
 return [(c+off,a) for c,group in zip((-15,15),groups) for off,a in group]
def block(z,swap):
 holes=terms(z,swap)
 x=2+3j
 return prod(((x-y)/(x-(15 if y.real>0 else -15)))**a for y,a in holes)*prod(((v-u)/30)**(a*b/3) for u,a in holes for v,b in holes if u.real<0<v.real)
from math import prod
for swap in (False,True):
 check(abs(sum(block(2*cmath.exp(2j*cmath.pi*j/64),swap) for j in range(64))/64-1)<1.e-12)
print("Factor exponents, Gaussian and both one-electron circle averages passed")
