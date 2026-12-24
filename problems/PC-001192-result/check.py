def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as R
from math import pi,exp,cosh,isclose
# C on polynomials in p. Verify the conjugation rule by applying two successive shifted operations.
def op(w,b,d,F):
    out={}
    for k,x in w.items():
        for j,a in ((k+1,b),(k-1,-1j*F*k),(k, d)):
            if a:out[j]=out.get(j,0)+a*x
    return out
def plus(*args):
    keys=set().union(*(x.keys() for x in args))
    return {k:sum(x.get(k,0) for x in args) for k in keys if sum(x.get(k,0) for x in args)}
def mul(w,z):return {k:z*x for k,x in w.items()}
def square(w,b,d,F):return op(op(w,b,d,F),b,d,F)
for F in (1,3,8):
    for k in range(8):
        w={k:1}
        for b,d in ((1,1),(-2,3),(0,0),(5,0)):
            lhs=plus(square(w,1,b,0),mul(square(w,0,d,F),-1))
            rhs=plus(square(w,1,0,0),mul(square(w,0,0,F),-1),mul(op(w,1,0,0),2*b),mul(op(w,0,0,F),-2*d),mul(w,b*b-d*d))
            check(lhs==rhs)
    for m,q,z in ((3,4,12),(4,0,3),(3,8,1)):
        K=lambda q:R(m*m+q*q,2*F)
        check(R(F,m)*(K(z)-K(q))==R(z*z-q*q,2*m))
        u=pi/F
        check(isclose((exp(u)+exp(-u))/2,cosh(u)) and cosh(u)>1)
print("96 shifted longitudinal operator checks, 9 recoil and thermal-moment checks")
