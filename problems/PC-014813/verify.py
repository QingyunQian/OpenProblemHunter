"""Rational checks of the three-copy continuation and stability coefficients."""
from fractions import Fraction as F
def check(ok):
    if not ok:
        raise ArithmeticError("failed identity")
def coefficients(a):
    return [1,-a,a*a,-a**3]
base,one,cut,edge=([1,0,0,0],[1,0,0,-F(1,2)],
                   [1,-F(1,6),-F(1,6),F(1,4)],coefficients(F(1,2)))
for k in range(7):
    a=F(k,12)
    mul=[(1-2*a)*(1-a)**2, a*(1-2*a)*(F(2,3)-a),
         2*a*(1-2*a),4*a*(1+a)/3]
    check([sum(m*w[i] for m,w in zip(mul,[base,one,cut,edge]))
           for i in range(4)]==coefficients(a))
    check(mul[1]-mul[3]/16==a*(1-3*a)*(7-8*a)/12)
print("continuation and absorption exact at 7 nodes (degrees <= 3)")
for d in range(3,200):
    a=F(1,d)
    c=(1-2*a)*(F(2,3)-a)-(1+a)/12
    check(c>=0 and (c>0)==(d>3))
    if d==3:
        c+=(1+a)/12
    check(c>=F(5,48))
    check(2*(1-2*a)/3>=F(5,48))
print("trace and cut coefficients checked at d=3,...,199")
print("dimension-free stability factor denominator",F(5,48))
