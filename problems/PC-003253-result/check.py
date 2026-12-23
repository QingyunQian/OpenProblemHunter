def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for k in range(101,500):
    x=F(1,k)
    s2=x*(1-x)
    U=lambda z:s2*z*z/2-z**3/3+z**4/4
    check(s2*x-x*x+x**3==0)
    check(U(x)==x**3/6-x**4/4)
    check(U(1-x)<0<U(x))
    check(s2-2*x+3*x*x<0)
check((F(5,2)-1)/6==F(1,4))
print("399 exact fold saddles, energy order and crossover checked")
