def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
v=F(141421357,100000000)
check(v*v>2)
p=(2+v)/4
g=1-p
check(2*F(85,100)**2>1)
check(p**4694*2**(1225-153)<1)
check(2**1225*F(3,4)**5000<g**306)
check(F(1)/(3-2*F(49,200))==F(100,251)>F(25,63))
print("Both strict exponential inequalities and the coefficient comparison passed over Q")
