def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
check(4*F(22,7)**2/3<14)
check(14**2*9*50*40**2<39**2*7**6)
check(F(39,80)*F(40,43)**4*F(3,10)**2>F(1,40))
check(F(1,40)*F(2,5)==F(1,100))
eps=F(1,10**8)
check(14*(1+eps)<15)
check(1-16*2*eps>F(9,10))
check(21**2>=15*27 and 15+21+15==51)
check(51**2*2*eps<F(9,10)/10000)
from itertools import product
for x,y,b in product(range(-7,8),repeat=3):
    check(x*y+(x+b)*(y+b)-x*(y+b)-y*(x+b)==b*b)
print("radial estimates, packing comparison, strict gap and birth-death algebra passed")
