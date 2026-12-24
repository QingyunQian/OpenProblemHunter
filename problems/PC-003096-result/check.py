def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
def a(x):return x*x+x*(x+3)/4
def fourth(x):
    return a(x)**2+x*(x+3)*(2*x+3)**2/4+x*(x+6)*(x+3)**2/16
x=F(101,100)
check(fourth(x)<40 and a(F(99,100))-F(3,2)>F(45,100))
u=F(1,4)
gap=F(45,100)*u**2/2-40*u**4/24
check(gap>F(75,10000))
print("fourth moment bound",fourth(x),"BL lower test",gap)
