def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for i in range(1,100):
    m=F(i,100)
    k=1/(m*(1-m*m))
    mp=1-m*m-m/k
    check(mp==(1-m*m)**2)
    bp=m*(1-m*m)+k*mp*(1-3*m*m)
    check(bp==(1-m*m)*(1-2*m*m)/m)
    if m*m>F(1,2): check(bp<0)
    H=12*m
    check(-1+(2*m)**2/2-H*(2*m)/6==-1-H*H/72)
for r in range(2,1001):
    l=(r-1)//3
    check(r-2*l>=2 and 3*(l+1)>=r)
print("99 barrier and checkerboard tests plus 999 torus separation tests passed")
