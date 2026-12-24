def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb
for n in range(1,51):
    b=(n+1)*(F(6,n+3)-F(6,n+2)+F(1,n+1))
    check(b==F(n*(n-1),(n+2)*(n+3)))
    if n in (1,4,20):print("twice spin",n,"coefficient",b*F(2,7))
def integral(p):
    return sum(F(comb(p,j)*3**j*(-1)**(p-j),2**p*(2*j+1)) for j in range(p+1))
check(integral(3)/integral(2)==F(2,7))
