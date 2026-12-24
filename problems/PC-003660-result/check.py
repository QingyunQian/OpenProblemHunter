def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb,factorial
for j in range(81):
    check(sum((-1)**i*comb(j,i)*i for i in range(j+1))==-int(j==1))
for m in range(1,9):
    check((2*(m+1)**(m+1)<2**(m+1)*m**m)==(m>=4))
    for j in range(12):
        check(F(2,m**m)**j * m**(m*j)==2**j)
        check(sum(F(1,factorial(i)*factorial(j-i)) for i in range(j+1))==F(2**j,factorial(j)))
    print(m,round(2*(m+1)*(2/m**m)**(1/(m+1)),8))
