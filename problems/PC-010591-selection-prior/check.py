from fractions import Fraction as F
from math import exp,log
for k in (2,3,10,100):
    # endpoints 1 and k^2 with mean k
    p=F(1,k+1)
    tv=(p*(k*k-k)+(1-p)*(k-1))/(2*k)
    if tv!=F(k-1,k+1):raise ArithmeticError
    print(k,tv)
x=log((exp(3)-1)/3)/3
print("one e-fold TV",x-(exp(3*x)-1)/(exp(3)-1))
