from fractions import Fraction as F
from math import factorial as fac


def check(ok):
    if not ok:
        raise ArithmeticError


for n in range(2,102):
    h=F(1,n)
    plus,minus=(1/h+1)/2,(1/h-1)/2
    check(plus-minus==1 and h*(plus+minus)/2==F(1,2) and minus>0)
for j in range(10):
    coeff=(F(1,2)**j-F(-1,2)**j)/fac(j)
    if j%2==0:
        check(coeff==0)
    elif j<=5:
        check(coeff=={1:1,3:F(1,24),5:F(1,1920)}[j])
l=sum(F(1,16)*k*k for k in (-2,2))
check(1-l==F(1,2))
print("100 diffusion scalings, centered coefficients through fifth order and contraction margin",1-l)
