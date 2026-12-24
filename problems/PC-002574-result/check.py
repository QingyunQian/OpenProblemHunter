def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
for p in [F(1,10),F(1,3),F(1,2)]:
    for k in range(1,101):
        x=F(k,100)
        j=4*p*x*x/((1+x)*(1+4*x))
        b=p-j;q=j/x
        check(j==4*x*x*(b-q)/(1+x))
        check(j<=min(p,4*x*x,(4*p*x*x+40*x**3)/(1+4*x*x)))
print("300 exact stationary exchange and bound checks")
