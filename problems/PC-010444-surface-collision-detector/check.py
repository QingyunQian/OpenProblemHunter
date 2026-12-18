from fractions import Fraction as F
from math import factorial


def exp_bound(x):
    s=sum((-x)**j/factorial(j) for j in range(20))
    return s,s+x**20/factorial(20)


# Boundary eigenchannel with gamma C=1, time T=1, free phase zero.
elo,ehi=exp_bound(F(1))
for n in (4,16,64,256):
    x=F(1,n)
    lo=1-x/2
    hi=lo+x*x/24
    # cos(sqrt(x)) between these numbers by alternating series.
    if not (lo**(2*n) > ehi-1/F(n) and hi**(2*n) < elo+1/F(n)):
        raise ArithmeticError
    print(n,"bins at unit time: survival error less than",1/F(n))
a=F(3,8)
gamma=F(7,5)
kappa=gamma/(2*a)
if 2*a*kappa!=gamma:
    raise ArithmeticError
print("test kappa",kappa)
