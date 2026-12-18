from fractions import Fraction as Q
from math import prod


def bound(t,k):
    # floor(sqrt(t)), sqrt(pi)>1 and e>8/3.
    s=max(a for a in range(1,t+1) if a*a<=t)
    return (Q(prod(2*j+1 for j in range(k)),(8*t)**k*s)
            +2*Q(3,8)**t+Q(1,10**6))


for k in (1,2,4):
    for t in (8,16,24,64,80,96):
        f=bound(t,k)*2**(t//4)
        print("order",k,"time",t,"relative radius ceil ppm",-((-10**6*f)//1))
        if k==4 and t<=24 and f>=Q(1,100):
            raise ArithmeticError
print("signal below measurement radius at time 80",Q(1,2**20)<Q(1,10**6))
