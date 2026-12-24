def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
for n in range(1,9):
    a=tuple(range(n))
    b=tuple(range(n,2*n))
    r=tuple(range(2*n,3*n))
    choices=[a]
    for target in [r,b]:
        for i in range(n):
            choices.append(choices[-1][:i]+(target[i],)+choices[-1][i+1:])
    for x,y in zip(choices,choices[1:]):
        check(sum(u!=v for u,v in zip(x,y))==1)
        check(not (any(j<n for j in x) and any(n<=j<2*n for j in x)))
    for w in product([0,1],repeat=n):
        labels=w*3
        check(all(tuple(labels[i] for i in sel)==w for sel in choices))
print("all joint labels through 8 records preserved on the reserve paths")
from math import erfc,exp,pi,sqrt
u=6
tail=erfc(u/sqrt(2))/2
bound=2*exp(-18)/(6*sqrt(2*pi))
check(2*tail<bound and sqrt(bound)<4.6e-5)
for i in (1,2,3,4,5,6):
    t=erfc(i/sqrt(2))/2
    check(0<2*t*(1-t)<=2*t)
print("Gaussian six-sigma cost bound",sqrt(bound))
