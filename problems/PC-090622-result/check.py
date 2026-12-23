"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for a in [F(1,8),F(1,4),F(3,10),F(33,100)]:
    J=3
    while a*(J+2)+(a-1)*(J-2)/2>=0:J+=1
    check((3*a-1)/2<0 and a*(J+2)+(a-1)*(J-2)/2<0)
    print("exponent",a,"sufficient depth",J)
check(F(1+2+2,4000)<1)
for k in (-3,0,1,2):
    for signs in product((-1,1),repeat=6):
        mode=k
        t=9
        u=F(3,7)
        times=list(range(8,2,-1))
        for h,s in enumerate(times):
            u+=mode*(t-s)
            t=s
            mode-=signs[h]
            v=F(3,7)+9*k-sum(signs[i]*times[i] for i in range(h+1))
            check(u+mode*s==v)
            if not mode:check(u==v)
print("Characteristic phases and terminal absorption verified")
print("PC-90622 passed")
