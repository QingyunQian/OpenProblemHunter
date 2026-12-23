"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
def C(n,j):return comb(n,j) if 0<=j<=n else 0
for n in range(8,65):
    for t in range(1,n//8+1):
        H=[sum((-1)**j*3**(t-j)*C(i,j)*C(n-i,t-j) for j in range(t+1)) for i in range(n+1)]
        for i,v in enumerate(H):
            T=lambda a:i*H[max(i-1,0)]**a+2*i*v**a+3*(n-i)*H[min(i+1,n)]**a
            check(T(1)==(3*n-4*t)*v)
            check(3*n*(3*n*v*v-T(2))<=4*(6*n*t-4*t*t)*v*v)
a,b=0.,.125
for _ in range(80):
    x=(a+b)/2
    if -x*log(x/3)-(1-x)*log1p(-x)<.5*log(2):a=x
    else:b=x
p=.001
for x in [2*a,2*a-4*a*a/3]:
    print(round(x,9),round(.5*log(2)+x*log(x/p)+(1-x)*log((1-x)/(1-p)),9))
print("PC-90426 passed")
