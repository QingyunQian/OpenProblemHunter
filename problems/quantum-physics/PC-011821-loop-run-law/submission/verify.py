import numpy as np
from fractions import Fraction as F
from math import comb,exp,log
from itertools import product
from scipy.stats import binom,beta
def parity(m):
    z=F(0)
    for o in range(3):
        a=[sum((j+o)//3==i for j in range(m)) for i in range((o+m-1)//3+1)]
        z+=F(1,3)*F(1,2**m)*(3 not in a)
    return z
def circle(m):
    # integrating over slopes in [0,1/(2(m-1))] and reflected interval
    return F(1,2) if m==1 else F(1,4*(m-1))
def survival(m,r,f):
    return sum(comb(m-1,j)*(1-r)**j*r**(m-1-j)*f(j+1) for j in range(m))
for m in [1,2,3,5,6,10,20,60]:
    r=F(2,3)
    g=survival(m,r,circle)
    assert g>=(1-r**m)/(4*m*(1-r))
    assert g<=(1+r)/(m*(1-r))
    assert m<=5 or not parity(m)
    print(m,*[float(survival(m,r,f)) for f in (circle,parity,lambda i:F(1,2**i))])
r=exp(-1.e-5)
m=10_000_001
print('q=1e-5',m,'circle bound',(1-r**m)/(4*m*(1-r)),'parity bound',binom.cdf(4,m-1,1-r))
for n,k in [(1000,500),(10000,5000),(10000,5100),(1000,999)]:
    p=beta.ppf(.95,k+1,n-k)
    z=2*p-1
    print(n,k,'r upper',z,'alpha upper',-1e-5/log(z))
