"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
check(((1+F(5,8)*F(1415,1000))/2)**40<F(1,8))
check(F(1415,1000)**2>2)
check(F(400,441)>F(9,10))
for j in range(1001):
    e=F(j,1000)
    x=F(9,10)*e
    check(F(8,9)*(F(15,8)*x-F(7,8)*x*x)==F(3,2)*e-F(63,100)*e*e)
    check(F(3,2)*e-F(63,100)*e*e>=min(F(5,4)*e,F(1,4)))
# A noncommuting two-dimensional example, exact complete averaging.
def mul(a,b):return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def mix(a,b,p=1,q=1):return [[p*a[i][j]+q*b[i][j] for j in range(2)] for i in range(2)]
P=[[1,0],[0,0]]
Q=[[F(9,25),F(12,25)],[F(12,25),F(16,25)]]
K=mix(P,Q,F(1,2),F(1,2))
Z=[[0,0],[0,0]]
for a,b in product([P,Q],repeat=2):
    Z=mix(Z,mix(mix(a,b),mix(mul(a,b),mul(b,a)),F(8,9),-F(4,9)),1,F(1,4))
check(Z==mix(K,mul(K,K),F(16,9),-F(8,9)))
print("Noncommuting quadratic identity, expander and saturation constants checked")
print("PC-5134 passed")
