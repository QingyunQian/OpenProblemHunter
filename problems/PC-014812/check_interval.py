from fractions import Fraction as F
from itertools import product

a,A,R = F(1,12000),F(1,180000),F(1,4)
def b(n):
    return F(3,8)**(n//2)*F(1,2)**(n%2)
def threshold(n):
    return 29*A*(A/R)**(n-1)*b(n)/(1-b(n))
assert F(21,100)+A+2*a/29<R and a/29<R
assert min(a,threshold(1))==a and threshold(2)<a
for n in range(1,65):
    t=threshold(n)
    assert threshold(n+1)<t
    assert A**n*b(n)==t/29*R**(n-1)*(1-b(n))
    assert b(n)>=F(1,2)**n
    for j in range(1,n+1,2):
        assert (a/29)**j*R**(n-j)<=a/29*R**(n-1)
for u,v in product(range(1,33),repeat=2):
    assert b(u+v)>=b(u)*b(v)
print('Uncapped thresholds for n=1,2,3',*(threshold(n) for n in (1,2,3)))
print('Exact arithmetic checks passed through n=64 and for block pairs 1..32.')
