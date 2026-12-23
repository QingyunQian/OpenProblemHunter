"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
E=[(0,1,2),(1,2,2),(2,0,2),(1,3,3),(3,0,2)]
rates={(a,b):v for a,b,v in E}
rates.update({(b,a):1 for a,b,v in E})
paths={}
for i,j in product(range(4),repeat=2):
    e=[(0,i),(i,j),(j,0)]
    if all(x in rates for x in e) and e.count((0,1))-e.count((1,0))==1:
        paths[i,j]=prod(rates[x] for x in e)
check(paths=={(1,2):8,(1,3):12})
check(F(paths[1,2],sum(paths.values()))==F(2,5))
check([sum(v for (a,b),v in rates.items() if a==j) for j in [2,3]]==[3,3])
print("Both bridge weights and identical holding factors checked")
print("Issue 4356 revision checks passed")
