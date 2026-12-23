"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
gamma=log2(4/3)/2
check((15/16)*(1-4/9)>.5)
check(1+2/9*log2(2/9)+7/9*log2(7/9)>2/9>gamma)
check(4**8282>3**8282*2**3436)
for a,b,c in product(range(2),repeat=3):
    check(sum((x*y)==(a*x^b*y^c) for x,y in product(range(2),repeat=2)) in (1,3))
print(gamma,1+gamma/(2+2*gamma))
print("PC-90545 passed")
