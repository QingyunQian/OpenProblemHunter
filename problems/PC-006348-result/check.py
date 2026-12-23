"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# exp(3)>13, hence log(13)<3
check(sum(F(3**j,factorial(j)) for j in range(7))>13)
check(F(1,8)+F(13,96)*3<F(9,16))
check((8*F(9,16)-1)**2<13)
r=160
# choose k up and k down I-Z transitions in the K expansion
lower=sum(comb(r,k)*comb(r-k,k)*F(13,256)**k*F(1,8)**(r-2*k) for k in range(r//2+1))
check(lower>F(9,16)**r)
print("One-copy curvature and strict tensor reversal at 160 copies checked")
print("PC-6348 passed")
