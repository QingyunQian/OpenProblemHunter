"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for l in range(1,9):
    # order of vanishing on every triple, including the distinguished slot
    T=2*l
    def edge(i,j):
        if j==T:return 1+(i>=l)
        if (i<l)==(j<l):return 2
        return int(j-i!=l)
    for I in combinations(range(T+1),3):
        check(sum(edge(i,j) for i,j in combinations(I,2))>=3)
    for i in range(T+1):
        check(sum(edge(*sorted((i,j))) for j in range(T+1) if j!=i)+(2 if i<l else int(i<T))==3*l)
for f in (3,6,9,12,100):
    for i,j in product(range(3),repeat=2):
        check(sum(comb(f,i)*comb(i,h)*comb(f-i,j-h) for h in range(min(i,j)+1))==comb(f,i)*comb(f,j))
print("Matched cluster zeros, orbital degrees and magnetic string multiplicities checked")
print("PC-90559 passed")
