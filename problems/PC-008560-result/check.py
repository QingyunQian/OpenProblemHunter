"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# Three nonorthogonal rational unit vectors tight with nonuniform weights.
# sample a two-dimensional frame with directions (1,0),(3/5,±4/5)
dirs=[(F(1),F(0)),(F(3,5),F(4,5)),(F(3,5),F(-4,5))]
p=[F(7,32),F(25,64),F(25,64)]
for d in [2,3,4,5]:
    moments=[[[F() for _ in range(2)] for _ in range(2)] for _ in range(2)]
    for sample in product(range(3),repeat=d):
        weight=prod(p[j] for j in sample)
        h=[[F(2,d)*sum(dirs[j][a]*dirs[j][b] for j in sample) for b in range(2)] for a in range(2)]
        for a,b in product(range(2),repeat=2):
            moments[0][a][b]+=weight*h[a][b]
            moments[1][a][b]+=weight*sum(h[a][k]*h[k][b] for k in range(2))
    for a,b in product(range(2),repeat=2):
        check(moments[0][a][b]==int(a==b))
        check(moments[1][a][b]==int(a==b)*(1+F(1,d)))
print("Nonuniform optimal-frame sampling moments including singular draws checked")
print("PC-8560 passed")
