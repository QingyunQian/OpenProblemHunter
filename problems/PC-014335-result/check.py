"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for n in range(1,7):
    cols=[1<<i for i in range(n)]+[(1<<i)|(1<<j) for i,j in combinations(range(n),2)]
    for b in range(2**n):
        span={0}
        for x in cols:
            if (x&b).bit_count()%2==0:span|={s^x for s in span}
        check(span=={x for x in range(2**n) if (x&b).bit_count()%2==0})
check(-F(1,4)-F(3,16)>F(1,4)-F(3,4))
print("Every orthogonal hyperplane through six logical qubits and spectral separation checked")
print("PC-14335 passed")
