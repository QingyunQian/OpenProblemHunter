"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
rows=[[1-2*((i&m).bit_count()%2) for m in (1,2,4,3,5,7)] for i in range(8)]
for j,k in product(range(6),repeat=2):
    check(sum(row[j]*row[k] for row in rows)==8*(j==k))
for j in (0,3):check(len({tuple(row[j:j+3]) for row in rows})==8)
t=log(2)/log(6);w=sqrt(.99)
check(.2<t<.6 and -log(w)<.1/6)
L=lambda a:t*log(a*w/t)+(1-t)*log((1-a)*w/(1-t))
check(isclose(L(.2),L(.6)))
print(t,-L(.2))
print("PC-90307 passed")
