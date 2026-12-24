def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
for atoms in product(range(1,6),repeat=5):
    for n in [2,4,8]:
        bins=[0]*n
        for a in atoms:bins[bins.index(min(bins))]+=a
        check(max(bins)-min(bins)<=max(atoms))
        check(sum(abs(n*x-sum(atoms)) for x in bins)<=n*n*max(atoms))
for d in [F(1,10),F(1,100)]:
    for q in [1-d,1+d]:
        check(abs((1+1/q)/6-F(1,3))<d)
print("9375 exact greedy binning tests and two-sided exponent checks")
