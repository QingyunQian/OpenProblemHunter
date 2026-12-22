"""Finite checks supplementing the counting and degree proofs."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

# Constant budgets, certified by integer comparisons.
assert 4**5>4*3**5 and 5**3<2**7 and 8**4<2*7**4
assert F(7,3)-F(8,5)==F(11,15)
assert 5+F(25,4)+F(15,4)==15
assert F(7,8)*(1-F(2,5))>F(1,2)
assert F(1)+F(3,2)+15*F(13,4) < 4*16
assert (1+F(1,2)+15)/16==F(33,32)

# Every choice of affine right sides in a packing of two pairs in 5 dimensions.
def mask(i):
    return sum(((i&x).bit_count()%2) << x for x in range(32))

forms=[mask(i) for i in range(32)]
forms += [f^0xffffffff for f in forms]
A=mask(1)&mask(2)
B=mask(4)&mask(8)
h=Counter(((A^u)|(B^v)).bit_count() for u in forms for v in forms)
assert 32-min(h)==18
print('Two-product tests:',sum(h.values()),'max satisfying:',32-min(h))

# Ranks of two conditioned systems for two remaining independent controls.
def rank(a,b):
    return len({0,a,b})-1
count=0
for u,v in product(range(8),repeat=2):
    for a,b in product(range(4),repeat=2):
        def r(t):
            return rank(u^(t&1),v^(t&2))
        assert r(a)+r(b)>=(a^b).bit_count()
        count+=1
print('Rank tests:',count)

# Degree penalty on all binary run patterns up to 15 gates.
for t in range(16):
    for pattern in product([0,1],repeat=t):
        R=sum(pattern)
        q=sum(v and (not i or not pattern[i-1]) for i,v in enumerate(pattern))
        assert t-R+q<=2*(t-R)+1
print('Constant and run inequalities passed.')
