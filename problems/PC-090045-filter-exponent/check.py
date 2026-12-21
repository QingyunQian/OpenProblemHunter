"""Exact checks for matched planes, including the tilted moment identity."""
from fractions import Fraction as F
from itertools import product
for n in range(1,6):
    for ds in product([2,3,5,11],repeat=n):
        law=[F(1)]
        for d in ds:
            p=F(1,d-1)
            law=[(1-p)*a+p*b for a,b in zip(law+[F()],[F()]+law)]
        assert sum(law)==1
        for z in [F(1),F(5,4),F(3,2),F(2)]:
            rhs=F(1)
            for d in ds:
                rhs*=1+(z-1)/F(d-1)
            assert sum(v*z**i for i,v in enumerate(law))==rhs
            for m in range(n+2):
                score=sum(v*min(1,F(2)**(i-m)) for i,v in enumerate(law))
                assert score<=rhs/z**m
print('1364 heterogeneous lists, four tilt values, all integer targets passed')
