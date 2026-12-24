# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from itertools import product
# Order of flags 00, 01, 10, 11. Test all binary partitions of a small ensemble.
eta=(F(1,4),F(2,3))
def clicks(x):
    return eta[0]*(x[2]+x[3]),eta[1]*(x[1]+x[3])
count=passed=0
for x in product(range(3),repeat=4):
    for y in product(range(3),repeat=4):
        a,b=clicks(x),clicks(y)
        bound=sum(min(c[i]/eta[i] for i in range(2)) for c in (a,b))
        assert x[3]+y[3]<=bound
        if a[0]*a[1]==b[0]*b[1]==0:
            passed+=1
            total=[i+j for i,j in zip(x,y)]
            for z in product(*(range(v+1) for v in total)):
                assert z[3]==total[3]==0
        count+=1
print('pairs',count,'passing',passed)
vertices=[(1,0),(-1,0),(0,1),(0,-1)]
for a,b in (vertices[:2],vertices[2:]):
    assert tuple(x+y for x,y in zip(a,b))==(0,0)
    print('products on normalized vertices', [str(F(1-x*x,4)) for x,y in (a,b)])
