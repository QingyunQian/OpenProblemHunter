"""Exact verification on a strip with three interior columns and one at each end."""
from fractions import Fraction as F
from itertools import product
# A height-one rectangle with parallel open top and bottom boundary legs.
# At each vertex use a diagonal four-bit weight in [4/5,1].
def gram(left,right,z):
    return 5 - int(left+right+z==1 or left+right+z==4)
def entry(x,y,z):
    # x,y include a side bit and, when an end site is present, the sum
    # of its two dangling bits. -1 selects the exposed cut.
    row=[int(t==x[0]) for t in (0,1)]
    for u in (x[1],)+z+(y[1],):
        if u>=0:
            row=[sum(row[t]*gram(t,b,u) for t in (0,1))for b in (0,1)]
    return row[y[0]]
options=list(product(range(2),range(-1,3)))
base=options[0]
for width in (3,4,5,6,7):
    best=F(1)
    for z in product(range(3),repeat=width):
        d=entry(base,base,z)
        for x,y in product(options,repeat=2):
            u=entry(x,base,z)*entry(base,y,z)
            v=entry(x,y,z)*d
            best=max(best,F(u,v),F(v,u))
    print(width,'worst two-sided error',float(best-1))
    assert best-1<4*F(1,5)**(width-2)
