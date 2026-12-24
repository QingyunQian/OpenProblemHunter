def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from math import comb
for m in range(3,13):
    edges={}
    for x in range(1<<m):
        occ=[j for j in range(m) if x>>j&1]
        if len(occ)<2 or len({i%3 for i in occ})>1:continue
        for j in range(m):
            if j%3!=occ[0]%3:
                y=x|1<<j
                check(y not in edges)
                edges[y]=x
    check(not(set(edges)&set(edges.values())))
for p in (6,9,12):
    r=6*p
    check(sum(max(abs(i),abs(j),abs(i+j))<=r for i,j in product(range(-r,r+1),repeat=2))==1+3*r*(r+1))
for f in range(1,90):
    check(sum(comb(f,j)*(f-2*j)**2 for j in range(f+1))==f*2**f)
print('exit uniqueness even before blockade, ball counts and 89 tower variances verified')
