from itertools import product
from fractions import Fraction as F
# (triality, signed up count, signed strange count)
sites=[(0,0,0)]+[(t,t*u,t*s) for t in (1,-1) for u,s in [(1,0),(0,0),(0,1)]]
N=3
count=occ=0
for e in product((-1,0,1),repeat=N):
    for cells in product(sites,repeat=N):
        D=[e[i]-e[i-1] for i in range(N)]
        if any((a[0]-d)%3 for a,d in zip(cells,D)):continue
        q=[(F(t,3),u-F(t,3),-s) for t,u,s in cells]
        r=[(b-F(d,3),c+F(d,3),s) for (b,c,s),d in zip(q,D)]
        assert all(x.denominator==1 for row in r for x in row)
        assert [sum(x) for x in zip(*q)]==[sum(x) for x in zip(*r)]
        count+=1
        occ+=abs(cells[0][0])
assert 0<occ<count
print("configurations",count,"uniform-weight local real parts",1-F(3*occ,2*count),1)
