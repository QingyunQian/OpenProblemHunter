def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
check(sum(b!=0 for a,b in product(range(4),repeat=2))==12)
# Exact Haar-support transition versus the reflected label chain.
for n in range(3,10):
    for first in (0,1):
        p={1:F(1)}
        a={first:F(1)}
        for j in range(15):
            m=(first+j)%2
            q={}
            for mask,w in p.items():
                h={mask:w}
                for x in range(1 if m else 2,n,2):
                    g=3<<(x-1)
                    new={}
                    for t,r in h.items():
                        if not t&g:new[t]=new.get(t,0)+r
                        else:
                            for u,b in [(1,3),(2,3),(3,9)]:
                                key=(t&~g)|(u<<(x-1))
                                new[key]=new.get(key,0)+r*b/15
                    h=new
                for t,r in h.items():q[t]=q.get(t,0)+r
            a2={}
            for x,r in a.items():
                for y,w in ([(1,1)] if x==0 else [(n-1,1)] if x==n else [(x+1,F(4,5)),(x-1,F(1,5))]):
                    a2[y]=a2.get(y,0)+r*w
            endpoint={}
            for mask,r in q.items():
                y=mask.bit_length()
                y-=int(y%2==m)
                endpoint[y]=endpoint.get(y,0)+r
            check(endpoint==a2)
            a,p=a2,q
print("exact support versus label walk, sizes 3 to 9, both parities, 15 layers")
