from fractions import Fraction as F
from itertools import product
from math import isqrt
eta=[976715921749,988355799258,10**12,1011649212140,1023305557965]
A=[21790988680,20448512810,15830641493,15090531958]
G=[-44381596711,-41491905011,-31323204581,-29763920453]
for scale in (0,1,3):
    signs=set(); best=None
    for s in product((-scale,scale) if scale else (0,),repeat=12):
        z=[F(10**12,q+4*j) for q,j in zip(eta,(*s[:2],0,*s[2:4]))]
        m=[x-y for x,y in zip(z,z[1:])]
        a=[x+y*t for x,y,t in zip(A,[53,49,48,47],s[4:8])]
        g=[x+157*t for x,t in zip(G,s[8:])]
        def minor(i,j,k):
            return (m[i]-m[k])*(a[j]-a[k])-(m[j]-m[k])*(a[i]-a[k])
        v=[(-1)**i*minor(*(j for j in range(4) if j!=i)) for i in range(4)]
        h=sum(x*y for x,y in zip(v,g))
        assert h!=0
        signs.add(h>0)
        r=h*h/(100*sum(x*x for x in v))
        if best is None or best>r:best=r
    assert len(signs)==1
    print("uncertainty multiplier",scale,"combined residual floor Hz",isqrt(best.numerator//best.denominator))
