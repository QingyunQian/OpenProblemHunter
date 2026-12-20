"""Exact partial traces on cycle columns and a finite clock diagnostic."""
from itertools import combinations
from collections import defaultdict
from math import pi,sin
from fractions import Fraction as Q

def col(r):
    n=2**r
    full=n-1
    g=[(-1)**((x & (((x<<1)&full)+(x>>(r-1)))).bit_count()) for x in range(n)]
    z=[a*(-1)**x.bit_count() for x,a in enumerate(g)]
    assert sum(g)==sum(a*b for a,b in zip(g,z))==0
    tests=0
    for k in range(3):
        for keep in combinations(range(r),k):
            mask=sum(1<<j for j in keep)
            parts=defaultdict(list)
            for x in range(n):
                parts[x&~mask].append(x)
            for ket,bra,c in [(g,g,1),(z,z,1),(g,z,0)]:
                red=[[0]*(2**k) for _ in range(2**k)]
                for vals in parts.values():
                    for a,x in enumerate(vals):
                        for b,y in enumerate(vals):
                            red[a][b]+=ket[x]*bra[y]
                for a,row in enumerate(red):
                    for b,u in enumerate(row):
                        assert u==(c*n//(2**k) if a==b else 0)
                tests+=1
    # The two basis configurations of the visible partner agree at bit 0.
    assert g[0]==g[2]
    coherent=Q(sum(u*u for x,u in enumerate(g)if x&1==0),n)
    hidden=Q(sum(u*u for x,u in enumerate(z)if x&1==0),n)
    assert coherent==hidden==Q(1,2)
    assert (coherent+1)/2-coherent==Q(1,4)
    print('r',r,'integer block tests',tests,'visible probability gap',Q(1,4))

def tail(P):
    max_scaled=0.
    for j in range(1,100):
        t=j/100
        probs=[(sin(pi*(t-k))/(P*sin(pi*(t-k)/P)))**2 for k in range(P)]
        assert abs(sum(probs)-1)<1e-11
        for d in range(2,P//2+1):
            far=sum(v for k,v in enumerate(probs) if min(abs(k-t),P-abs(k-t))>=d)
            max_scaled=max(max_scaled,(d-1)*far)
    print("period",P,"largest sampled (d-1) tail",max_scaled)
    assert max_scaled<1
if __name__=='__main__':
    assert __debug__
    for r in (7,9,11): col(r)
    for P in (31,100,257):tail(P)
