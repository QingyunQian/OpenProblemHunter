"""Finite HLF calibration, all symmetric grid matrices and all output strings."""
from itertools import product
def test(R,C):
    n=R*C
    edges=[(i,j) for i in range(n) for j in range(i+1,n) if abs(i//C-j//C)+abs(i%C-j%C)==1]
    for entry in product((0,1),repeat=n+len(edges)):
        A=[(entry[i]<<i) for i in range(n)]
        for (i,j),b in zip(edges,entry[n:]):
            A[i]|=b<<j
            A[j]|=b<<i
        def valid(z):
            for x in range(1<<n):
                terms=[(r&x).bit_count() for r in A]
                if not any(t%2 for t in terms):
                    if (sum(t for i,t in enumerate(terms) if x>>i&1)-2*(x&z).bit_count())%4:return False
            return True
        assert any(valid(z) for z in range(1<<n))
        if R==C==2:
            z=sum(int(not entry[i] and all(entry[n+j] for j,e in enumerate(edges) if i in e))<<i for i in range(n))
            assert valid(z)
    print(R,C,"checked",2**(n+len(edges)),"instances")
test(2,2)
import math
print("BGK coefficient at n=10^6",math.log2(10**6)/16)
assert 64/16==4
