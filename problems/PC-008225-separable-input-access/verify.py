if not __debug__:
    raise SystemExit("Enable assertions")
from itertools import combinations,product
# The q=4 field, m=2, k=1, binary inner code.
m=2
cols=[1,2,3]*4
N=len(cols)
def H(z):
    v=0
    for i,c in enumerate(cols):
        if (z>>i)&1:v^=c
    return v
def parity(z):return z.bit_count()%2
assert min(sum(parity(a&c) for c in cols) for a in [1,2,3])==8
# All row combinations have weight eight. By Walsh inversion this
# checks every marginal on at most seven sites.
for target in range(4):
    counts=[1+4*(H(z)==target) for z in range(1<<N)]
    assert sum(counts)==2**(N+1) and min(counts)==1
    for j in range(2):
        sites=[i for i,c in enumerate(cols) if c>>j&1]
        total=0
        for z,v in enumerate(counts):
            for i in sites[1:]:z^=((z>>i)&1)<<sites[0]
            total+=v*((z>>sites[0])&1)
        assert total*4==(1+2*((target>>j)&1))*sum(counts)
print('N=12, minimum row weight 8, all 8 readouts passed')
