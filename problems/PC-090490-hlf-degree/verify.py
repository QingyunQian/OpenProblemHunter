if not __debug__:
    raise SystemExit("Enable assertions")
from itertools import combinations, product
from functools import reduce
from operator import xor
pairs = [(3,32),(6,64),(8,64),(8,128),(17,3),(20,128),(31,43),(34,6),
(39,11),(41,3),(48,80),(62,86),(64,8),(64,16),(78,22),(82,6),(100,160),
(120,168),(129,16),(132,32),(143,150),(147,134),(152,40),(160,8),
(199,75),(201,67),(227,166),(241,83),(255,253)]
for i,(a,x) in enumerate(pairs):
    y=x&7
    q=y.bit_count()
    for j in range(8):
        if a>>j&1:
            h=(j+1)%8
            y^=((x>>h&1)<<j)^((x>>j&1)<<h)
            q+=2*(x>>h&1)*(x>>j&1)
    assert not y and q%4==2*(i==28)
for k in range(3):
    for S in combinations(range(8),k):
        assert reduce(xor,(x for a,x in pairs if all(a>>j&1 for j in S)),0)==0
print("29 kernel equations, 37 zero moments, right side 1")
for L in range(1,9):
    for u,v in product(range(2),repeat=2):
        for t in product(range(2),repeat=L):
            e=[1]*(2*L-1)
            e[::2]=t
            x=[u]+[0]*(2*L-2)+[v]
            for j in range(1,L):
                x[2*j]=x[2*j-2]*t[j-1]
                x[-1-2*j]=x[1-2*j]*t[L-j]
            assert all(e[j-1]*x[j-1]==e[j]*x[j+1] for j in range(1,len(e)))
            assert e[0]*x[1]==all(t)*v and e[-1]*x[-2]==all(t)*u
            assert sum(z*x[j]*x[j+1] for j,z in enumerate(e))%2==all(t)*u*v
    for S in range(1<<L):
        assert sum((i&S)==S for i in range((1<<L)-1))%2==(S!=(1<<L)-1)
print("path and product fiber tests passed for L=1..8")
