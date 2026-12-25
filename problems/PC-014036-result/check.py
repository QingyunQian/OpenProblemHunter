def check(value):
    if not value: raise ArithmeticError("test failed")

from math import comb, log2
from itertools import product
# On the homogeneous degree-d polynomials, M=x*d/dy+y*d/dx.
# Columns of B are (x+y)^(d-k) (x-y)^k. At half-turn
# exp(-i*pi*M/2) has eigenvalue (-i)^d (-1)^k.
for L in range(2,17,2):
    d=2*L-1
    for k in range(d+1):
        c=[sum((-1)**u*comb(k,u)*comb(d-k,j-u)
               for u in range(min(j,k)+1) if j-u<=d-k)
           for j in range(d+1)]
        check(c[0]==1)
        for j in range(d+1):
            v=(j+1)*c[j+1] if j<d else 0
            if j: v+=(d-j+1)*c[j-1]
            check(v==(d-2*k)*c[j])
            check(c[d-j]==(-1)**k*c[j])
    for bits in product((0,1),repeat=L):
        dest=[d-(2*i+b) for i,b in enumerate(bits)]
        check(sorted(dest)==[2*i+1-b for i,b in enumerate(bits[::-1])])
        check(sum(x>y for i,x in enumerate(dest) for y in dest[i+1:])==L*(L-1)//2)
    print("cells",L,"configurations",2**L)
p=.02
bound=1+p*log2(p)+(1-p)*log2(1-p)-p*log2(7)
check(bound>.802)
print("two-percent loss, entropy per cell at least %.8f"%bound)
