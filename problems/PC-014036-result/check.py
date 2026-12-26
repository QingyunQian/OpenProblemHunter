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

def h(x):
    return -x*log2(x)-(1-x)*log2(1-x) if 0<x<1 else 0.
for e,old,new in [(.04,.64541,.71711),(.02,.80241,.83841)]:
    flag=1-h(e)-e*log2(7)
    mem=1-2*h(e/2)
    check(old<flag<old+1e-5 and new<mem<new+1e-5)
    for k in range(101):
        x=e*k/100
        check(1-h(x)-h(e-x)>=mem-1e-14)
    print("sum %.2f flag %.9f memory %.9f"%(e,flag,mem))
# Every pair of complementary product bases has constant overlap squared.
for n in range(1,6):
    for x,z in product(range(1<<n),repeat=2):
        val=sum((-1)**(((x^z)&y).bit_count()) for y in range(1<<n))
        check(val==((1<<n) if x==z else 0))
print("Walsh orthogonality and fixed-sum asymmetry checks passed")
