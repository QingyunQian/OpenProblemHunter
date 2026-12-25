def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import product
def rot(x,y):
    return [(x,y),(-y,x)]
axes=[rot(F(1),F(0)),rot(F(3,5),F(4,5)),rot(F(5,13),F(12,13))]
def line(v):
    return tuple(x*y for x in v for y in v)
def passing(cols):
    return {line(v) for v in cols if 2*sum(line(w)==line(v) for w in cols)>len(cols)//2}
for m in (2,4,8):
    tests=0
    for circuit in product(range(3),repeat=m):
        counts=[circuit.count(i) for i in range(3)]
        dominant=max(counts)
        cols=sum((axes[i] for i in circuit),[])
        if 2*(m-dominant)<m:
            check(passing(cols)==set(map(line,axes[counts.index(dominant)])))
            tests+=1
    example=[0]*(m//2)+[1]*(m//2)
    check(not passing(sum((axes[i] for i in example),[])))
    print("contexts",m,"strict",tests,"equal-split ambiguity verified")
# Simulate removing weak edges from a doubly stochastic transition.
# The actual squared overlaps can be arbitrarily small.
for size in (3,5,9):
    den=1000001
    T=[[F(int(i==j),den)+F(den-1,den)*int((i+2)%size==j)
        for j in range(size)] for i in range(size)]
    g=[[x>F(1,2*size**2) for x in row] for row in T]
    for bits in range(1,1<<size):
        covered=sum(any(bits>>i&1 and g[i][j] for i in range(size)) for j in range(size))
        check(covered>=bits.bit_count())
    print("Hall subsets passed",size)
for d in range(2,12):
    for m in range(1,30):
        for bad in range(m):
            check(sum(x<=m/2 for x in [m-bad]+[m]*(d-1))<=1)
            r=m//2+1
            check(r*(1-F(1,2*d*m)) > bad//2)
print("Bessel slack ok")
