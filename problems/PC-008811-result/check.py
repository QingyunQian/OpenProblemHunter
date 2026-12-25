def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import combinations
from random import Random
rng=Random(8811)
for m in range(1,65):
    area=sum(4**j*F(4,16*2**(j+m)) for j in range(1,m+1))
    check(area==F(1,2)*(1-F(1,2**m)))
    check(F(4**m,2*(1+16*4**m))>F(1,34))
print("64 exact layer budgets")
# A finite greedy CP^1 packing using integer complex coordinates.
def pair(z,w):
    a,b,c,d=z
    e,f,g,h=w
    return (a*e+b*f+c*g+d*h)**2+(a*f-b*e+c*h-d*g)**2
def norm(z):return sum(a*a for a in z)
rays=[]
for m in range(1,5):
    for _ in range(4**m):
        for attempt in range(2000):
            z=tuple(rng.randint(-10000,10000) for _ in range(4))
            if norm(z) and all((norm(z)*norm(y)-pair(z,y))*(4*2**(m+j))>norm(z)*norm(y) for j,y in rays):
                rays.append((m,z))
                break
        else: raise ArithmeticError()
print("rays",len(rays))
for (m,z),(j,y) in combinations(rays,2):
    t=F(1,16*2**(m+j))
    check(pair(z,y)<(1-2*t)**2*norm(z)*norm(y))
print("all",len(rays)*(len(rays)-1)//2,"cross and within layer pairs checked")
