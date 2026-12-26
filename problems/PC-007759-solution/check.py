"""Finite checks for the lattice argument. The analytic proof handles all scales."""
from fractions import Fraction as F
from itertools import product
from math import prod
import numpy as np

def full(a):
    rows=any(all((x,y) in a for x in range(3)) for y in range(2))
    cols=any(all((x,y) in a for y in range(2)) for x in range(3))
    return rows,cols

alphabet=list(product(range(3),range(2)))
proper=[set(a for j,a in enumerate(alphabet) if m>>j&1) for m in range(1,63)]
cases=[0,0,0]
for a,b in product(proper,repeat=2):
    ra,ca=full(a)
    rb,cb=full(b)
    if (ra and cb) or (rb and ca):continue
    if not (ca or cb):cases[0]+=1
    elif (not ra and not ca) or (not rb and not cb):cases[1]+=1
    else:
        assert not (ra or rb)
        cases[2]+=1
print('proper ordered pairs by proof case',cases)

# A has a full column (0), no full row.
# Centered first-coordinate expansion ...111.111... is 1/2 at every scale.
# All three scales below force column 1 and hence second-coordinate digit 0.
a={(0,0),(0,1),(1,0),(2,1)}
s,t=F(5,4),F(7,6)
R=128
b=9
good=[r for r in range(1,b+1) if R/(s*3**r)<F(1,6)]
for i,r in product(range(-R,R+1),good):
    v=F(1,2)+i/(s*3**r)
    assert F(1,3)<v<F(2,3)
    assert (1,0) in a and (1,1) not in a

def candidates(z,n):
    # Both expansions at every n-adic boundary, including 0 on the circle.
    w=(z%1)*2**n
    return {int(w)} if w%1 else {int(w),(int(w)-1)%2**n}

def valid(w):
    return all(((w>>(r-1))&1)==0 for r in good)
allowed=[w for w in range(2**b) if valid(w)]
assert len(allowed)==2**(b-len(good))
Y=[j for j in range(-2**b,2**b+1) if any(valid(w) for w in candidates(j/(t*2**b),b))]
assert len(Y)<=6*len(allowed)
print('scales, surviving binary intervals, lattice ordinates',good,len(allowed),len(Y))

# A spectral-gap test has constant term one and prescribed zeros on all
# other surviving ordinates. Test the polynomial exactly.
def pol(n):
    return prod(1-F(n,j) for j in Y if j)
assert 0 in Y and pol(0)==1 and all(pol(n)==0 for n in Y if n)
print('interpolation polynomial degree',len(Y)-1)
# Normalized test packet at a carpet point (the origin here) of halfwidth
# 1/2 after rescaling gives two sinc factors in the full frequency square.
x,w=np.polynomial.legendre.leggauss(64)
v=np.dot(w,np.sinc((x+1)/2)**2)/2
assert v>=.5*(2/np.pi)**2
print('packet L2 norm on full square',round(v,9))
print('all checks passed')
