"""Rational geometry and rate checks for the exclusion theorem."""
from fractions import Fraction as F
from itertools import product

a=F(63,50)
b=2/a**2
m=50*b.denominator
assert a*m==int(a*m) and b*m==int(b*m)
N=4*m**3
assert 2*int(a*m)**2*int(b*m)==N
print("commensuration",m,int(a*m),int(b*m),N)
s=F(12,1000)
assert 2*(min(a,b)/2)**2>F(89,100)**2
assert F(867,1000)**2>F(3,4)
assert 3*s*s<F(21,1000)**2
assert F(867+21,1000)<F(89,100)
D=4*(2*s)**3
assert D>F(4,100000)
e=F(4,1000)
deficit=32*(e/(1-12*e))**3
assert deficit<F(3,1000000)
print("soft fraction lower",D,"rank defect upper",deficit)
loss=F(1,100000)
assert F(3,1000000)+F(2,1000000)+3*F(1,1000000)<loss
gap=F(4,100000)/4-loss/2
assert gap==F(5,1000000)
print("rate gap",gap)

# Character counts on successively finer commensurate grids.
for m in (8,16,32):
    hits=0
    for i,j,k in product(range(-m,m+1),repeat=3):
        x,y,z=sorted((abs(i),abs(j),abs(k)),reverse=True)
        if 2*(x+y+z)>3*m or x==y:
            continue
        qsum=x*x+y*y+z*z
        if 250*qsum<=746*m*m:
            hits+=1
    print("grid",m,"explicit full-rank representatives (boundary duplicates allowed)",hits)
