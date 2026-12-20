if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
from functools import lru_cache
def series(x):
    assert 1<=x<=2
    n=24
    z=(x-1)/(x+1)
    l=2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return l,l+2*z**(2*n+1)/((2*n+1)*(1-z*z))
a,b=series(F(2))
assert F(69,100)<a<=b<F(7,10)
@lru_cache(None)
def ln(x):
    x=F(x)
    assert x>=1
    k=0
    while x>2:
        x/=2
        k+=1
    l,u=series(x)
    return l+k*a,u+k*b
def D(j,A):
    r=F(j)
    x=A+r
    y=A+1/r
    v=x*ln(x)[0]-y*ln(y)[1]
    w=x*ln(x)[1]-y*ln(y)[0]
    assert w>=v>0
    return v/ln(r)[1]-r-1/r,w/ln(r)[0]-r-1/r
assert ln(13)[1]<F(22,100)*12
z=F(128,9)
l,u=ln(1+z)
assert F(3,2)<(1+1/z)*l-1<=(1+1/z)*u-1<2
assert 64>3*ln(64)[1]**2
for j in range(3,64):
    gap=D(j,j)[0]-D(2,j)[1]
    assert gap>F(15,1000)
print('rank comparisons 3..63: D_j(j)-D_2(j) > 0.015')
for i in (29106723603,29106723604):
    p=F(i,10**11)
    A=3*(1-p)/p
    l,u=D(2,A)
    assert (A-3-u>0 if i==29106723603 else A-3-l<0)
    print('qutrit',p,'rank-two sign', '+' if A-3-u>0 else '-')
