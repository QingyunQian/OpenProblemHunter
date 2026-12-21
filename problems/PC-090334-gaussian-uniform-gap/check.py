"""Verify the conditional covariance map and the vacuum bound with exact arithmetic."""
from fractions import Fraction as F
count=0
for t in (F(1,10),F(1,2),F(4,5),F(9,10),F(999,1000)):
    def update(x):
        a=t*x+1-t
        b=(1-t)*x+t
        return a-t*(1-t)*(x-1)**2/(b+1)
    for x in [F(1,10**8),F(1,500),F(3,4),F(99,100),F(1),F(7),F(10**8)]:
        y=update(x)
        assert (1-y)/(1+y)==t*(1-x)/(1+x)
        assert y<(1+t)/(1-t)
        if x>=1:continue
        for a in (1,10,10**8):
            for b in (1,100,10**8):
                assert F(16,(1+y)**2*(1+update(a))*(1+update(b))) >= ((1-t)*(1+t*(1-x)/(1+x)))**2
                count+=1
print(count,"exact spectral checks passed")


# Rational proof certificates for Section 1 and the qubit potential.
def root_poly(t):
    return 2*(1-t)**2-(1+t*t)**2
lo,hi=F(249,1000),F(1,4)
assert root_poly(lo)>0>root_poly(hi)
assert (4/(1+hi**2))**4 > 2**7
assert (F(18,5)*F(10,9)**4*F(4,11))**4*F(7,11)**7<1
assert lo/(1-lo)>F(33,100)
assert 2*hi*(1-lo)<F(38,100) and (1-lo)**2<F(57,100)
assert 4*F(33,100)>F(38,100) and 6*F(33,100)**2>F(57,100)
assert 1-4*hi+lo**2>0
h=F(7,10)
assert 2*h*(1-lo+lo*h)/(1+(lo+(1-lo)*h)**2)<F(5,6)
assert 2**140*17**136>20**160
assert F(5,18)*F(6,5)**3/36/8==F(1,600)
assert F(3*4**10,600)==F('5242.88')
assert F(5,8)/600==F(1,960)
print('Exact comparisons, root enclosure, hashing and telescoping constants passed')
lastp=lastr=F(1)
for i in range(1001):
    t=F(i,1000)
    m0,m1,m2=1/(1+t),t/(1+t)**2,2*t**2/(1+t)**3
    p=(m0+2*m1+(m0-2*m1+m2))/2
    assert p==(1+2*t+2*t*t)/(1+t)**3
    r=1/((1+t)**2*p)
    assert (m0-2*m1)==p*r*(1-t)
    assert lastp>=p>=F(5,8) and lastr>=r>=F(2,5)
    lastp,lastr=p,r
    for x in (lo,hi):
        D=1+x*x
        P=1+(x+(1-x)*t)**2
        T=2*t*(1-x+x*t)/P
        assert (1-T)*P==(1-t)*(D-(1-4*x+x*x)*t)
        assert (1+x*t/(1-x))**4>=P/D
print('1001 projection and 2002 recurrence identities passed')
