"""Rigorous endpoint and witness arithmetic for both Gaussian channels."""
from fractions import Fraction as F
from math import isqrt

scale=10**35
def root(x):
    m=isqrt(int(x*scale**2))
    assert F(m*m,scale**2)<=x<F((m+1)**2,scale**2)
    return F(m,scale),F(m+1,scale)
def test(t,v,r,inv):
    # inv = 1/N, including zero at infinity
    delta=1-t+v
    h=1+(v+r*delta)/t
    term=(2*h-1+h*h*inv)/(1+inv)
    return tuple((x+y)**2*term/t for x,y in zip(root(v),root(delta*(1+inv))))
def display(x):
    return tuple(f'{float(i):.12f}' for i in x)
pl,ph=[(1+x)/2 for x in root(F(5))]
assert 1<pl<ph<2
for name,t,v in [('amplifier',F('1.434'),F('.434')*F('1.1')),('additive',F(1),F('.14'))]:
    assert 0<1-t+v<1
    for inv in (F(0),F(1,1000)):
        old=test(t,v,F(2),inv)
        new=test(t,v,pl,inv)[0],test(t,v,ph,inv)[1]
        print(name,'1/N',inv,'old',display(old),'new',display(new))
        assert old[0]>1>new[1]
        for r in (pl,ph,F(2)):
            h=1+(v+r*(1-t+v))/t
            a=t-v
            g=t/a
            hp=2+g*(h-2)
            assert a*(hp-1)==r*(1-a)>0
            assert (t*h)**2*inv+t*t*(2*h-1)==t*t*(inv+1)+(t*h-t)*(2*t+(t*h+t)*inv)
            if not inv:
                if t==1:
                    assert test(t,v,r,inv)[0]<=4*v*(1+2*(1+r)*v)<=test(t,v,r,inv)[1]
                else:
                    d=1-1/t
                    b=v/(t-1)-1
                    c1,c2=root(b*(1+b))
                    factor=d+(2+2*(1+r)*b)*d*d
                    lo,hi=test(t,v,r,inv)
                    # Both enclosures must overlap.
                    assert max(lo,factor*(1+2*b+2*c1))<=min(hi,factor*(1+2*b+2*c2))
for x in (F('.14297102'),F('.14297103')):
    a=4*x*(1+2*(1+pl)*x)
    b=4*x*(1+2*(1+ph)*x)
    print('additive test',x,display((a,b)))
    assert (b<1 if x<F('.14297103') else a>1)
print('Rational enclosure tests passed. Decimal output rounded for display.')
