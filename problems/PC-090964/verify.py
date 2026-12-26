"""Rational checks on the inequalities plus independent layer sanity tests."""
from fractions import Fraction as F
from math import factorial
import cmath
import itertools

def check(x):
    if not x:
        raise ArithmeticError("inequality failed")

def trig(x, odd):
    center = sum((-1)**k*x**(2*k+odd)/factorial(2*k+odd) for k in range(12))
    err = x**(24+odd)/factorial(24+odd)
    return center-err, center+err

lo, hi, far = map(F, ("1.44", "1.70", "4.58"))
check(trig(lo,0)[0] > F(".126") and trig(hi,0)[1] < -F(".126"))
check(trig(far,0)[1] < -F(".126"))
check(min(trig(x,1)[0] for x in (lo,hi)) > F(".991"))
check(1-F(".126")**2 > F(".992")**2)
for h,z,L,sine in [(lo,".36",".50",".991"),(far,".316",".50",".992"),
                   (far,".241",".32",".992")]:
    u = F(z)*F(sine)-F(".001")-F(L)**2/2
    check(u>0 and 16*u*u > F(".5")+1/(4*h))
for z,c in [(".316","1.80"),(".241","2")]:
    check(F(".75")**2*(1-F(z)**2) > (F(c)/far+F(z))**2)
check(hi*(F(".75")-F(".36"))<1)
check(F(".8")**2*(1-F(".36")**2) > (F(".53")+F(".6")*F(".36"))**2)
check(max(F(".50")/F(".53"),F(".50")*(1+1/lo)) < F(".991"))
check(F(".8")**2*(1-(F("1.6")/F("4.71"))**2) > (F(".5")+F(".96")/F("4.71"))**2)
print("rational bounds on both bands, edge signs, slopes and markers passed")

def col(v,t):
    a,b=1,0
    for y in v:
        h=cmath.sqrt((.8*t)**2+(y-.6*t)**2)
        d=cmath.cos(h/len(v))
        k=-1j*cmath.sin(h/len(v))/h
        a,b=d*a+k*((y-.6*t)*a+.8*t*b), d*b+k*(.8*t*a-(y-.6*t)*b)
    return a,b

count=sym=0
for v in itertools.product([1,1.25,1.5,1.75,2],repeat=5):
    if sum(abs(a-b) for a,b in zip(v,v[1:]))>1: continue
    count+=1
    for t in [-4.,.45,1.5,2.2,11,2+1j]:
        a,b=col(v,t)
        check(abs(a-col(v[::-1],t)[0]) < 1e-12)
        check(abs(b+col(v[::-1],t.conjugate())[1].conjugate()) < 1e-12)
    if v!=v[::-1]: continue
    sym+=1
    c=sum(v)/len(v)
    for j in range(1,12):
        h=(j+.5)*cmath.pi
        for sign in [-1,1]:
            t=.6*c+sign*(h*h-.64*c*c)**.5
            f=1j*col(v,t)[1]
            check(abs(f.imag)<1e-12 and sign*(-1)**j*f.real>0)
print("reversal checks on",count,"five-cell profiles")
print("both signs at 11 pairs of markers on",sym,"symmetric profiles")
