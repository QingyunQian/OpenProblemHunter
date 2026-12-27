"""Exact spot checks for the corner scaling and image formulas."""
from fractions import Fraction as F
from itertools import product

count=0
for ratio,h in product((F(j,8) for j in range(1,9)),(F(j,16) for j in range(-16,17))):
    ell=ratio
    a,b=ell*(1+h)/2,ell*(1-h)/2
    q=ell**2*(1+h*h)/4
    c=ell**2*h/2
    assert c+q==a*a and c-q==-b*b
    assert q>=F(1,256) and 1-ell<=F(7,8)
    if abs(h)<=F(1,32):
        assert abs(c/q)<=F(1,16)
    for arm in (a,b):
        if not arm:
            continue
        for j in range(17):
            r=arm*j/16
            assert arm-r >= ((arm**2-r**2)/q)/512
    count+=1
for i,j in product(range(1,20),repeat=2):
    x,y=F(i,20),F(j,20)
    assert (x-y)**2*(x+y)**2==(x*x-y*y)**2
    w=(x*x-y*y)/(x*x+y*y)
    assert 1-w*w==(2*x*y/(x*x+y*y))**2
print(count,"signed interval maps and 361 image identities checked exactly.")
print("The kernel estimates and uniform small-length conclusion require the proof.")
