"""Exact two-size inversion and rigorous length brackets."""
from fractions import Fraction as F
from math import factorial

def mul(u,v):
    a=[F(0)]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):a[i+j]+=x*y
    return a
def integral(p,k,l,h):
    return sum(x*F(h**(i+k+1)-l**(i+k+1),i+k+1) for i,x in enumerate(p))

def bracket(lam,k):
    out=0
    for l,h in ((0,2),(2,6)):
        j=[F(0)]*4
        for a,w in zip((1,3),lam):
            if l>=2*a:continue
            j[0]+=w
            j[1]-=w*F(3,4*a)
            j[3]+=w*F(1,16*a**3)
        p=[F(1)]
        for m in range(1,19):
            p=mul(p,j)
            out+=integral(p,k,l,h)/factorial(m)
    return out,out+F(3,factorial(19))*integral([1],k,0,6)

def pore(R,d,weights):
    return sum(w*max(0,1-F(a,R))**d for a,w in zip((1,3),weights))

for p,lower in ((F(1),1289),(F(1,100),715)):
    mu=[F(1,2)]*2
    lam=[mu[0],mu[1]*p]
    # Divide H2 by the volume factor 4*pi/3.
    for weights in (mu,[lam[0],27*lam[1]]):
        a=pore(2,3,weights)*8
        b=(pore(4,3,weights)-a*F(3,4)**3)*64
        assert [a,b]==weights
        for R in (3,5,8):
            assert pore(R,2,[a,b])==pore(R,2,weights)
        print("recovered weights",str(a),str(b))
    l2,h2=bracket(lam,2)
    l4,h4=bracket(lam,4)
    assert F(lower,1000)**2<l4/(6*h2)<=h4/(6*l2)<F(lower+1,1000)**2
    print("p(3) =",str(p),"certified xi between",lower/1000,"and",(lower+1)/1000)
