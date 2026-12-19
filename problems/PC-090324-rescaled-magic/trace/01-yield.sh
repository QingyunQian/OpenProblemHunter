cat > check.py <<'PY'
"""Exact probability and outward log bounds. Use powers of two for range reduction."""
from fractions import Fraction as F
from itertools import product
def lr(x):
    t=(x-1)/(x+1)
    assert 0<=t<=F(1,3)
    b=2*sum(t**i/i for i in range(1,39,2))
    return b,b+2*t**39/(39*(1-t*t))
def logbounds(x):
    n=0
    while x>=2:x/=2;n+=1
    return [a+n*b for a,b in zip(lr(x),lr(F(2)))]
for den in (1000,200,100,80,70,60,50):
    p=F(1,den);u=1-2*p;s=(1+u**8)/2
    e=(1-u**4)**2/(4*s)
    tot=err=0
    for v in product((0,1),repeat=8):
        k=sum(v)
        if k%2:continue
        w=p**k*(1-p)**(8-k)
        tot+=w;err+=w*(sum(v[4:])%2)
    assert tot==s and err==s*e
    h=e*logbounds(1/e)[1]+(1-e)*logbounds(1/(1-e))[1]
    delta=42*h/logbounds(F(4095))[0]
    R=s/42*max(0,(58-189*delta)/131)
    prev=s/42*max(0,(58-378*(1-(1-e)**42))/131)
    if den==100:assert R>F(76,10000)
    print("p=1/",den," lower floor x 1e10",int(R*10**10),"previous",float(prev))

PY
python3 -IB check.py
