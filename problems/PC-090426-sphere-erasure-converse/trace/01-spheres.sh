cat > check.py <<'PY'
"""Exact sphere autocorrelations and transform checks, plus illustrative exponents."""
from fractions import Fraction as F
from math import comb,log
def C(n,k):return comb(n,k) if n>=k>=0 else 0
def D(x,p):return x*log(x/p)+(1-x)*log((1-x)/(1-p))
for n in range(8,129):
    t=n//8
    V=C(n,t)*3**t
    prev=None
    for i in range(2*t+1):
        H=sum((-1)**j*3**(t-j)*C(i,j)*C(n-i,t-j) for j in range(t+1))
        autoc=sum(C(i,j)*C(i-j,j)*2**(i-2*j)*C(n-i,t-i+j)*3**max(0,t-i+j) for j in range(i//2+1))
        if prev is not None:assert 25*H>=18*prev
        assert autoc*V<=H**2
        prev=H
print("sphere comparisons n=8..128 passed")
assert 1-F(4,8)/F(9,4)-F(1,9)*(F(25,18)-1)>F(18,25)
s=F(1,4)
assert F(7,8)*s+F(1,8)*(2+1/s)/3<F(18,25)**2
for r in (.3,.5,.8):
    lo,hi=0.,.125
    for _ in range(70):
        m=(lo+hi)/2
        if -m*log(m/3)-(1-m)*log(1-m)>(1-r)*log(2):hi=m
        else:lo=m
    p=.001
    print("r",r,"p",p,"GV",hi,"old",D((1-r)/2,p),"new",(1-r)*log(2)+D(2*hi,p))

PY
python3 -IB check.py
