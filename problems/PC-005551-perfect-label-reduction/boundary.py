from fractions import Fraction as F
if not __debug__: raise SystemExit("enable assertions")
v=F(2,5)
for i in range(1,100):
    p=F(i,100)
    a=p*(1-v)/4
    c=p*v/2
    # Partial transpose on the span of 00 and 11.
    assert a-c == -p/20 < 0
    t=p*(1-p)/4
    assert a*(1-p) >= t*t > 0
    w=a+1-p
    assert w*w+4*t*t>w*w
    assert a==3*p/20
print("99 exact NPT, positivity, and strict witness tests passed")
