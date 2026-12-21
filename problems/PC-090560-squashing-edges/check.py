"""Arithmetic and integral cross-checks in nats. Requires Python 3.10+."""
import math
from decimal import Decimal as D, getcontext
getcontext().prec = 74
def floordata(c):
    r=(1-c*c).sqrt()
    u=c*c/(2*(1+r))
    ef=-u*u.ln()-(1-u)*(1-u).ln()
    g=c*c/(2*r)*((1+r)/c).ln()
    d=u/(1-u)
    sub=lambda x:x*x.ln()
    simple=(sub(d+1/d)-sub(d)-sub(1/d))/2
    a=c*c/4
    return [(ef-g)/a,(ef-simple)/a]
for j in (1,2,3,4,6,8,10):
    print('c=10^-'+str(j),[float(v) for v in floordata(10**D(-j))])
# Higher trace terms after the threshold compression, evaluated on the
# commuting two-signal example. Integrate on a log scale in the variable v.
def higher(c,steps):
    lam=c*c/4
    d=c*c/(1+math.sqrt(1-c*c))**2
    lo,hi=math.log(d*c/lam),-math.log(c)
    h=(hi-lo)/steps
    def value(x):
        v=math.exp(x)
        z=d/(d+lam*v)/((1+lam*v)*(1+d))
        return v*(-math.log1p(-z)-z)
    return h*math.fsum(value(lo+h*(j+.5)) for j in range(steps))
for c in (.01,.001,.0001,.00001,.000001):
    first=higher(c,5000)
    fine=higher(c,20000)
    assert abs(first-fine)<1e-6
    print('c',c,'retained tail /a',fine)
# Check the near-pure comparison on a log mesh. Constants in the proof
# only assert the bounds for sufficiently small epsilon.
for j in (30,60,90):
    eps=10.**(-j)
    t=eps**.1
    gain=.25*math.log(t*t/(32*eps))
    loss=.5*math.log1p(64/t**2)
    assert gain>loss
    print('epsilon',eps,'tangent margin at cutoff',gain-loss)
