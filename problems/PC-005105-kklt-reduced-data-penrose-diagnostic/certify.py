"""Rational interval certificate for the two-instanton construction, Python 3.
Run with assertions enabled. The decimal displays are outward enclosures.
"""
from fractions import Fraction as F
from math import isqrt
if not __debug__:
    raise SystemExit("Enable assertions")
D = 10**44

def floor(x):
    return x.numerator // x.denominator

def box(x):
    return x if isinstance(x, I) else I(x)

class I:
    def __init__(self, x, y=None):
        self.l = F(floor(F(x)*D), D)
        self.u = F(-floor(-F(x if y is None else y)*D), D)
        assert self.l <= self.u
    def __add__(self, other):
        b = box(other)
        return I(self.l+b.l, self.u+b.u)
    __radd__ = __add__
    def __neg__(self):
        return I(-self.u, -self.l)
    def __sub__(self, other):
        return self+(-box(other))
    def __rsub__(self, other):
        return box(other)+(-self)
    def __mul__(self, other):
        b = box(other)
        v = [x*y for x in (self.l,self.u) for y in (b.l,b.u)]
        return I(min(v),max(v))
    __rmul__ = __mul__
    def __truediv__(self, other):
        b = box(other)
        assert b.l*b.u > 0
        return self*I(1/b.u,1/b.l)
    def __rtruediv__(self, other):
        return box(other)/self
    def __pow__(self, n):
        assert isinstance(n,int) and n >= 0
        t = I(1)
        for _ in range(n):
            t *= self
        return t
    def show(self, digits=13):
        def decimal(m):
            a,b = divmod(abs(m),10**digits)
            return ("-" if m < 0 else "")+str(a)+"."+str(b).zfill(digits)
        return "["+decimal(floor(self.l*10**digits))+", "+decimal(-floor(-self.u*10**digits))+"]"

def atan_inv(n):
    # Consecutive bounds from the alternating series
    s = sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(40))
    return I(s,s+F(1,81*n**81))

k = 32*atan_inv(5)-8*atan_inv(239)
def exp_neg(x):
    assert 0 < x.l <= x.u < 8
    s = z = I(1)
    for j in range(1,97):
        z = z*x/j
        s += z
    # Subsequent term ratios after the first omitted term are at most 8/98.
    return 1/I(s.l,(s+(z*x/97)*98/90).u)

def case(A, left, right, c, family=False):
    d,a,l,r,c = map(I,("0.98","0.985",left,right,c))
    t0 = exp_neg(k*d)
    a0 = box(A).l
    r0 = -t0*(2*k*d+3)/3
    r1 = t0**2*(4*k*d+3)/3
    W0 = r0+r1*A
    def raw(x):
        t = exp_neg(k*x)
        w = W0+t-A*t**2
        p = k*(-t+2*A*t**2)
        q = k**2*(t-4*A*t**2)
        h = k**3*(-t+8*A*t**2)
        # N is affine in A. Keep cancellation of the A-dependent terms.
        n0 = x*k*t+3*(r0+t)/2
        n1 = -2*x*k*t**2+3*(r1-t**2)/2
        N = n0+a0*n1+(A-a0)*n1
        return t,w,p,q,h,N
    t,w,p,q,h,N = raw(a)
    assert (1-2*A*t0).l>0 and raw(d)[1].u<0
    assert (-I("0.5")-k*d+A*t0*(1+4*k*d)).l>0 and (4*k*d-3).l>0
    assert d.u<a.l<c.l<l.l<r.l
    assert raw(l)[5].l>0 and raw(r)[5].u<0 and N.l>0
    # V_F, sigma and u derivatives at u=0
    v = p**2/(6*a)-w*p/(2*a**2)
    dv = -N*(a*q-2*p)/(3*a**3)
    ddv = ((q**2+p*h)/(3*a)-(13*p*q+3*w*h)/(6*a**2)
           +(7*p**2+6*w*q)/(3*a**3)-3*w*p/a**4)
    uu = (q**2-p*h)/(3*a)-(p*q-w*h)/(2*a**2)
    Z = a**3*dv/2
    V = v+Z/a**2
    assert Z.l>0 and V.u<0
    L2 = -3/V
    ms = (ddv+6*Z/a**4)*2*a**2*L2/3
    mu = uu*2*a**2*L2/3
    assert min(ms.l,mu.l)>0
    def barrier(x):
        t,w,p,q,h,N = raw(x)
        return (w**2/(8*x**3)-Z/(3*x**2))*L2,N**2*L2/(18*x**3)
    H0,_ = barrier(d)
    Ha,Dstar = barrier(a)
    Hc,deficit = barrier(c)
    assert H0.l>0 and (Ha-Dstar-1).l<=0<=(Ha-Dstar-1).u
    eps = Dstar/2
    assert (Dstar-eps-I(1)/300**2).l>0
    if family:
        return [Z,V,ms,mu,H0,Dstar]
    assert (Hc-deficit).l>0
    margin = eps-deficit-(Hc-deficit)/300**3
    assert margin.l>0
    print("A",A,"c",c.show(5),"b in",I(l.l,r.u).show(5))
    for label,val in zip(["W0","Z","Va","m_sigma^2 L^2","m_u^2 L^2","H0^2 L^2",
                          "D* L^2","loss at c times L^2","plateau margin times L^2"],
                         [W0,Z,V,ms,mu,H0,Dstar,deficit,margin]):
        print(label,val.show())

case(147,"1.04360","1.04363","1.04350")
case(150,"1.05158","1.05160","1.05150")
case(160,"1.07863","1.07867","1.07850")

segments = [case(I(147+F(j,10),147+F(j+1,10)), "0.99","1.09","0.987",True)
            for j in range(130)]
print("All 130 closed subintervals certified")
for name, col in zip(["Z","Va","ms","mu","H0","D"],zip(*segments)):
    print(name,I(min(x.l for x in col),max(x.u for x in col)).show())

print("Conditional upper bounds for A_shape L^2, with 1e-6 subtracted from published R")
for label,m in zip("4b 4d 4f 4h 4i 4l 28a 37a 37b 37d".split(),
                   [1068360,1074204,1119323,1004091,1571822,1030763,1020226,1000688,1000680,1172654]):
    R = F(m-1,10**6)
    y = 10**10/R**3
    z = F(isqrt(floor(y))+1,10**5)
    assert z**2*R**3>1 and z<1
    print(label, I(z).show(5))
