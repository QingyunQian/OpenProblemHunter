"""Independent quadrature using only the Python standard library."""
from math import atanh, sqrt, sinh, cosh, log, sin, acosh, pi

def integral(f,end,n=4096):
    h=end/n
    return h/3*(f(0)+f(end)+sum((2 if i%2==0 else 4)*f(i*h) for i in range(1,n)))

def check(a,e):
    s=sqrt(1-a*a)
    def R(y):return sqrt(1+e*(y-1))
    def reg(v):
        y=s*cosh(v)
        return 1/((1+y)*(1+R(y)))
    # Radius, not geodesic arclength, is matched across the two slices.
    def diff(v):
        z=sinh(v)
        y=sqrt(z*z+s*s)
        u=cosh(v)
        return (a*a*((1-e)+e*y*u/(u+y)))/(y*(R(y)*u+R(u)*y))
    x=atanh(a)-a*e*integral(reg,42)
    V=integral(diff,42)
    q=sqrt(1-e)
    assert q*atanh(a)-1e-11 <= x <= atanh(a)+1e-11
    assert log(cosh(x))-1e-11 <= V <= q*log(cosh(x/q))+1e-11
    return x,V

print('eta a x direct_volume excess_over_meter upper_excess')
for e in [0.1,0.01,0.001,0.0001]:
    for a in [.25,.75,.98]:
        x,d=check(a,e)
        m=log(cosh(x))
        q=sqrt(1-e)
        print(' '.join('%.10g'%v for v in [e,a,x,d,d-m,q*log(cosh(x/q))-m]))
        xp,vp=check(a+1e-5,e)
        xm,vm=check(a-1e-5,e)
        assert abs((vp-vm)/(xp-xm)-a)<3e-8
for x in (.2,1.,2.5):
    for eps in (.01,.001,.0001):
        f=1+4*eps
        den=sin(2*pi*eps/f)
        val=acosh(cosh(x/f)/den)-acosh(1/den)
        print('meter', x, eps, 'difference from limit', '%.8g'%(val-log(cosh(x))))
        assert abs(val-log(cosh(x)))<12*eps
print('PASS')
