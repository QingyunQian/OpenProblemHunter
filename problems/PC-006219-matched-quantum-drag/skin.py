"""TM transfer across the gap in units c = epsilon0 = mu0 = 1."""
import math,cmath
def field(x,y,u,a,plasma,damp):
    sigma=plasma**2/damp
    q0=u**3/(sigma*a*a)
    q=q0*x
    omega=1j*q*u*y
    kappa=math.hypot(q,omega.imag)
    def metal(speed):
        g=1/math.sqrt(1-speed**2)
        O=g*(omega-speed*q)
        k=g*(q-speed*omega)
        eps=1-plasma**2/(O*(O+1j*damp))
        decay=cmath.sqrt(k*k-eps*O*O)
        assert decay.real>0
        return decay/eps/kappa
    # E and scaled transverse H at z=0, then at z=a.
    E,H=metal(u),1
    c,s=math.cosh(kappa*a),math.sinh(kappa*a)
    E,H=c*E+s*H,s*E+c*H
    boundary=(E+metal(-u)*H)/(a*q0*math.sqrt(x))
    assert abs(boundary.imag)<1e-12
    return boundary.real
def zero(f,lo,hi):
    assert f(lo)<0<f(hi)
    for _ in range(58):
        mid=(lo+hi)*.5
        if f(mid)>0:hi=mid
        else:lo=mid
    return (lo+hi)/2
def test(u,a,plasma,damp):
    F=lambda x,y:field(x,y,u,a,plasma,damp)
    xc=zero(lambda x:F(x,0),.05,3.)
    def gain(x):
        return x*zero(lambda y:F(x,y),0.,.8)
    # Coarse global search over the positive scaled interval, then refine.
    step=xc/160
    i=max(range(1,160),key=lambda j:gain(j*step))
    lo,hi=step*(i-1),step*(i+1)
    for _ in range(42):
        l=(2*lo+hi)/3
        r=(lo+2*hi)/3
        if gain(l)<gain(r):lo=l
        else:hi=r
    x=(lo+hi)/2
    peak=gain(x)
    print('%.4g %.3f %.3f %.3f   %.7f %.7f %.7f'%(u,a,plasma,damp,xc,x,peak))
    if u<=.0001:
        assert abs(xc-2)<1.e-5
        assert abs(x-108/24**1.5)<1.e-5
        assert abs(peak-3/16)<1.e-5
for g in [(1.,1.,1.),(.4,1.5,.25),(1.8,.5,.8)]:
    for u in [.05,.01,.001,.0001]:test(u,*g)
