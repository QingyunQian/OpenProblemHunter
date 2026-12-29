"""Finite-beta sausage mode. SI, exp(i k z - i omega t), angular rates per second."""
from math import pi,sqrt,exp
from scipy.constants import proton_mass as mp,k as kb
from scipy.optimize import root,brentq
from scipy.special import jv,kv,hankel1,jn_zeros
import numpy as np

k=pi/30.e6
gamma=5/3
T=1.e7
Te=2.e6
n0=5.4e16
j0=jn_zeros(0,1)[0]

def solve(va=250.e3,R=3.5e6,X=60.,a=1.,b=0.,c=-.5,n=n0,
          vfac=1.,kfac=1.,lfac=1.,leak=False,loss=3.e-36):
    ve=sqrt(X*(va**2+4*kb*T/mp)-4*kb*Te/mp)
    ct2=2*kb*T/mp
    cs2=gamma*ct2
    def coeff(w):
        p=2*n*kb*T
        rad=lfac*(gamma-1)*n*n*loss/p
        conduct=kfac*(gamma-1)*1.e-11*T**3.5*k*k/p
        q=1j*w*vfac*1.e-17*T**2.5/(3*mp*n)
        A=(a-2)*rad
        B=(b-c)*rad-conduct
        G=ct2*(1j*gamma*w+B-A)/(1j*w+B)
        return G+va**2-q+(G+2*q)**2*k*k/(w*w-k*k*(G-4*q))
    def det(w,detail=False):
        di=w*w-(k*va)**2
        de=w*w-(k*ve)**2
        cs=2*kb*Te*gamma/mp
        mi=R*np.sqrt(di/coeff(w)+0j)
        me2=R**2*de/(ve**2+cs+cs**2*k*k/(w*w-k*k*cs))
        if leak:
            me=np.sqrt(me2+0j)
            d=-me*hankel1(1,me)/hankel1(0,me)
        else:
            me=np.sqrt(-me2+0j)
            d=-me*kv(1,me)/kv(0,me)
        z=-mi*jv(1,mi)*de/X-jv(0,mi)*d*di
        return (mi,me,z) if detail else z
    K=(j0/R)**2+k*k
    guess=sqrt(.5*((va**2+cs2)*K+sqrt(((va**2+cs2)*K)**2-4*va**2*cs2*K*k*k)))
    def fn(v):
        d=det(v[0]+1j*v[1])
        return [d.real,d.imag]
    sol=root(fn,[guess,-.0005],tol=1.e-11)
    w=complex(*sol.x)
    mi,me,z=det(w,True)
    assert abs(z)<1.e-9 and 2.2<mi.real<3.75 and (w.real>k*ve)==leak,(w,ve,mi,me,z)
    return np.array([2*pi/w.real,w.imag,exp(w.imag*960),mi.real,ve/1e3,abs(z)])

print('Adiabatic trapped bound s and minimum radius at P=25 s')
s2=2*gamma*kb*T/mp
print('%.4f %.4f Mm'%(2*pi/sqrt(s2*(k*k+(j0/3.5e6)**2)),j0/sqrt((2*pi/25)**2/s2-k*k)/1e6))
def row(tag,**kw):
    ans=solve(**kw)
    print('%-18s P=%.4f Im=%+.7f ratio=%.4f mR=%.5f Ve=%.2f residual=%.1e'%((tag,)+tuple(ans)))
row('ideal',lfac=0,vfac=0,kfac=0)
row('conduction',lfac=0,vfac=0)
row('viscosity',lfac=0,kfac=0)
row('no misbalance',lfac=0)
laws={'constant volume':(0.,0.),'constant mass':(1.,0.),'Ohmic':(1.,1.),'conversion':(7/6,7/6),'anomalous':(.5,-.5)}
for name,(a,b) in laws.items():
    row(name,a=a,b=b)
row('contrast 42',X=42.)
row('outgoing',va=2.e6,X=42.,leak=True)
row('outgoing ideal',va=2.e6,X=42.,leak=True,vfac=0,kfac=0,lfac=0)
for X in (60.,100.):
    R=brentq(lambda r:solve(R=r,X=X)[0]-25,4.e6,8.e6)
    print('Matched radius %.5f Mm, X=%d'%(R/1.e6,X))
    row('matched',R=R,X=X)
    for f in (1,3,6):
        n=f*n0
        gain=lambda a:solve(a=a,b=0.,R=R,n=n,X=X)[1]
        z=brentq(gain,0.,100.)
        print('n/nmin=%d marginal density exponent %.5f'%(f,z))
    for c in (-.5,.5):
        rates=np.array([solve(a=a,b=b,c=c,R=R,n=f*n0,X=X)[1]
              for a,b in laws.values() for f in (1,2,3,4,5,6)])
        print('loss slope %+.1f, rates %.7f ... %.7f'%(c,rates.min(),rates.max()))
    if X==60.:
        for lf,kf,vf in [(1.,1.,1.),(2.,1.,1.),(1.,.3,.3)]:
            def fun(f):
                return solve(a=7/6,b=7/6,c=-.5,R=R,n=f*n0,X=X,
                            lfac=lf,kfac=kf,vfac=vf)[1]
            f=brentq(fun,1.,30.)
            print('conversion law, loss/kappa/viscosity factors',lf,kf,vf,
                  'threshold n/nmin=%.5f'%f)
            row('threshold',R=R,X=X,a=7/6,b=7/6,c=-.5,n=f*n0,lfac=lf,kfac=kf,vfac=vf)
