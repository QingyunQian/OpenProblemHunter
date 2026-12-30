import numpy as np
def simulate(H,L,B,M,N,tm=2400,dt=1,rc=25,E0=.8):
    # m, g/m3, cm^-3, microgram/m3, counts/m3, s, s, um
    H,L,B,M,N=np.broadcast_arrays(*map(np.asarray,(H,L,B,M,N)))
    rb=1e6*(3*L*1e-3/(4*np.pi*1000*1e6*B))**(1/3)
    rd=1e6*(3*M*1e-9/(4*np.pi*2160*N))**(1/3)
    assert rd.min()>1.
    def vt(r):
        return 1.2e-4*r*r/(1+(r/80)**1.5)
    def rate(r):
        # activated sea salt, kappa=1.2, Kelvin length .001 um, saturated environment
        cond=100/r*(1.2*rd**3/(r**3+.2*rd**3)-.001/r)
        eff=E0/(1+(rc/r)**6)
        return cond+eff*L*.25*(1+rb/r)**2*np.maximum(0,vt(r)-vt(rb))
    rain=np.zeros_like(rd)
    t=np.full_like(rd,np.inf)
    z=np.zeros_like(rd)
    r=rd*2.3
    for i in range(round(tm/dt)):
        mid=r+dt*rate(r)/2
        dz=np.minimum(np.maximum(H-z,0),vt(mid)*dt)
        rain+=dz*N*(4*np.pi/3)*1e-15*(mid**3-rd**3)*(mid>=40)
        t=np.where((mid>=40)&(dz>0)&np.isinf(t),(i+.5)*dt,t)
        z+=dz
        r+=np.where(z<H,dt*rate(mid),0.)
    return rain*1000,t,rd,rb,r # micron water equivalent
def sweep(H,L,B,dt,rc=25):
    N=np.array([500.,2000.,8000.,32000.])
    w=np.array([.9,1.,1.1])[:,None]
    q,t,r,_,_=simulate(H,L,B,w,N,dt=dt,rc=rc)
    ok=q.min(0)>0
    alpha=np.log(q[2,ok]/q[0,ok])/np.log(1.1/.9)
    q2,_,_,_,_=simulate(H,L,B,1,N[:,None]*np.array([1/1.1,1,1/.9]),dt=dt,rc=rc)
    delta=np.log(q2[ok,2]/q2[ok,0])/np.log(1.1/.9)
    assert np.allclose(alpha+delta,1,atol=1.e-5)
    print(H,L,B,dt,rc,'dry',r[1].round(2),'Q',q[1].round(4),'T',t[1],'alpha',alpha.round(3),'beta',delta.round(3),flush=True)
for H,L,B in [(200,.3,100),(400,.6,100),(600,.8,50),(600,.8,200),(1000,1,50)]:
    for dx in [1.,.25]:sweep(H,L,B,dx)
for rc in [20.,30.]:sweep(600,.8,50,.25,rc)
for dt in [1.,.25,.125]:
    # 8000/m3 composed of fractions f,1-f with two mass-per-particle choices
    f=(1/8000-1/32000)/(1/2000-1/32000)
    wi=np.array([f,1-f])
    ni=wi*8000
    mi=ni/np.array([2000.,32000.])
    assert np.isclose(mi.sum(),1.)
    q,t,*_=simulate(600,.8,50,mi,ni,dt=dt)
    print('blend dt,M,N,Q,T',dt,mi,ni,q,t)
from scipy.optimize import linprog
for grid in [129,513]:
    z=np.linspace(1/32000,1/500,grid)
    q,_,*_ = simulate(600,.8,50,8000*z,8000,dt=.25)
    for sign in [1,-1]:
        a=linprog(sign*q,A_eq=np.stack([np.ones_like(z),8000*z]),b_eq=[1,1])
        assert a.success
        print('grid, endpoint (um), relative masses, weights',grid,sign*a.fun,8000*z[a.x>1e-6],a.x[a.x>1e-6])
