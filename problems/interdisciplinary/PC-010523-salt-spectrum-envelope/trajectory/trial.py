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
def report():
    for H,L,B in [(200,.3,100),(400,.6,100),(600,.8,50),(600,.8,200),(1000,1,50)]:
        N=np.array([500,2000,8000,32000])
        for M in [1,4,16]:
            q,t,d,_,_=simulate(H,L,B,M,N)
            print(H,L,B,M,'rain',q.round(3),'onset',t)
report()
