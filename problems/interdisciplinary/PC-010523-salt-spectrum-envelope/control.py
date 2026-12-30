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

for t in [1800,2100,2400,2700,3000,3300,3600,4800]:
  M=np.array([1.,.9,1.1,1.,1.,6,6,6])
  N=1e6*np.array([.008,.008,.008,.0072,.0088,.18,.22,.56])
  for dt in (.5,.25):
    y,tt,rd,_,_=simulate(600,.8,50,M,N,tm=t,dt=dt)
    def e(i,j):return np.log(y[i]/y[j])/np.log(1.1/.9) if min(y[i],y[j])>0 else np.nan
    print(t,dt,"base EM EN dense",*(round(x,5) for x in [y[0],e(2,1),e(4,3),*y[5:]]))
print("dry radius",rd,"onset",tt)
