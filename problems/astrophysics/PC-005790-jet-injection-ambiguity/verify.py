"""PC-5790. Cgs units, dimensionless radii. All inputs below are synthetic."""
import numpy as np
from scipy.integrate import quad
from scipy.special import kv
a=.85
c0=(.40*np.sqrt(1-a*a)-(1-a))/a
cbar=a*a*c0+1-a*a
eta=.2
K0=20.
B0=.1
R=.01*3.085677581e18
L=10*R
g1,g2=50.,1500.
me=9.10938e-28
cl=2.99792458e10
A=6.65246e-25/(6*np.pi*me*cl)
P0=me*cl**2*A*B0**2*K0*np.log(g2/g1)
V=np.pi*R**2*L
beta=.58
theta=np.deg2rad(23.)
D=np.sqrt(1-beta**2)/(1-beta*np.cos(theta))
print('C_core Cmean cooling_share',c0,cbar,(1-a*a)/cbar)
print('delta beta_app max_mfp/R',D,beta*np.sin(theta)/(1-beta*np.cos(theta)),
      3*eta*A*B0**2*R*g2/cl)
print('P_unit erg/s/cm3, P_total erg/s',P0,P0*V*cbar)

def profile(r,f):
    inner=(r<=a)
    q0,q1=cbar*(1-f)/a**2,cbar*f/(1-a*a)
    d0,d1=(q0-c0)/eta,(q1-1)/eta
    h=2-d0*np.minimum(r,a)**2/4
    x=np.maximum(r,a)
    h-=d1*((x*x-a*a)/4-np.log(x/a)/2)
    grad=np.where(inner,-d0*r/2,-d1*(x-1/x)/2)
    B=B0*np.sqrt(np.where(inner,c0,1.)/h)
    return h,B,grad,np.where(inner,q0,q1)

r=np.linspace(0,1,2001)
for f in (0.,.8,1.):
    h,b,grad,q=profile(r,f)
    assert h.min()>0 and abs(grad[-1])<1.e-12
    print('fraction hmin hmax Bmin Bmax Pin Pout',f,h.min(),h.max(),b.min(),b.max(),P0*q[0],P0*q[-1])
    print('outward power crossing interface',-2*a*eta*grad[1700]*V*P0)
    # Integrate radial flux balance on every control volume.
    edges=np.linspace(0,1,121)
    he,be,ge,qe=profile(edges,f)
    mid=.5*(edges[1:]+edges[:-1])
    rec=np.where(mid<a,c0,1.)-2*eta*np.diff(edges*ge)/np.diff(edges**2)
    assert np.max(abs(rec-profile(mid,f)[3]))<1.e-10
    # Independent synchrotron polarized kernel G(y) = y K_{2/3}(y).
    vals=[]
    for x in (.2,.92):
        h,b,*_=profile(np.array(x),f)
        g=1/np.sqrt(b/B0)
        def emiss(gamma):
            y=86.e9/(4.198e6*b*D**2*np.sin(theta)*gamma**2)
            return b*h*gamma**-3*y*kv(2/3,y)
        vals.append(quad(emiss,10*g,12000*g,epsabs=1.e-22,epsrel=1.e-10)[0])
    if f==0: ref=np.array(vals)
    assert np.max(abs(np.array(vals)/ref-1))<1.e-10
    print('polarized kernel at .2R and .92R',*vals)

# Synthetic transverse profile in the power-law interior, thin cylinder.
n=120
ed=np.linspace(0,1,n+1)
r=.5*(ed[1:]+ed[:-1])
y=np.linspace(-1.3,1.3,131)
P=2*np.diff(np.sqrt(np.maximum(0.,ed[None,:]**2-y[:,None]**2)),axis=1)
G=np.exp(-.5*((y[:,None]-y[None,:])/.05)**2)
G/=G.sum(1,keepdims=True)
W=G@P
I=W@np.where(r<a,c0,1.)
print('central/peak after beam',I[len(I)//2]/I.max())
# Additional weak external-Compton channel proportional to h, fixed seed bath.
m0=W@profile(r,0.)[0]
m1=W@profile(r,1.)[0]
u=m1-m0
# Unknown additive constant in h gives a nuisance cylinder template
Z=W@np.ones(n)
up=u-Z*(Z@u)/(Z@Z)
data=W@profile(r,.8)[0]
assert np.max(abs(data-(m0+.8*u)))<1.e-11
s=.01*data.max()
err=s/np.linalg.norm(up)
fit=lambda obs:(up@(obs-m0))/(up@up)
print('external tracer sigma fit stderr',s,fit(data),err)
rng=np.random.default_rng(5790)
trials=np.array([fit(data+s*rng.standard_normal(len(y))) for _ in range(2000)])
print('noisy fits mean std',np.mean(trials),np.std(trials))
assert abs(np.std(trials)/err-1)<.08
print('PASS')
