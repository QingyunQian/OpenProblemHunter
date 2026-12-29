"""Two-band, zero-dimensional coronal strand. cgs lengths, times and energies."""
import numpy as np
from scipy.integrate import solve_ivp

k=1.380649e-16
kev=1.602176634e-9
kb=k/kev
mp=1.67262e-24
kappa=9.2e-7
length=4.e9
E=np.array([.7,3.])
width=.1
def response(T):
    return np.sqrt(T)*np.exp(-E/(kb*T))*(-np.expm1(-width/(kb*T)))
def sensitivity(T):
    z=width/(kb*T)
    return .5+E/(kb*T)-z/np.expm1(z)
def run(n0,T0,eta):
    def rates(n,T):
        D=(2/7)*kappa*T**3.5/length**2
        rad=1e-22*(T/1.e7)**(-.5)*n*n
        u=eta*D/(5*k*n*T)
        c=D/(3*k*n*T)
        v=u+((1-eta)*D+rad)/(3*k*n*T)
        return u,v,c
    I0=n0*n0*response(T0)
    def rhs(t,y):
        n,T=np.exp(y[:2])
        a,b,_=rates(n,T)
        signal=n*n*response(T)/I0
        return np.r_[a,-b,2*signal*a,-signal*b*sensitivity(T)]
    def stop(t,y):
        return y[1]-np.log(.8*T0)
    stop.terminal=True
    sol=solve_ivp(rhs,[0,5000],np.r_[np.log([n0,T0]),np.zeros(4)],
            events=stop,rtol=1e-11,atol=1.e-13,dense_output=True)
    assert sol.status==1
    z=sol.sol(np.linspace(0,sol.t[-1],501))
    n,T=np.exp(z[:2])
    a,b,c=rates(n,T)
    m=np.array([sensitivity(u) for u in T])*((b/a)[:,None]/2)
    I=n[:,None]**2*np.array([response(u) for u in T])
    That=(E[1]-E[0])/(kb*np.log(I[:,0]/I[:,1]))
    nhat=np.sqrt(I[:,0]/np.array([response(u)[0] for u in That]))
    assert abs(That/T-1).max()<1.e-12 and abs(nhat/n-1).max()<1.e-12
    assert np.max(abs((I/I0-1).T-z[2:4]-z[4:]))<1.e-8
    speed=length*a
    cs=np.sqrt((5/3)*2*k*T/mp)
    print("n0/1e9=%.2f T0/MK=%.2f eta=%.2f time=%.4f s n/n0=%.5f"%
          (n0/1e9,T0/1e6,eta,sol.t[-1],n[-1]/n0))
    print("start times density, conduction, T (s): %.2f %.2f %.2f   max Mach %.4f"%
          (1/a[0],1/c[0],1/b[0],np.max(speed/cs)))
    for i in range(2):
        print("band %.1f: density %+.6f, T %+.6f, total %+.6f, ratio %.4f to %.4f"%
            (E[i],z[2+i,-1],z[4+i,-1],I[-1,i]/I0[i]-1,min(m[:,i]),max(m[:,i])))
for n,T,e in ((5e9,1.e7,.9),(7e9,1.15e7,.85),(6e9,1.05e7,.95)):
    run(n,T,e)
print("Two-band inversion residual <1e-12, budget residual <1e-8")
