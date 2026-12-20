"""Inertial oscillator, independent time stepping with frequency events."""
from verify import cases, c, pi, m, np
from scipy.integrate import solve_ivp
for label in ('B1','Q1'):
    r,rq=cases[label]
    w=2*pi*r
    def g(f):
        return (96./5.)*pi**(8/3)*(.25**(.6)*2*m)**(5/3)*f**(11/3)
    def force(f):
        return (.3*pi)**.5*rq/c*(pi*f)**2/2
    unit=force(r)/(2*w*g(r)**.5)
    def rhs(t,v):
        f,ph,x,y,dx,dy,dt,ps=v
        F=force(f)/unit
        C,S=np.cos(ph),np.sin(ph)
        # -2 Im(a* da/dt) times 2 m, per star
        tor=8*m*unit**2*F*(x*S+y*C)
        J=.25*(2*m)**(5/3)/(pi*f)**(1/3)
        d=3*f*tor/J
        return [g(f)+d,2*pi*f,dx,dy,-w*w*x+F*C,-w*w*y-F*S,-d/g(f),2*pi*dt*(g(f)+d)]
    lo=60.
    def seed(e):
        d=2*pi*lo-e*w
        z=-e*force(lo)/(unit*2*w*d)
        return z*(1-1j*(2/lo-2*pi/d)*g(lo)/d)
    a=seed(1)+seed(-1)
    da=-1j*w*(seed(1)-seed(-1))
    def event(t,v):
        return v[0]-1300
    event.terminal=True
    res=solve_ivp(rhs,(0.,10.),[lo,0,a.real,a.imag,da.real,da.imag,0.,0.],
        method='DOP853',rtol=2e-11,atol=[1e-11,1e-11,1e-12,1e-12,1e-9,1e-9,1e-16,1e-15],events=event)
    assert res.status==1
    t=res.y[6,-1]
    psi=res.y[7,-1]
    old=np.loadtxt(label+'.tsv')[-1]
    print(label,res.nfev,t,psi,'errors',abs(t-old[3]),abs(psi-old[4]))
    assert abs(psi-old[4])<1.e-6 and abs(t-old[3])<1.e-9
