import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.constants import e,c,hbar,k,atomic_mass
met=e/(hbar*c)
omega=2*np.pi/(1.064e-6*met)
B=2.5*195.
lam=.0024
p0=2.e-6 # Pa
edge=.12
length=.82
flat=length-.75*edge
thermal=300.
rho0=p0/(k*thermal)*28*atomic_mass*c**2/e/met**3
limit=(12+1.96*17+2.5)*1.e-23
def pred(Mgev,Mmgev,n=1,gas=1.,ret=10):
    A=rho0*gas/(Mmgev*1.e9)
    phi=(n*lam**(4+n)/A)**(1/(n+1))
    m2=(n+1)*A/phi
    p=(n+2)/(n+1)
    b=B*B/(2*Mgev*1.e9*A)
    q=m2*met/(2*omega)
    g=B*met/(2*Mgev*1.e9)
    def j(f):return f*f/(1+b*f*f)**p
    length_eff=flat*j(1)+2*edge*quad(lambda x:j(np.sin(x*np.pi/2)**2),0,1)[0]
    phase=g*g/q*length_eff
    # Bound end-to-end conversion by two integrations by parts
    a=g/q
    residual=a/(q*edge)*(2*np.pi+12*p*b*np.pi**2/4)
    err=4*a*a
    echo=(6+16*ret)*residual**2
    index=phase/(omega*met*length)
    frac=(4*err+echo)*2/phase
    rot=(2+6+16*ret)*residual**2
    if b>.05 or not q*edge>20:raise ArithmeticError
    return np.sqrt(m2),b,q,phase/2,index,frac,rot
print('omega, rho, cut',omega,rho0,limit)
for n,Mm in [(1,400.),(1,800.),(2,400.)]:
    for gas in [.5,1.,2.]:
        mass,b,q,psi,dn,frac,rot=pred(5e5,Mm,n,gas)
        def safe(x):
            vals=pred(x,Mm,n,gas)
            return vals[4]*(1-vals[5])/limit-1
        print(n,Mm,gas,'m b q psi dn frac rot',mass,b,q,psi,dn,frac,rot,
          'M upper edge',brentq(safe,5.e4,2.e7))
