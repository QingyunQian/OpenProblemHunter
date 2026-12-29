"""SI outside the BO calculation. NumPy and SciPy."""
from math import pi, exp, sqrt, isclose
G, c, h, k = 6.67430e-11, 299792458., 6.62607015e-34, 1.380649e-23
hb, mp, a0, mu0, mup = h/(2*pi),1.672622e-27,5.291772e-11,1.25663706e-6,1.410607e-26
w=2*pi*c/28.22e-6
R=sqrt(3*hb/(mp/2*w))
Q=(mp/2)*R**2
# Sims & Hagstrom 2006, Table VI, Hartree. Spacing 0.1 bohr.
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.linalg import eigh_tridiagonal
V=-np.array([.12023034118,.52663875874,.76963542949,.92202746153,1.02005666636,
1.08364323996,1.12453971955,1.15005736774,1.16493524344,1.17234714904,
1.17447571422,1.17285507958,1.16858337337,1.16245872690,1.15506873761,
1.14685069703,1.13813295713,1.12916383610,1.12013211685,1.11118176520,
1.10242260601,1.09393812995,1.08579123739,1.07802848418,1.07068323348,
1.06377800880,1.05732626887,1.05133377226,1.04579966143,1.04071736535,
1.03607539519,1.03185808485,1.02804630838,1.02461818841,1.02154979553,
1.01881582769,1.01639025295])
def nuclear(N,deg,end):
    mu=1836.15267343/2
    dr=(end-.4)/N
    x=.4+np.arange(1,N)*dr
    pot=make_interp_spline(np.arange(4,41)/10,V,k=deg)(x)
    t=.5/(mu*dr**2)
    def state(j):
        y,u=eigh_tridiagonal(pot+2*t+j*(j+1)/(2*mu*x**2),np.full(N-2,-t),select='i',select_range=(0,0))
        return y[0],abs(u[:,0])
    e0,f=state(0)
    e2,g=state(2)
    integral=f@(x**2*g)
    print('grid degree end integral overlap gap/cm',N,deg,end,integral,f@g,(e2-e0)*219474.63137)
    return integral
results=[nuclear(*t) for t in [(1800,3,4.),(1800,5,4.),(3000,5,3.4),(3600,5,4.),(7200,5,4.)]]
assert max(results)-min(results)<.001
Irigid=Q
Q=(mp/2)*a0**2*results[-1]
print('R^2 in bohr^2, I SI, correction',results[-1],Q,(Q/Irigid)**2)
A=2.94e-11
Ag=(2*G*w**5/(5*hb*c**5))*Q**2*2/15
assert isclose(Ag,(12/25)*G*hb*w**3/c**5*(Q/Irigid)**2)
a=4*pi*2.04*a0**3 # Delta alpha/epsilon0
A2=a**2*w**7*2/15/(5040*pi**3*c**6)
npts=4000
val=sum((i/npts)**3*(1-i/npts)**3 for i in range(npts))/npts
assert abs(val*140-1)<1e-11
w21=2*w/3
Am=mu0*mup**2*w21**3/(2*pi*hb*c**3)*(w21*R/(2*c))**2*16/15
print('w, R, T20',w,R,hb*w/k)
print('grav, E2, 2E1, M2, ratio',Ag,A,A2,Am,Ag/A)
print('2E1 sensitivity',*[A2*(x/2.04)**2 for x in (1,4)])
N=1.98847e30/(2*mp)
pc=3.085678e16
d=100*pc
r=(3*N/(4*pi*1e8))**(1/3)
print('radius pc, max line-centre optical depth estimate',
      r/pc, 5*A*(2*pi*c/w)**3*(2*r*1e8)/(8*pi*1000))
nb=1/(exp(hb*w/k/2.725)-1)
print('CMB occupation, all-excited rate and W',nb,N*Ag,N*hb*w*Ag)
for C in (1e-12,1e-10,1e-8):
    P=5*(C*exp(-hb*w/k/100)+A*nb)
    B=P+C+A*(1+nb)+A2+Am+1e-14
    eta=P/B
    L=N*eta*hb*w*Ag
    flux=N*eta*A/(4*pi*d**2)
    count=flux*10*31557600
    signal=Ag/(B+Ag)
    print('C, P, tau, x2, gravitons/s, W, photons/m2/s, shot, signal',
          C,P,1/B,eta,N*eta*Ag,L,flux,1/sqrt(count),signal)
    assert 0<signal<Ag/A and signal*sqrt(count)<1e-27
print('photons needed even without collisions', (A/Ag)**2)
