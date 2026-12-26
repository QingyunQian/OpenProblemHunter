# SPDX-License-Identifier: Apache-2.0
from scipy.integrate import solve_ivp,simpson
from scipy.constants import c,hbar,k
from scipy.optimize import brentq
import numpy as np
R=1.e-7
M=300_000_000
w=2*np.pi*c/np.array([18.e-6,9.e-6])
q=hbar*w
g0=2*R**3*w**4*np.array([.12,.12])/(M*c**3)
b=1./np.expm1(q/(k*300))
rho=.8
mod=.15
pump=30.e-12/(M*q[1])
noise=.4e-21   # Assumed one-sided amplitude spectral density per sqrt(Hz).
# Agrenius et al. Eq. (S49) integrates over both signs of angular frequency.
# Convert the quoted photon floor using both the bandwidth and the side count.
quoted=.4e-21
floor=quoted*np.sqrt(4*np.pi)
assert np.isclose(floor**2/(4*np.pi*quoted**2),1,rtol=1e-14,atol=0)
print('one-sided ASD in zN/sqrt(Hz), independent target and converted reference',
      noise*1.e21,floor*1.e21)
print('base rates',g0,'bath',b,'pump',pump)
def f(x):return np.exp(1j*x)*(4/x**3-4j/x**2-2/x)/3
def df(x):return np.exp(1j*x)*(-12/x**4+12j/x**3+6/x**2-2j/x)/3
def reference(v):
    S=v[0]+2*v[1]
    r=(2*S-1+np.sqrt((1-2*S)**2+16*S))/8
    n=np.array([r,r*r/(1+2*r)])
    assert np.max(abs(n[0]+2*n[1]-S))<1.e-12
    return n,q[0]/(k*np.log1p(1/r))
def run(z,rate):
    x=w*(2*z*1.e-6)/c
    assert np.max(abs(df(x)-(f(x+1.e-5)-f(x-1.e-5))/2.e-5))<1.e-9
    g=g0*(1+rho*1.5*f(x).imag)
    K=1.5*M*q*g0*df(x).real/c
    def vector(t,y):
        u,v=y
        I=rate*(v*(1+2*u)-u*u)
        return g*(b-y)+np.array([2*I,-I])
    def initial(j):return b+np.array([2*j,pump-j])/g
    j=brentq(lambda h:vector(0,initial(h))[0],0.,pump,xtol=1e-15)
    y0=initial(j)
    assert np.linalg.norm(vector(0,y0)+[0,pump])<1.e-8
    t=np.r_[0.,np.geomspace(1.e-8,12/min(g),1601)]
    sol=solve_ivp(vector,(0,t[-1]),y0,t_eval=t,dense_output=True,
                  method='Radau',rtol=1.e-10,atol=1.e-12)
    assert sol.success
    y=sol.y
    eq,T=reference(y)
    A=rho*(K @ (y-b[:,None]))*1.e21
    B=rho*(K @ (eq-b[:,None]))*1.e21
    D=A-B
    assert np.max(abs(D-rho*1.e21*(K[1]-2*K[0])*(y[1]-eq[1])))<1.e-9
    signal=mod/rho*1.e-21*np.sqrt(np.trapezoid(D**2,t))
    snr=signal/noise
    snr_ref=signal/floor
    count=25/snr**2
    count_ref=25/snr_ref**2
    assert abs(count_ref/count-4*np.pi)<1.e-12
    # Empirical time-quadrature check with the same ODE solution.
    tf=np.r_[0.,np.geomspace(t[1],t[-1],12801)]
    yf=sol.sol(tf)
    eqf,_=reference(yf)
    delta=rho*(K@(yf-eqf))
    refined=mod/rho*np.sqrt(simpson(delta**2,x=tf))
    change=(signal/refined)**2-1.
    assert abs(change)<5.e-5
    print('z rate Te[0] F[0] Feq[0] maxD SNR_A ceil_A SNR_B ceil_B rel_change_counts',
          *(f'{r:.6g}' for r in [z,rate,T[0],A[0],B[0],max(abs(D))]),
          f'{snr:.8g}',int(np.ceil(count)),f'{snr_ref:.8g}',
          int(np.ceil(count_ref)),f'{change:.3g}')
    if rate==1.:
        occp=1./np.expm1(q[:,None]/(k*(T+5)))
        off=rho*(K @ (occp-eq))*1.e21
        print("5K max EQ offset",np.max(abs(off)))
        print('radiative rates and unscaled coefficients',g,K*1.e21)
        print('time ms, two occupations, Te, two forces')
        for tt in (0.,.001,.005,.01,.02,.05,.1,.2,.5):
            print(f'{tt*1000:.3g}',*(f'{np.interp(tt,t,r):.6g}' for r in [*y,T,A,B]))
for z in (5.,7.5,10.):
    for lam in (0.,1.,10.,100.,1000.,10000.):run(z,lam)
