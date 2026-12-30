"""Optically assisted collisions in a parabolic band. SPDX-License-Identifier: Apache-2.0"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.constants import hbar,m_e,e,k,c
from scipy.optimize import brentq

n=5.9e28
pF=hbar*(3*np.pi**2*n)**(1/3)
EF=pF**2/(2*m_e*e)
scale=np.pi**2*(k/e)**2*300/(3*EF)*1e6
nu0=1+1.94/scale
def gl(n,a,b):
    x,w=leggauss(n)
    return a+(b-a)*(1+x)/2,w*(b-a)/2

# p in units of pF, energy in units of EF. kappa=rate_ee/rate_elastic_F.
def lifetime(p,nu,kappa):
    return (1+kappa)/(p**(2*nu+1)+kappa)
def drag(photon,nu,kappa=0,N=48):
    u=photon/EF
    E,w=gl(N,1-u,1)
    x,g=gl(N,-1,1)
    p=np.sqrt(E[:,None]);r=np.sqrt(E[:,None]+u)
    K2=p*p+r*r-2*p*r*x
    H=u/K2
    L=(2*(p*p+r*r)-K2-u*H)/2
    assert np.min(L)>-1e-10
    wt=p*r*w[:,None]*g*K2**(nu+1)
    ti=lifetime(p,nu,kappa)
    tf=lifetime(r,nu,kappa)
    a=(ti+tf)/2
    b=(tf-ti)/2
    def avg(v):
        return np.sum(wt*v)/np.sum(wt)
    base=avg((a+b*H)*(4-2*nu)/5)
    relax=avg(b*L*6/(5*u))
    return np.array([base+relax,base,relax])
def finite(photon,nu,kappa=0,N=30,index=1.453):
    # Direct positive and negative photon momentum, exact recoil denominators.
    u=photon/EF
    Q0=photon*e/(pF*c)*index
    mu,gw=gl(N,-1,1)
    phase=np.cos(2*np.pi*(np.arange(2*N)+.5)/(2*N))[None,None,:]
    en,we=gl(14,1-u,1)
    W=gw[:,None,None]*gw[None,:,None]
    result=[]
    for Q in (Q0,-Q0):
        J=A=0.
        for E,v in zip(en,we):
            p,r=np.sqrt(E),np.sqrt(E+u)
            px,rx=p*mu[:,None,None],r*mu[None,:,None]
            pr,rr=np.sqrt(p*p-px*px),np.sqrt(r*r-rx*rx)
            tm=(pr*pr+rr*rr-2*pr*rr*phase)
            U2=((rx-px-Q)**2+tm)**nu
            i=pr/(1-(2*px*Q+Q**2)/u)
            f=rr/(1-(2*rx*Q-Q**2)/u)
            M=(i*i+f*f-2*i*f*phase)/2
            Z=v*p*r*W*U2*M
            A+=Z.sum()
            J+=np.sum(Z*(lifetime(r,nu,kappa)*rx-lifetime(p,nu,kappa)*px))
        result.append(J/A)
    assert abs(sum(result))<1e-11
    return (result[0]-result[1])/(2*Q0)

def check_low_momentum():
    # Dimensionless transfer in units of p_F. Preserve the transport moment.
    from scipy.integrate import quad
    cutoff=0.01
    for nu in (0.,.91573,nu0):
        flat=2*cutoff**(2*nu)/(nu+2)
        for p in (1.e-4,.003,.005,.03,.8,1.,1.2):
            kmax=2*p
            moment=quad(lambda q:q**3*(flat if q<cutoff else q**(2*nu)),
                        0,kmax,points=[min(cutoff,kmax)],epsabs=1.e-45,epsrel=1.e-11)[0]
            rate=moment/p**3/(2**(4+2*nu)/(4+2*nu))
            assert np.isclose(rate,p*max(p,cutoff/2)**(2*nu),rtol=1.e-10,atol=0)
    for ph in (.83,.95,1.55):
        bound=np.sqrt(1+ph/EF)-1-1.453*ph*e/(pF*c)
        print("photon, lower bound on dimensionless scattering transfer",ph,bound)
        assert bound>.07>cutoff
    # Center mu at EF. Vary the integration window in units of k_B T.
    T=300.
    def thermopower(width):
        def weighted(x):
            E=1.+x*(k/e)*T/EF
            return E*max(np.sqrt(E),cutoff/2)**(-2*nu0)/(2*np.cosh(.5*x))**2
        return -(k/e)*1e6*quad(lambda x:x*weighted(x),-width,width,epsabs=1.e-13)[0]/quad(weighted,-width,width)[0]
    S=thermopower(65.)
    print('finite temperature, mu=EF, Au proxy uV/K',S)
    assert abs(S-thermopower(40))<1.e-9 and abs(S-1.94)<.005

def main():
    check_low_momentum()
    print('EF eV, S unit uV/K, nu from Au reference',EF,scale,nu0)
    print('low-u critical nu',(-8+np.sqrt(136))/4)
    np.set_printoptions(precision=7,suppress=True)
    for ph in (.83,.95,1.55):
        cut=brentq(lambda nu:drag(ph,nu)[0],0,2)
        print('photon eV, sign threshold, S*',ph,cut,scale*(cut-1))
        print('nu, kappa, total, longitudinal, transverse')
        for nu,s in [(0,0),(1,0),(2,0),(nu0,0),(nu0,1),(nu0,5),(nu0,1.e8)]:
            val=drag(ph,nu,s)
            print(np.round([nu,s],5),val)
            assert abs(val[0]-drag(ph,nu,s,88)[0])<1e-6
        v=drag(ph,nu0)[0]
        print('finite recoil and discrepancy')
        for N in (18,32):
            z=finite(ph,nu0,N=N)
            print(N,z,z-v)
            assert abs(v-z)<5.e-4
        assert v<0
    # Formal optical limit with the cutoff taken to zero first.
    for nu in [0.,.9,1.,2.,nu0]:
        low=(4-2*nu-6*(nu+.5)/(nu+3))/5
        assert abs(drag(.001,nu,N=90)[0]-low)<1e-5
    print('direct sign check, nu=0',finite(1.55,0.))
    print('kappa=1 check',finite(1.55,nu0,1))
    print('nominal 800 nm outputs without propagation loss',-2.5*drag(1.55,nu0)[0]*np.array([1.,1.453]))
    fit=brentq(lambda s:drag(1.55,nu0,s)[0]+1.14/2.5,0,100.)
    print('example kappa, ideal throughput',fit)
    print('after normalizing free-side to 1.14',1.14*1.453)
    print('PASS')
if __name__=='__main__':
    main()

for ph,data in [(.83,5.2),(.95,4.6)]:
    pred=-2.5*1.453*drag(ph,nu0)[0]
    print(ph,'glass prediction, observed/predicted, required eta',pred,data/pred,-data/(2.5*1.453))
    assert 0<pred<data
