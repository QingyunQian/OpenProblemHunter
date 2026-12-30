"""Thermal YO shape-resonance and density audit. SPDX-License-Identifier: Apache-2.0"""
from math import pi,sqrt
import numpy as np
from scipy.special import spherical_jn,spherical_yn,hankel1,h1vp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.constants import hbar,k as kb,atomic_mass

# All rate outputs in 1e-10 cm^3/s, temperatures in microkelvin.
mu=104.9*atomic_mass/2
E6=4.2/(2*(2/3)**1.5)
def unit(T):return 1.e16*sqrt(2*pi)*hbar**2/(mu**1.5*sqrt(kb*T*1.e-6))

def amplitudes(temp=5.8,n=80,L=7,x0=.11,xf=18.):
    u,w=np.polynomial.legendre.leggauss(n)
    t=(u+1)*2.25
    a=t*t
    prob=w*4.5*t*np.exp(-a)
    l=np.arange(L+1)[:,None]
    k=np.sqrt(a*temp/E6)[None,:]
    nu=(2*l+1)/4
    z=.5/x0**2
    scale=sqrt(pi*x0)/2*np.exp(1j*pi*(nu/2+.25))
    g=scale*hankel1(nu,z)
    gp=.5*g/x0-scale*h1vp(nu,z)/x0**3
    def ode(x,y):
        q,p=y.reshape(2,L+1,n)
        return np.stack([p,(l*(l+1)/x**2-1/x**6-k*k)*q]).ravel()
    y0=np.stack((g+0*k,gp+0*k)).ravel()
    sol=solve_ivp(ode,(x0,xf),y0,method='DOP853',t_eval=[xf],rtol=2e-10,atol=2e-11)
    assert sol.success
    q,p=sol.y[:,-1].reshape(2,L+1,n)
    def free(d):return spherical_jn(l,k*xf,d)+1j*spherical_yn(l,k*xf,d)
    h=np.sqrt(k)*xf*free(False)
    hp=h/xf+np.sqrt(k)*xf*k*free(True)
    A=(q*hp-p*h)/(2j)
    D=(p*h.conj()-q*hp.conj())/(2j)
    assert abs(prob.sum()-1)<1.e-7
    assert np.max(abs(1-abs(D/A)**2-1/abs(A)**2))<2.e-6
    return prob*(2*l+1)*unit(temp)/abs(A)**2,D.conj()/A,a
def rate(M,y,phi):
    Q,b,_=M
    r=(1-y)/(1+y)
    return np.sum(Q*(1-r*r)/abs(1+r*np.exp(1j*phi)*b)**2,axis=1)
def pair(K):
    E=K[::2].sum()
    O=K[1::2].sum()
    return np.array([(4*E+2*O)/3,2*E])
def reported(K):
    # Eq. (7): a density decay coefficient K corresponds to k2=K/2.
    return pair(K)/2
def profile(y):
    obs=np.array([5.4,3.2]);err=np.array([1.5,1.])
    a=sum(y*obs/err**2)/sum((y/err)**2)
    return a,sum(((obs-a*y)/err)**2)
def ratios(k):
    a,b=pair(k)
    return a/b

def branch(M,y):
    return brentq(lambda x: ratios(rate(M,y,x))-5.4/3.2,-3.1,-2.59)
def main():
    Ce,Co=3.2,3*5.4-2*3.2
    assert np.allclose(reported(np.array([Ce,Co])),[5.4,3.2])
    print('Ce, Co, o/e',Ce,Co,Co/Ce)
    print('unit',unit(5.8),'density floor for p',Co/(3*unit(5.8)))
    print('density using reported universal rates',profile(np.array([1.3,1.3])))
    for n,lo,hi,j in [(80,.11,18,7),(144,.085,24,8),(200,.075,30,9)]:
        M=amplitudes(n=n,L=j,x0=lo,xf=hi)
        phi=branch(M,.2)
        for y,angle in [(1,0),(.20,phi)]:
            K=rate(M,y,angle)
            print(n,y,angle,'l rates',K[:5],"K",pair(K),"k2",reported(K),profile(reported(K)))
        print('p response with reflection vs absorbing',K[1]/rate(M,1,0)[1])
        print('relative phase at p threshold',np.angle(M[1][1,0]*np.exp(1j*phi)))
        print('L tail',K[5:].sum())
        assert K[5:].sum()<1.e-3
    Z=M[1][1]*np.exp(1j*phi)
    u=np.unwrap(np.angle(Z))
    E=M[2]*5.8
    j=int(np.where(u>=pi)[0][0])
    print('p round trip bracket',E[j-1:j+1],u[j-1:j+1])
    P=(1-abs(Z)**2)
    print('p absorption and resonant probability',P[j-1:j+1],P[j-1:j+1]*(5/9)/abs(1+2*Z[j-1:j+1]/3)**2)
    V=rate(M,1,0)
    H=V[3::2].sum()
    print('p only max ratio, E max, odd required',2/3+(3*unit(5.8)+H)/(3*V[::2].sum()),(3*unit(5.8)+H)/3.0625,V[::2].sum()*3.0625)
    print('scale on reported pol anchor',profile(reported(K))[0]*reported(V)[1]/1.3)
    print('95 percent rho threshold',(3.25-(2.2/1.96)**2)/3)
    assert 5.4/3.2>2/3+(3*unit(5.8)+H)/(3*V[::2].sum())
    for T in (1.5,3.7,5.3,5.8,6.3,8.3,14.5):
        M=amplitudes(temp=T,n=128,L=8,x0=.095,xf=22)
        A=rate(M,1,0)
        U=rate(M,.2,phi)
        print('T',T,'absorb',reported(A),ratios(A),'resonant k2',reported(U),ratios(U),'q12 k2',(13/12*A[::2].sum()+11/12*A[1::2].sum())/2)
main()
