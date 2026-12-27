# SPDX-License-Identifier: Apache-2.0
from math import pi, exp, sqrt, log, atanh
from scipy.stats import chi2
from scipy.integrate import quad
from scipy.optimize import brentq
import numpy as np

def modes(N,rate):
    v=np.sin(np.arange(1,2*N,2)*pi/(4*N))**2
    weights=1/(2*N*N*v)
    assert abs(weights.sum()-1)<1e-12
    return 4*rate*v,weights

def S(freq,N=2000,rate=3e11):
    w=2*pi*freq
    u,a=modes(N,rate)
    return 4*a@(u/(w*w+u*u))
def slope(lo,hi,fn):
    return log(fn(lo)/fn(hi))/log(hi/lo)
def matrix_check():
    N=12
    x=np.r_[-np.ones(N),np.ones(N)]
    A=np.diff(np.eye(2*N),axis=0)
    u,V=np.linalg.eigh(A.T@A)
    r,a=modes(N,1.)
    assert np.max(abs(u[1::2]-r))<1e-13
    assert np.max(abs((x@V[:,1::2])**2/(2*N)-a))<1e-13
    assert np.max(abs(x@V[:,::2]))<1e-13
matrix_check()
for N,rate in ((2000,3e11),(4000,1e11),(180,1e9)):
    for low,high in ((.2,.58),(.2,5),(1.7,4.7)):
        alpha=slope(low*1e6,high*1e6,lambda f:S(f,N,rate))
        print('N rate band MHz',N,rate,low,high,'alpha %.6f'%alpha)
    f=1e6
    predicted=2*sqrt(2*rate)/(N*(2*pi*f)**1.5)
    print('spectra exact asymptotic ratio %.6f'%(S(f,N,rate)/predicted))

f=3.6e6
d=40e-6
p=3*3.33564e-30 # three debye including image
for measured in (4e-11,3.3e-13,2.5e-13):
    n=measured/((3*pi/8)*(8.98755e9*p)**2*S(f)/d**4)
    print("gold measured",measured,"n per nm2 %.6f"% (n*1e-18))
# Finite-window comparisons and additive filters
data=[(1.53,.07),(1.57,.04),(1.4,.2),(1.2,.2),(1.27,.23),(.95,.28)]
ch=sum(((y-1.5)/s)**2 for y,s in data)
print('surface only chi2 %.4f nominal tail %.4f'%(ch,chi2.sf(ch,6)))
for i in (0,2,4):
    (a,x),(b,y)=data[i:i+2]
    print('measured change %.3f se %.4f z %.4f'%(b-a,np.hypot(x,y),(b-a)/np.hypot(x,y)))
L,H=.2e6,.58e6
piv=sqrt(L*H)
for alpha in (0.,1.):
    for w in (0.,.3,.6,.9,1.):
        a=slope(L,H,lambda f:(1-w)*S(f)/S(piv)+w*(f/piv)**-alpha)
        print("filter slope, fraction",alpha,w,"alpha %.5f"%a)

# Bound field variation along track. 1/(omega^2 S) decreases with frequency.
for f in (2e5,1.7e6,3.6e6):
    rho=20*3e11*(.3e-9/40e-6)**2/((2*pi*f)**2*S(f))
    print("freq",f,"PSD correction bound %.5f"%(2*sqrt(rho)+rho))
for w in (.3,.6,.9):
    for a in (0.,1.):
        fit=slope(.2e6,.58e6,lambda f:(1-w)*S(f)/S(piv)+w*(f/piv)**-a)
        qsum=sum(((y-1.5)/s)**2 for y,s in data[:-1])+((.95-fit)/.28)**2
        print("fraction",w,"filter slope",a,"chi2 %.4f nominal tail %.4f"%(qsum,chi2.sf(qsum,6)))
for a in (.2,.4,.55):
    L0=log(1/(2*pi*1.3e6*1e-12))
    print('offset',a,'barrier minimum %.3f'%(L0*a+a*atanh(a)))


# Normalized inter-ion cross spectra from an independent angular integral.
from scipy.special import jv
def cross(a,m):
    return quad(lambda r:r**3*exp(-r)*(jv(0,r*a)+m*jv(2,r*a)),0,120,epsabs=1e-12,epsrel=1e-12)[0]/6
for a in (0.,.25,.5,.75,1.,1.5):
    X,Y=cross(a,-1),cross(a,1)
    assert abs(X-(1-4*a*a)/(1+a*a)**3.5)<1.e-11
    assert abs(Y-1/(1+a*a)**2.5)<1.e-11
    print('separation/d, longitudinal and transverse correlations','%.3g %.7g %.7g'%(2*a,X,Y))
# Sensitivity of the band exponent to finite hop rates.
for N in [200,2000]:
    for rate in (1.e6,1.e7,1.e8,1.e9,1.e10,1.e11,3.e11,1.e12):
        print('N rate and 1.7-4.7 MHz exponent',N,rate,'%.6f'%slope(1.7e6,4.7e6,lambda f:S(f,N,rate)))
for T0 in [41.,63.]:
    print('required barrier K, meV, kBT/barrier at 295K',2*T0,'%.5f %.5f'%(2*T0*.08617333,295/(2*T0)))
