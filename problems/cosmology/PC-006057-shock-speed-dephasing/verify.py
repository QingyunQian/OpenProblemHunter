import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.optimize import brentq
k=np.array([40.96,51.61,65.02,81.92])
c=1/np.sqrt(3)
def rh(u,d):
    A=1-c*c*u*d
    B=-(u+d)*(1-c*c)
    C=u*d-c*c
    V=(-B+np.sqrt(np.maximum(B*B-4*A*C,0)))/(2*A)
    assert max(abs((V-u)*(V-d)-c*c*(1-V*u)*(1-V*d)))<1e-12
    return V
def dist(L,T,D,n=22):
    z,p=hermgauss(n)
    mid,jump,sw=np.meshgrid(z*L,z*L*2+D,z*T*np.sqrt(2),indexing='ij')
    mid=mid+D/2+sw
    a,b=mid-jump/2,mid+jump/2
    cut=(jump>0)&(abs(a)<1)&(abs(b)<1)
    w=((p[:,None,None]*p[None,:,None]*p[None,None,:])*jump**2)[cut]
    return rh(a[cut],b[cut]),w/w.sum()
def moments(v,w):
    m=v@w
    s=np.sqrt((v-m)**2@w)
    return np.array([m/c,s,((v-m)/s)**3@w,((v-m)/s)**4@w-3])

def calc(L,T,M,fit,mc):
    lead=(1-c*c)*np.sqrt(.5*L**2+T**2)
    print('inputs',L,T,M,'linear width',lead)
    print('widths, RMSE: shock closure, transverse only, longitudinal only, both')
    for w in (lead,T,L,np.hypot(L,T)):
        print(w,np.sqrt(np.mean((fit-w)**2)))
    print('effective side correlation per bin',2*((fit/(1-c*c))**2-T**2)/L**2-1)
    print('1/e times in R*, one sigma times in R*',np.sqrt(2)/(lead*k),1/(lead*k))
    print('no mean jump',moments(*dist(L,T,0.,36)))
    # Fix only the carrier, no envelope data enter the next calculation.
    D=brentq(lambda D:moments(*dist(L,T,D,n=48))[0]-M,-.2,.4)
    print('mean matched drift',D)
    for n in [24,36,48]:
        v,w=dist(L,T,D,n)
        print('order, M, width, skew, excess',n,moments(v,w))
    carrier,s,sk,ex=moments(v,w)
    assert abs(carrier-M)<1.e-8
    # Characteristic function before including the rapidly rotating carrier.
    print('dimensionless lag, max complex envelope error and max real UETC error to Gaussian of same moments')
    for tmax in [1.,1.5,2.,3.]:
        X=np.linspace(0,tmax,101)
        resid=np.array([np.exp(1j*x*(v-c*M)/s)@w for x in X])-np.exp(-.5*X**2)
        print(tmax,max(abs(resid)),max(abs((resid*np.exp(1j*X*M*c/s)).real)))
    print('max error at same observed carrier to fitted Gaussian, leading and finite amplitude, 0 <= Vlead*kdt <= 2')
    X=np.linspace(0.,2/lead,201)
    env=np.array([np.exp(1j*x*(v-c*M))@w for x in X])
    for kk,si,mi in zip(k,fit,mc):
        co=np.exp(1j*X*mi*c)
        target=np.exp(-.5*(si*X)**2)
        print(kk,max(abs((co*(target-np.exp(-.5*(lead*X)**2))).real)),
              max(abs((co*(target-env)).real)))
    print('phase error from using one carrier at one sigma',abs(mc-M)*c/lead)
    print('compressive-sum contribution',(.5*L**2)/(.5*L**2+T**2))
np.set_printoptions(precision=6)
calc(.140,.028,1.136,np.array([.063,.067,.070,.071]),np.array([1.13,1.13,1.139,1.144]))
calc(.08,.05,1.05,np.array([.046,.061,.051,.055]),np.array([1.03,1.09,1.04,1.05]))

for rho in (-.2,0,.5):
    w=(2/3)*np.sqrt(.140**2*(1+rho)/2+.028**2)
    print('rho and predicted width',rho,w)
print('RMS of .070 alternative',np.sqrt(np.mean((np.array([.063,.067,.070,.071])-.070)**2)))
