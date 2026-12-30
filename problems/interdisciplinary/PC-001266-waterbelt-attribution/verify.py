"""PC-1266. Ice-margin continuation, harmonic seasonal solution and independent thermal matrices."""
import numpy as np
from scipy.optimize import brentq
from itertools import product
from numpy.polynomial.legendre import leggauss
from functools import lru_cache

B,D,A=2.,4.,194.
g0,g1,g2=4.4,2.2,2.2
Ge=1/(1/g0+1/g1+1/g2)
Bo=B+D
Bi=B+D+Ge
C=np.array([.35,1.9,1.9])*1.e6
Co=2.05e8
omega=2*np.pi/(360*86400)
M=np.array([[Bo+g0,-g0,0],[-g0,g0+g1,-g1],[0,-g1,g1+g2]])
gain=np.linalg.inv(M+1j*omega*np.diag(C))[0,0]
daily=np.linalg.inv(M+1j*360*omega*np.diag(C))[0,0]
@lru_cache(None)
def nodes(n):
    g,w=leggauss(n)
    return (g+1)/2,w/2

def model(y,j,o,m,c,n=96,dryedge=.388,heat=30.,full=False):
    y=np.asarray(y)
    g,w=nodes(n)
    ao=.26+.032*m+.018*c*(.5-y)
    def albedo(x):
        bare=1/((1+np.exp((x-dryedge)/.052))*(1+np.exp((.075-x)/.019)))
        return .64-.086*m-(.212-.056*m)*bare*j
    u=y[...,None]*g
    v=y[...,None]+(1-y[...,None])*g
    def S(x): return 1285/4*(1.24-.72*x*x)
    amp=o*heat*np.exp(-.5*((y-.19)/.115)**2)
    ho=amp[...,None]*np.exp(5*(u*u-y[...,None]**2))
    hi=amp[...,None]*np.exp(-(v-y[...,None])/.094)
    hbar=y*(ho@w)+(1-y)*(hi@w)
    so=S(y)*(1-ao)+amp-hbar
    si=S(y)*(1-albedo(y))+amp-hbar
    ref=(so/Bo+si/Bi)/(1/Bo+1/Bi)
    Ro=S(u)*(1-ao[...,None])+ho-hbar[...,None]
    Ri=S(v)*(1-albedo(v))+hi-hbar[...,None]
    To=(Ro-ref[...,None])/Bo
    Ti=(Ri-ref[...,None])/Bi
    mean=(To@w)*y+(Ti@w)*(1-y)
    F=A-ref-D*mean-Ge*(1-y)*(Ti@w)
    if not full:return F
    coldmax=Ti+(30*v*abs(gain)+75*(1-v*v)*abs(daily))*(1-albedo(v))
    warmmin=To-(30*u/abs(Bo+1j*omega*Co)+75*(1-u*u)/abs(Bo+360j*omega*Co))*(1-ao[...,None])
    budget=(Ro@w)*y+(Ri@w)*(1-y)+F-A-B*mean
    assert np.max(abs(budget))<1.e-9
    return F,To,Ti,Ro,Ri,coldmax,warmmin

def diagram(flags,n=96,samples=1001,**kw):
    def f(y):return model(y,*flags,n=n,**kw)
    def grad(y):return f(np.asarray(y)+1.e-18j).imag/1.e-18
    x=np.linspace(0,1,samples)
    d=grad(x)
    iz=np.flatnonzero(d[:-1]*d[1:]<0)
    t=np.array([brentq(grad,x[j],x[j+1],xtol=1.e-13) for j in iz])
    cand=np.r_[0.,.5,1.,t]
    lo=cand[cand<=.5]
    hi=cand[cand>=.5]
    yc=lo[np.argmin(f(lo))]
    low=f(yc)
    entry=np.min(f(hi))
    exit=np.max(f(lo[lo>=yc]))
    W=max(0.,entry-low)
    H=max(0.,exit-entry) if W>1.e-7 else 0.
    return np.array([low,entry,exit,W,H,yc]),t

def independent(y,flags):
    n=24
    w=nodes(n)[1]
    z=np.r_[w*y,w*(1-y)]
    F,To,Ti,Ro,Ri,*_=model(y,*flags,n=n,full=True)
    # Coupled (ocean, surface, upper, lower) thermal matrix, global mean + basal compensation.
    Q=np.zeros((4*n,4*n))
    Q[:n,:n]=Bo*np.eye(n)
    Q[n:,n:]=np.kron(M,np.eye(n))
    Q[:2*n,:2*n]-=D*z[None,:]
    Q[:2*n,3*n:]-=g2*z[None,n:]
    R=np.r_[Ro+F-A,Ri+F-A,np.zeros(2*n)]
    state=np.linalg.solve(Q,R)
    cap=np.repeat(np.r_[Co,C],n)
    assert np.linalg.eigvals(-Q/cap[:,None]).real.max()<0
    return np.max(abs(state[:2*n]-np.r_[To,Ti]))

def main():
    print('G, annual surface response amplitude with and without storage',
          Ge,abs(gain),1/Bi)
    print('diurnal gain amplitude with and without storage',abs(daily),1/Bi)
    print('JOMC | lower entry exit W H y_min | cooling interval in ppm | turning y')
    rows={}
    margins=[]
    err=[]
    for flags in product((0,1),repeat=4):
        a,t=diagram(flags)
        b,u=diagram(flags,144,2001)
        assert len(t)==len(u)
        err.append(np.max(abs(np.r_[a-b,t-u])))
        rows[flags]=a
        label=''.join(map(str,flags))
        print(label,*np.round(a,5),'|',np.round(280*np.exp(a[:2]/5.35),3) if a[3]>1.e-7 else '-', '|',np.round(t,5))
        y=np.linspace(.05,.86,811)
        *_,cold,warm=model(y,*flags,full=True)
        margins.append((cold[y>=.1].max(),warm[y>=.1].min(),cold.max()))
    print('max refinement error',max(err))
    print('max ice T extrapolating through y=0.05',max(x[2] for x in margins))
    print('sampled maximum ice T and minimum ocean T incl seasonal, 0.10 through 0.86',max(x[0] for x in margins),min(x[1] for x in margins))
    assert max(x[0] for x in margins)<0 and min(x[1] for x in margins)>0
    print('independent thermal solve max error',
          max(independent(y,f) for f in ((1,1,1,1),(0,0,0,0)) for y in (.21,.42,.7)))
    print('dry-edge sensitivity. y_d W(1000) W(1010) W(1110) W(1111)')
    for s in (.30,.34,.388,.42,.46):
        print(s,*[round(diagram(f,dryedge=s)[0][3],5) for f in ((1,0,0,0),(1,0,1,0),(1,1,1,0),(1,1,1,1))])
    print('heating peak sensitivity. H W(0100) W(0110) W(1100) W(1110)')
    for s in (0,10,20,25,30):
        print(s,*[round(diagram(f,heat=s)[0][3],5) for f in ((0,1,0,0),(0,1,1,0),(1,1,0,0),(1,1,1,0))])
if __name__=='__main__':main()

g0,g1,g2=4.4,2.2,2.2
G=1/(1/g0+1/g1+1/g2)
A=np.array([[6+g0,-g0,0],[-g0,g0+g1,-g1],[0,-g1,g1+g2]])
skin,upper,lower=np.linalg.solve(A,[1,0,0])
np.testing.assert_allclose([G,skin,g2*lower],[.88,1/(6+G),G/(6+G)])
print('static column G, skin and basal response',G,skin,g2*lower)
