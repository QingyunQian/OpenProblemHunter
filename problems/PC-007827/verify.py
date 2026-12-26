"""Single bounce in SI. Gap phase convention exp(-i omega t)."""
import numpy as np
from scipy.constants import epsilon_0 as ep, c, e, hbar, k, m_e
from scipy.special import roots_legendre, j0, wofz
from scipy.optimize import brentq

z, temp, b = 500e-9, 300., e*1e7/(2*m_e)
D = np.array([0.,.1,.25,.5,1.,2.,5.,10.,20.])*1e-6
def grid(a,n):
    s,w = roots_legendre(n)
    d = np.diff(a)*.5
    return (np.array(a[:-1])[:,None]+d[:,None]*(s+1)).ravel(), (d[:,None]*w).ravel()
def kernel(n,wide=False,es=False):
    x,wx = grid([0.,.0001,.001,.01,.04,.1,.2]+list(np.arange(.3,5.51 if wide else 4.51,.1)),n)
    x=x[:,None]
    q=x*x/z
    r,wr=grid([0.,.0001,.001,.01,.1,.25,.5,1.,2.,4.,6.,9.,16.,32.,64.,128.]+([256.,512.] if wide else []),n)
    w=r*np.sqrt(q*b)
    h=20*x
    F=np.sqrt(np.pi)*np.exp(-r*r/4)+2*np.real(np.exp(-h*h+1j*h*r)*
        (1/(2*h-1j*r)-np.sqrt(np.pi)*wofz(r/2+1j*h)/2))
    K=np.hypot(q,0*w if es else w/c)
    A=e**2*k*temp/(np.pi*hbar**2)*2/np.sqrt(b*z)*wx[:,None]*wr/np.pi
    t=hbar*w/(2*k*temp)
    A=A*np.exp(-2*x*x)*F**2*(K/q)**2*t/np.tanh(t)
    def W(rho,bg=11.7,tau=50e-15):
        eps=bg+1j/(ep*rho*w*(1-1j*w*tau))
        y=np.sqrt(K**2-(0 if es else eps*(w/c)**2))/(q*eps)
        R=-2*y.imag/abs(1+y)**2
        U=A*R/(2*ep*w)
        return np.array([np.sum(U*(1-j0(K*d))) for d in D])
    return W
print('d (um)',D*1e6)
np.set_printoptions(precision=7)
for n in (8,14):
    W=kernel(n,n==14)
    for rho in (2.4e-8,1e-5,1e-4,1e-3,.01):
        a=W(rho,1.,25e-15) if rho<1e-6 else W(rho)
        print(n,rho,'loss',-np.expm1(-a))
    vals=np.geomspace(1e-7,.02,32)
    M=np.array([W(u) for u in vals])
    print('monotone on grid',np.all(np.diff(M[:,1:],axis=0)>0,axis=0))
    for i in (1,2,3,8):
        g=M[:,i]+np.log(.99)
        crossing=np.flatnonzero((g[1:]>=0)&(g[:-1]<0))
        if crossing.size:
            j=crossing[0]
            print('um, rho',D[i]*1e6,brentq(lambda u:W(u)[i]+np.log(.99),vals[j],vals[j+1]))
        else:
            print('no crossing',D[i]*1e6,'maximum sampled loss',-np.expm1(-M[:,i].max()))
es=kernel(10,es=True)
print('ES loss, Au, Si')
for a in (es(2.4e-8,1.,25e-15),es(1e-3)):
    print(-np.expm1(-a))

# Equal coherent periods, exact peak including all pairs.
for n in (6,9):
    D=np.arange(200)*.1e-6
    W=kernel(n)
    def peak(U,s):
        a=U[::s]
        N=len(a)
        return 2/N**2*np.dot(np.arange(N-1,0,-1),-np.expm1(-a[1:]))
    # 500 nm and 100 nm.
    for s in (5,1):
        print('peak',n,s,'metal loss',peak(W(2.4e-8,1.,25e-15),s),
              'Si threshold',brentq(lambda u:peak(W(u),s)-.01,1.e-7,1.e-5))
