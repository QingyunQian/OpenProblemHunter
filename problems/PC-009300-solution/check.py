# SPDX-License-Identifier: Apache-2.0
"""Short-feature limit in units |tau_1|=1, external polarizations of norm one."""
from itertools import permutations,product
from math import sin,cos,sqrt,exp,expm1,pi
import numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.special import spherical_jn
from numpy import einsum as dot

eps=np.zeros((3,3,3))
for i,j,k in permutations(range(3)):eps[i,j,k]=1 if (j-i)%3==1 else -1
ident=np.eye(3)
def hermite(f,x,y):
    if abs(x-y)<=1.e-5*max(abs(x),abs(y)):return f((x+y)*.5)[1]
    return (f(x)[0]-f(y)[0])/(x-y)
def filt(x,b):
    # F as function of x=|k|, and logarithmic derivative x F'(x).
    v=(x*b)**2
    u=(x/4.)**12
    r=-expm1(-v)
    a=1/sqrt(2)
    g=a+(1-a)*exp(-u)
    return r*r*g,4*v*exp(-v)*r*g-12*u*(1-a)*exp(-u)*r*r
def kernel(r,b):
    if r==0:return 0.,b**4
    F,d=filt(abs(r),b)
    return F/r**3,(d-3*F)/r**4
def waves(q,k,mu=0.):
    # The two hard legs are centered about a vector of length k.
    Q=np.array([q,0.,0.])
    K=k*np.array([mu,sqrt(1-mu*mu),0.])
    return np.array([Q,K-Q*.5,-K-Q*.5])
def pol(p,s):
    n=np.array([0.,0.,1.])
    v=np.cross(n,p/np.linalg.norm(p))+1j*s*n
    return np.outer(v,v)*.5

def gamma(p,h):
    # Linear connection G^m_ij.
    return .5j*(dot('i,mj->mij',p,h)+dot('j,mi->mij',p,h)-dot('m,ij->mij',p,h))
def ricci2(p,A,r,B):
    X,Y=gamma(p,A),gamma(r,B)
    H=gamma(p+r,A @ B*.5)-dot('mn,nij->mij',A,Y)
    return 1j*dot('m,mij->ij',p+r,H)-dot('mil,ljm->ij',X,Y)
def curl(p,X):
    T=1j*dot('ikl,k,lj->ij',eps,p,X)
    return .5*(T+T.T)
def varycurl(p,A,r,X):
    g=gamma(p,A)
    T=1j*dot('ia,akl,k,lj->ij',A,eps,r,X)-dot('ikl,mkj,lm->ij',eps,g,X)
    return .5*(T+T.T)

def vertices(K,s,b,fun=kernel):
    h=[pol(p,t) for p,t in zip(K,s)]
    k=np.linalg.norm(K,axis=1)
    r=k*s
    R=[.5*w*w*e for w,e in zip(k,h)]
    f=lambda t:fun(t,b)
    V=O=0j
    for a,j,c in permutations(range(3)):
        A,B,C=h[a],h[j],h[c]
        p,w,t=K[a],K[j],K[c]
        V+=np.sum(A*C)*(t @ B @ t)-2*(A @ t) @ C @ (B @ t)
        O+=f(r[c])[0]*np.sum(ricci2(p,A,w,B)*R[c])
        O+=f(r[a])[0]*np.sum(R[a]*ricci2(w,B,t,C))
        O-=f(r[c])[0]*np.sum(R[a]*(B @ R[c]+R[c] @ B))
        O+=hermite(f,r[a],r[c])*np.sum(R[a]*varycurl(w,B,t,R[c]))
    for v in [V,O]:assert abs(v.imag)<1.e-8*max(abs(v),1.)
    return V.real,4*O.real

def mode(x):
    # g_x(-1). Express Im g via a spherical Bessel function at small x.
    return complex(cos(x)+x*sin(x),x*x*spherical_jn(1,x))
def transfer(x,s,b):
    g=mode(x)
    f=b*s*filt(x,b)[0]
    A=1+.5j*f*(1+x*x)/(x*x)
    B=-.5j*f*g*g/(x*x)
    D=1+f*g*spherical_jn(1,x)
    return A,B,D
def intensity(x,b):
    return 1+(b*filt(x,b)[0])**2*(1+x*x)*spherical_jn(1,x)**2
def integral(w,pre):
    a,b,c=w
    S=a+b+c
    H=a*b+b*c+c*a
    G=a*b*c
    z=1j*S
    if pre:
        return np.exp(-z)*(1-H/z+1j*G*(-1/z-1/z**2))
    # Finite part on [-1,0]. The common endpoint divergence drops out.
    if abs(z)<.6:
        f=1.
        I=J=0j
        for j in range(22):
            I+=f/(j+1)
            J-=f/(j+2)
            f*=-z/(j+1)
    else:
        I=-np.expm1(-z)/z
        J=(np.exp(-z)-I)/z
    return -z-np.exp(-z)-H*I+1j*G*J

def bispec(q,k,b,s,mu=0.):
    # P_s(q) P_{s2}(|k_1|) times the returned coefficient.
    K=waves(q,k,mu)
    x=np.linalg.norm(K,axis=1)
    V,O=vertices(K,s,b)
    tr=[transfer(a,l,b) for a,l in zip(x,s)]
    out=np.array([y[2] for y in tr])
    D=np.prod(out)
    pre=integral(x,True)
    post=0j
    for h in product([0,1],repeat=3):
        amp=np.prod([y[z].conjugate() for y,z in zip(tr,h)])
        post+=amp*integral(x*(1-2*np.array(h)),False)
    g=np.prod([mode(t).conjugate() for t in x])
    den=-2*x[2]**3*abs(out[0]*out[1])**2
    parts=np.imag(D*np.array([V*pre,V*post,b*O*g]))/den
    return parts.sum(),parts,(V,O)
def ward(k,b,s,mu=0.):
    if s[1]!=s[2]:return 0.
    F,d=filt(k,b)
    j=spherical_jn(1,k)
    g=mode(k)
    D=transfer(k,s[1],b)[2]
    dD=b*s[1]*(d*j*g+F*(k*spherical_jn(1,k,True)*g+j*k*k*np.exp(1j*k)))
    return (1-mu*mu)/4*(3-2*(dD/D).real)

def post_retarded(x,s,b,D,n):
    # Sum the imaginary part analytically before quadrature.
    t,w=np.polynomial.legendre.leggauss(n)
    t=.5*(t-1)
    z=-x[:,None]*t
    J=x[:,None]**2*spherical_jn(1,z)
    g=np.cos(z)+z*np.sin(z)+1j*t*t*J
    G=np.array([mode(a) for a in x])[:,None]
    kick=np.array([a*v*b*filt(a,b)[0] for a,v in zip(x,s)])
    u=g+(kick/x**3)[:,None]*np.imag(G*np.conj(g))*G
    Y=(D[:,None]*np.conj(u)).real
    y=J.prod(0)*t**4
    for j in range(3):y-=J[j]*Y[j-1]*Y[j-2]
    return .5*w @ y
def complete(q,k,b,s,mu=0.,n=32):
    K=waves(q,k,mu)
    x=np.linalg.norm(K,axis=1)
    V,O=vertices(K,s,b)
    D=np.array([transfer(a,l,b)[2] for a,l in zip(x,s)])
    W=D*np.conj([mode(a) for a in x])
    pre=V*(np.prod(D)*integral(x,True)).imag
    after=V*post_retarded(x,s,b,D,n)
    feature=b*O*np.prod(W).imag
    denom=-2*x[2]**3*abs(D[0]*D[1])**2
    terms=np.array([pre,after,feature])/denom
    return terms.sum(),terms,(V,O)
def active(q,k,b,s,mu=0.):
    F=filt(q,b)[0]
    return s[0]*s[1]*(1-mu**2)*.5*k*F/(q*filt(k,b)[0]*(1+s[0]*b*q*F/3))
def derivcheck():
    for mu in (0,.35,-.75):
        for k in (.2,.65,1.):
            for t in product([-1,1],repeat=3):
                v,p,c=complete(1.e-9,k,80,t,mu)
                assert abs(v-ward(k,80,t,mu))<3.e-6,(v,t,k,mu,ward(k,80,t,mu))
    print('Ward test passed across 72 settings')
def compare():
    err=0.
    for mu in [0.,.43]:
        for q,k,b in [(.21,.74,3.),(.1,.75,6.),(.3,.64,20.)]:
            for s in product([-1,1],repeat=3):
                r=bispec(q,k,b,s,mu)[1]
                a=complete(q,k,b,s,mu)[1]
                err=max(err,np.max(abs(a-r)))
    print('post integral max difference %.3g'%err)
    assert err<1.e-7

def regulator(r,b,d):
    # Exact finite-degree family evaluated without expanding coefficients.
    from math import ceil,log1p
    L=16/d**2
    z=r/L
    N=ceil((b*L)**2)
    M=ceil((L/4)**12)
    J=ceil((L*d**(1/3))**4)
    A=N*log1p(-z*z)
    B=M*log1p(-z**12)
    C=J*log1p(-z**4)
    g=1-1/sqrt(2)
    v=1/sqrt(2)+g*exp(B)
    u=-expm1(A)
    f=u*u*v*exp(C)
    j=(4*N*z*z*exp(A)/(u*(1-z*z))-12*M*z**12*g*exp(B)/(v*(1-z**12))
       -4*J*z**4/(1-z**4))
    return f/r**3,f*(j-3)/r**4

def bell(u):
    if not 0<u<1:return 0.
    return exp(-1/(u*(1-u)))
norm=quad(bell,0,1,epsabs=1e-15)[0]

def resolved(q,k,b,s,mu,d):
    K=waves(q,k,mu)
    x=np.linalg.norm(K,axis=1)
    V,O=vertices(K,s,b,lambda t,b:regulator(t,b,d))
    h=[pol(p,t) for p,t in zip(K,s)]
    Y=np.zeros(3)
    for a,j,c in permutations(range(3)):
        Y[j]+=np.sum(h[a]*varycurl(K[j],h[j],K[c],h[c])).real
    # Canonical momentum divided by the common constant.
    kick=np.array([regulator(t,b,d)[0]*t**3 for t in x])*x*s*b
    L=16/d**2
    assert b*bell(.5)/(d*norm*L)<1
    def gen(u,y):
        t=-1+d*u
        rho=bell(u)/norm
        g=b*rho/(d*L**2)
        H=y[:3]
        v=t**2*y[3:6]/(1-x*s*g)
        w=(-d*x*x+rho*kick)*H/t**2
        z=(d*V+rho*b*O)*H.prod()-d*g*sum(Y[j]*H[j]*v[j-1]*v[j-2] for j in range(3))
        return np.r_[d*v,w,z.conjugate()/t**2]
    sol=solve_ivp(gen,(0.,1.),np.r_[(1-1j*x)*np.exp(1j*x),-x*x*np.exp(1j*x),0j],
                  rtol=1e-12,atol=1e-14,method='DOP853',max_step=.02)
    assert sol.success
    end=sol.y[:,-1]
    t=-1+d
    G=(1+1j*t*x)*np.exp(-1j*t*x)
    D=(np.sin(x*t)/(x*t))*end[:3]+end[3:6]*G.imag/x**3
    E=(end[:3]-D*G.real)/G.imag
    def tail(t):
        re=np.cos(x*t)+(x*t)*np.sin(x*t)
        im=(x*t)**2*spherical_jn(1,-x*t)
        return (D.prod()*(re*D+im*E).prod().conjugate()).imag/t**2
    after=quad(tail,t,0,epsabs=2e-9,epsrel=1e-9)[0]
    total=(D.prod()*(V*integral(x,True)+end[6])).imag+V*after
    return total/(-2*x[2]**3*abs(D[0]*D[1])**2),D

def convergence():
    q,k,b,mu=.1,.75,20.,.25
    for s in [(1,1,1),(-1,1,1),(1,-1,-1),(1,-1,1)]:
        z=complete(q,k,b,s,mu)[0]
        D=np.array([transfer(t,v,b)[2] for t,v in zip(np.linalg.norm(waves(q,k,mu),axis=1),s)])
        print('helicities',s,'limiting ratio %.7f'%z)
        err=np.inf
        for d in (5.e-3,5.e-4,5.e-5,5.e-6):
            val,R=resolved(q,k,b,s,mu,d)
            new=abs(val-z)
            print('  %.0e ratio % .7f  |error| %.3g  max transfer error %.3g'%(d,val,new,np.max(abs(R-D))))
            assert new<err*.16
            err=new
        assert err<2.e-4 and np.max(abs(R-D))<2.e-4

def squeeze():
    for mu in (0.,.46):
        for s in product((-1,1),repeat=3):
            k=.73
            # Active regime and fixed-b soft regime.
            diff=[]
            for b in (1000.,10000.,100000.):
                q=5/b
                z,_,(V,O)=complete(q,k,b,s,mu)
                approx=active(q,k,b,s,mu) if s[1]==s[2] else 0.
                diff.append((z-approx)/b)
                S=(1-mu*mu)*.5
                lead=s[0]*filt(q,b)[0]*k*k*S if s[1]==s[2] else 0.
            assert abs(q*O-lead)<.001
            assert abs(diff[-1])<5e-5
    print('Active scaling and vertex checks passed')
    print('q        +++           +--           -++           ---')
    for q in (1.e-8,.0003,.001,.003,.01,.02,.03,.04,.05,.08,.1,.15):
        vals=[complete(q,.75,100.,(a,h,h),.25)[0] for a,h in product((1,-1),repeat=2)]
        print('%7.2g'%q,*(('%13.6g'%v) for v in vals))
    print('Ward ',*('%13.6g'%ward(.75,100.,(a,h,h),.25) for a,h in product((1,-1),repeat=2)))

def high():
    # Flat, phase-resolved deep band of the optional UV completion.
    for t in (1.,1.2,1.9,2.):
        err=[]
        for d in (1.e-3,1.e-4,1.e-5):
            x=t*d**(-1.25)
            tau=-1+.5*d
            b=100
            I=0.
            for s in (1,-1):
                phi=-x*tau-s*pi/4
                D=1+b/sqrt(2)*mode(phi)*spherical_jn(1,phi)
                I+=.5*abs(D)**2
            err.append(abs((I-1)*4/b**2-1))
        assert err[-1]<1.e-5
    print('Two short-scale impulse phases, pointwise intensity check passed')

if __name__=='__main__':
    compare()
    derivcheck()
    squeeze()
    high()
    convergence()
