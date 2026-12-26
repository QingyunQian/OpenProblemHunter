# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.linalg import eigvals
mu=2*np.pi*.300
hm=1.628
k0=np.pi/4*np.sqrt(hm/mu)
def branch(r,K=k0,n=5,A=.26,sign=1,rt=3e-9,mu=mu):
    Om=2*np.pi*.22/mu
    T=2*np.pi/Om
    hbar=hm
    m=np.arange(-n,n+1)
    d=.5*(m*K)**2
    h=len(m)
    def g(t):return 1+sign*r*np.cos(2*Om*t)
    def init(x):
        return np.r_[x[::-1],np.sqrt(1-2*x @ x),x]+0j
    def source(t,b):
        return -1j*(d*b+g(t)*np.convolve(np.convolve(b,b),b[::-1].conj())[2*n:2*n+h])
    def shoot(x,final=False):
        K=x[-1]
        d[:]=.5*(m*K)**2
        b=init(x[:-1])
        B=solve_ivp(source,[0,T/4],b,method='DOP853',rtol=rt,atol=rt*1e-2).y[:,-1]
        if final:return -np.angle(B[n])/(T/4),b
        return np.r_[2*np.convolve(b,b)[2*n+1].real-A,np.imag(B[n+1:]/B[n]*(1j)**np.arange(1,n+1))]
    sol=root(shoot,np.r_[A/4,np.zeros(n-1),K])
    if not sol.success or abs(sol.x[0])<1e-4:return
    nu,b=shoot(sol.x,True)
    K=sol.x[-1]
    C=2*np.convolve(b,b[::-1].conj())[2*n+1].real
    mode=np.eye(2*h,dtype=complex)
    I=m[:,None]-m+2*n
    def bloch(q,w=0.,rt=rt):
        D=.5*((m*K+q)**2+w*w)
        D=np.diag(D)
        def rhs(t,x):
            b=x[:h]
            M=x[h:].reshape(2*h,2*h)
            G=g(t)
            P=G*np.convolve(b,b)[I]
            H=D+2*G*np.convolve(b,b[::-1].conj())[I]
            R=H @ M[:h]+P @ M[h:]
            S=-P.conj() @ M[:h]-H.conj() @ M[h:]
            return np.r_[source(t,b),-1j*R.ravel(),-1j*S.ravel()]
        B=solve_ivp(rhs,[0,T/2],np.r_[b,mode.ravel()],method='DOP853',rtol=rt,atol=rt*1e-2).y[:,-1]
        V=B[h:].reshape(2*h,2*h)
        V[:h]*=np.exp(.5j*nu*T)*(-1.)**m[:,None]
        V[h:]*=np.exp(-.5j*nu*T)*(-1.)**m[:,None]
        a=1j*np.log(eigvals(V))*2/T
        return a[np.argsort(abs(a))[:6]],abs(a.imag).max(),np.max(abs(np.exp(.5j*nu*T)*(-1.)**m*B[:h]-b)),V
    def signals(V):
        U=1j*np.column_stack((np.r_[b,-b],np.r_[m*b,m*b]))
        ref=b
        out=[]
        for _ in range(10):
            dk=np.convolve(ref,U[:h,1]+U[h:,1])
            out.append([(ref @ (U[:h,0]+U[h:,0])).real,((dk[2*n+1]-dk[2*n-1])/1j).real/C])
            U=V @ U
        return np.array(out).T
    return K*np.sqrt(mu/hbar),nu,b,bloch,signals

def coefficients(r,k,b,mu=mu,sign=1,h=2e-5,rt=1e-10):
    K=k*np.sqrt(hm/mu)
    T=mu/.22
    m=np.arange(len(b))-len(b)//2
    n=len(b)//2
    U=m!=0
    def calc(N=1,a=K,v=0):
        def solve(x,full=False):
            y=np.empty_like(b)
            y[n]=np.sqrt(N-x @ x)
            y[U]=x
            d=.5*(m*a)**2+v*m*a
            def rhs(t,x):
                y=x[:-1]
                f=-1j*(d*y+(1+sign*r*np.cos(4*np.pi*t/T))*np.convolve(np.convolve(y,y),y[::-1].conj())[2*n:4*n+1])
                return np.r_[f,np.dot(a*m*m+v*m,abs(y)**2)]
            B=solve_ivp(rhs,[0,T/4],np.r_[y,0j],method='DOP853',rtol=rt,atol=rt*1e-2).y[:,-1]
            if full: return np.array([-np.angle(B[n])/(T/4),B[-1].real/(T/4),np.dot(m*a,abs(y)**2)])
            return np.imag(B[:-1][U]/B[n]*(1j)**m[U])
        sol=root(solve,b[U].real,tol=1e-11)
        assert np.linalg.norm(sol.fun)<1e-9 and np.linalg.norm(sol.x-b[U].real)<.02
        return solve(sol.x,True)
    Z=(calc(N=1+h)-calc(N=1-h))/(2*h)
    Y=K*(calc(a=K+h)-calc(a=K-h))/(2*h)
    W=-(calc(v=h)-calc(v=-h))/(2*h)
    A=Z[0]
    C=Y[0]
    B=K*Y[1]
    chi=W[2]
    c2=np.roots([1,-(A+B/chi+2*C),(1-chi)*(A*B-C**2)/chi])
    return np.array([A,C,B,chi,B/chi,C-K*Z[1]]),c2*hm*mu
def response(Z,Q,M):
    k,nu,b,F,R=Z
    q=Q*np.sqrt(hm/M)
    a=R(F(q)[3])
    return np.array([a[0],a[1],R(F(0,q)[3])[0]])
from scipy.optimize import least_squares
def fit3(A,Q,count):
    t=np.arange(count)/.44
    om=np.linspace(.045,1.38,128)
    z=np.linspace(0,.3,14)
    report=[]
    for j,y in enumerate(A[:,:count]):
        f=np.cos if j==1 else np.sin
        y=y/y.std()
        y-=y.mean()
        R=f(t*om[:,None,None])*np.exp(-t*z[:,None])
        R-=R.mean(axis=-1,keepdims=True)
        v=np.maximum((R*y).sum(axis=-1),0)/(R*R).sum(axis=-1)
        err=((v[...,None]*R-y)**2).sum(axis=-1)
        a,b=np.unravel_index(err.argmin(),err.shape)
        def res(x):
            w,g=x
            r=f(t*w)*np.exp(-t*g)
            r-=r.mean()
            return max(0,(r @ y)/(r @ r))*r-y
        sol=least_squares(res,[om[a],z[b]],bounds=([.045,0],[1.38,.3]))
        report.append([sol.x[0]/Q,np.sqrt(np.mean(sol.fun**2)),sol.x[1]])
    return np.array(report)
def estimates(Z,qs,M):
    stats=[]
    a=[response(Z,Q,M) for Q in qs]
    for count in (7,10):
        data=np.stack([fit3(y,Q,count) for Q,y in zip(qs,a)])
        x=np.array(qs)**2
        u,v,k=np.average(data[:,:,0],axis=0,weights=x)
        beta=u*u+v*v-k*k
        fs=u*u*v*v/(k*k*beta)
        print(count,np.round([u,v,k,beta,fs],4),np.round(data[:,:,1].max(axis=0),3))
        stats.append([u,v,k,beta,fs])
    return np.array(stats)

def run(r,contrast,sign,n,delta,rt,M,fit=True):
    k=np.sqrt(2*((1+(2*np.pi*.22/M)**2)**.5-1))
    Z=branch(r,k,n=n,A=contrast,sign=sign,mu=M,rt=rt)
    K,nu,b,F,R=Z
    print('run sign r contrast modes mu_Hz kc',sign,r,contrast,n,round(M/(2*np.pi)*1000,3),round(K,7))
    coeff,c2=coefficients(r,K,b,M,sign,h=delta,rt=rt)
    print('A C B chi B/chi mixed_err ',*('%.7g'%x for x in coeff))
    assert abs(coeff[-1])<1e-5
    print('squared speeds',*('%.7g'%x for x in np.sort(c2)),'perp speed %.6g'%np.sqrt(coeff[0]*M*hm))
    a,g,e,V=F(0.)
    print('closure %.2g zero-q max growth in 1/ms %.5g'%(e,M*g))
    assert e<5e-8
    q=.00045
    z,g,e,V=F(q)
    val=(z[:4]**2*hm*M/q**2)
    err=np.max(abs(np.sort(val)-np.repeat(np.sort(c2),2)))
    print('direct squared slopes',np.round(np.sort(val.real),5),'err %.3g'%err)
    assert err<.08
    out=np.r_[K,coeff[:4],np.sort(c2)]
    if fit:
        D=estimates(Z,[.15,.20,.25,.30,.35],M)
        return out,D
    return out,None
if __name__=='__main__':
    print('Gate fits: samples, longitudinal phase, displacement, transverse, apparent beta and fraction, then worst relative residual by channel')
    for sign in (1,-1):
        for r,C in [(.22,.23),(.3,.25),(.4,.31)]:
            M=1.66**2/hm
            x,F=run(r,C,sign,5,2e-5,2e-10,M)
            y,G=run(r,C,sign,7,1e-5,4e-11,M)
            print('max mesh change %.5g, finite fits %.5g'%(np.max(abs(x-y)),np.max(abs(F-G))))
    for r,C in [(.22,.23),(.3,.25),(.4,.31)]:
        run(r,C,-1,5,2e-5,2e-10,mu)
