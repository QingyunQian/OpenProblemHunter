# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.linalg import eigvals
mu=2*np.pi*.300
hm=1.628
k0=np.pi/4*np.sqrt(hm/mu)

def contrast(b,check=False):
    """Density on an even cell as a polynomial in cos X."""
    from numpy.polynomial.chebyshev import chebval,chebder,chebroots
    v=np.convolve(b,b[::-1].conj())[len(b)-1:]
    assert max(abs(v.imag))<2e-7
    c=v.real.copy()
    c[1:]*=2
    z=chebroots(chebder(c))
    z=z[abs(z.imag)<1e-8].real
    vals=chebval(np.r_[-1,1,z[abs(z)<1]],c)
    lo,hi=vals.min(),vals.max()
    if check:
        mesh=chebval(np.cos(np.arange(8193)*np.pi/8192),c)
        assert max(abs(lo-mesh.min()),abs(hi-mesh.max()))<1e-6
    return (hi-lo)/(hi+lo)

def branch(r,K=k0,n=5,A=.26,sign=1,rt=3e-9,mu=mu,direct=0):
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
        c=contrast(b) if use_peak else 2*np.convolve(b,b)[2*n+1].real
        return np.r_[c-target,np.imag(B[n+1:]/B[n]*(1j)**np.arange(1,n+1))]
    use_peak=False
    target=A if direct>=0 else .2805
    sol=root(shoot,np.r_[target/4,np.zeros(n-1),K])
    assert np.max(abs(sol.fun))<1e-8 and sol.x[0]>1e-4
    if direct:
        initial=contrast(init(sol.x[:-1]),True)
        print("old D, extrema",target,round(initial,8))
        use_peak=True
        for target in np.linspace(initial,A,4)[1:]:
            x=sol.x.copy()
            sol=root(shoot,x,tol=2e-11)
            assert np.max(abs(sol.fun))<1e-8
            assert np.max(abs(sol.x-x))<.015
        assert abs(contrast(init(sol.x[:-1]),True)-A)<1e-8
    nu,b=shoot(sol.x,True)
    K=sol.x[-1]
    C=2*np.convolve(b,b[::-1].conj())[2*n+1].real
    if direct:
        print("new D, extrema, b4",round(C,9),round(contrast(b),9),round(b[n+4].real,9))
        samples=solve_ivp(source,[0,T/4],b,method='DOP853',t_eval=np.linspace(0,T/4,65),
                          rtol=rt,atol=rt*1e-2).y.T
        ext=np.array([contrast(v) for v in samples])
        print('quarter-cycle sample peak, index, end',round(ext.max(),8),np.argmax(ext),round(ext[-1],7))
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
    def signals(V,q=0,width=0.,peak=.5):
        U=1j*np.column_stack((np.r_[b,-b],np.r_[m*b,m*b]))
        ref=b
        out=[]
        J=np.arange(-2*n,2*n+1)
        v=np.stack((np.ones(len(J)),(-1.)**J))
        dd=v @ (-J*J*np.convolve(b,b)*np.exp(-.5*(width*J)**2))
        for _ in range(10):
            dk=np.convolve(ref,U[:h,1]+U[h:,1])
            disp=((dk[2*n+1]-dk[2*n-1])/1j).real/C
            if q:
                assert dd[0].real<0 and dd[1].real>0
                vals=(v @ np.convolve(b,b)).real
                assert abs((vals[0]-vals[1])/vals.sum()-contrast(b))<1e-8
                shift=(v @ (1j*(J+q/K)*dk*np.exp(-.5*(width*(J+q/K))**2)))/dd
                disp=(peak*shift[0]+(1-peak)*shift[1]).real
            out.append([(ref @ (U[:h,0]+U[h:,0])).real,disp])
            U=V @ U
        if q:
            if not width: assert abs(out[0][1]-1)<1e-9
            assert out[0][1]>.1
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
def response(Z,Q,M,positions):
    k,nu,b,F,R=Z
    q=Q*np.sqrt(hm/M)
    V=F(q)[3]
    a=R(V)
    return np.array([a[0],a[1],R(F(0,q)[3])[0]]+([R(V,q)[1]] if positions else []))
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
def estimates(Z,qs,M,positions=False):
    stats=[]
    a=np.array([response(Z,Q,M,positions) for Q in qs])
    for j in ([1,3] if positions else [1]):
        if positions: print('harmonic' if j==1 else 'extremum displacement')
        for count in (7,10):
            data=np.stack([fit3(y[[0,j,2]],Q,count) for Q,y in zip(qs,a)])
            x=np.array(qs)**2
            u,v,k=np.average(data[:,:,0],axis=0,weights=x)
            beta=u*u+v*v-k*k
            fs=u*u*v*v/(k*k*beta)
            print(count,np.round([u,v,k,beta,fs],4),np.round(data[:,:,1].max(axis=0),3))
            stats.append([u,v,k,beta,fs])
    return np.array(stats)

def run(r,contrast,sign,n,delta,rt,M,fit=True,direct=0,q=.00045):
    k=np.sqrt(2*((1+(2*np.pi*.22/M)**2)**.5-1))
    Z=branch(r,k,n=n,A=contrast,sign=sign,mu=M,rt=rt,direct=direct)
    K,nu,b,F,R=Z
    print('run sign r contrast modes mu_Hz kc',sign,r,contrast,n,round(M/(2*np.pi)*1000,3),round(K,7))
    coeff,c2=coefficients(r,K,b,M,sign,h=delta,rt=rt)
    print('A C B chi B/chi mixed_err ',*('%.7g'%x for x in coeff))
    assert abs(coeff[-1])<1e-5
    print('squared speeds',*('%.7g'%x for x in np.sort(c2)),'perp speed %.6g'%np.sqrt(coeff[0]*M*hm))
    a,g,e,V=F(0.)
    print('closure %.2g zero-q max growth in 1/ms %.5g'%(e,M*g))
    assert e<5e-8
    z,g,e,V=F(q)
    val=(z[:4]**2*hm*M/q**2)
    err=np.max(abs(np.sort(val)-np.repeat(np.sort(c2),2)))
    print('direct squared slopes',np.round(np.sort(val.real),5),'err %.3g'%err)
    assert err<.08
    out=np.r_[K,coeff[:4],np.sort(c2)]
    if fit:
        D=estimates(Z,[.15,.20,.25,.30,.35],M,positions=(direct==1 and sign==-1))
        return out,D
    return out,None

def readout(r,D):
    M=mu
    k=np.sqrt(2*((1+(2*np.pi*.22/M)**2)**.5-1))
    Z=branch(r,k,n=7,A=D,sign=-1,mu=M,rt=3.e-11,direct=1)
    K,nu,b,F,R=Z
    qs=np.array([.15,.20,.25,.30,.35])
    cols=[]
    for Q in qs:
        q=Q*np.sqrt(hm/M)
        V=F(q)[3]
        cols.append((q,V,R(V)[0],R(F(0,q)[3])[0]))
    values=[]
    for width,weight in [(0,.5),(0,0.),(0,1.),(.25,.5),(.5,.5),(.75,.5),(1.,.5)]:
        raw=np.array([[a,R(v,q,width,weight)[1],b1] for q,v,a,b1 in cols])
        A=np.stack([fit3(y,Q,7) for Q,y in zip(qs,raw)])
        u,l,y=np.average(A[:,:,0],axis=0,weights=qs**2)
        beta=u*u+l*l-y*y
        fs=(u*l/y)**2/beta
        lo=[]
        for i in range(len(qs)):
            v=np.arange(len(qs))!=i
            c,d,e=np.average(A[v,:,0],axis=0,weights=qs[v]**2)
            lo.append(c*c+d*d-e*e)
        print('readout r width peak-weight lattice beta fs max-residual leave-one-Q-out beta min max',*('%.5f'%z for z in [r,width,weight,l,beta,fs,max(A[:,1,1]),min(lo),max(lo)]),flush=True)
        values.append(beta)
    return values
if __name__=='__main__':
    print('Nominal 300 Hz chemical potential. Strobe extrema calibration and Bloch check.')
    enhanced=[]
    for r,d0 in [(.22,.23),(.3,.25),(.4,.31)]:
        x,F=run(r,d0,-1,7,1e-6,3e-11,mu,direct=1,q=.00008)
        v=readout(r,d0)
        assert abs(F[2,3]-v[0])<1.e-6
        enhanced.append(v)
    assert np.all(np.diff(np.array(enhanced)[:,0])>0)
    print('nominal comparison passed')
