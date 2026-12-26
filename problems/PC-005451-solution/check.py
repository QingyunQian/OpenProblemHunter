# SPDX-License-Identifier: Apache-2.0
"""Overdamped MK and 3D hard-sphere closures with a radial k cutoff and a larger propagation grid."""
import numpy as np
from scipy.special import jv, roots_jacobi
from scipy.interpolate import CubicSpline

def vertex(d,N=80,K=60,Q=2,ng=24):
    q=np.arange(Q*N+1)*K/N
    k=q[1:N+1]
    w=k*jv(d/2,k)**2*(K/N)
    w[-1]*=.5
    norm=w.sum()
    w/=norm
    z,h=roots_jacobi(ng,(d-3)/2,(d-3)/2)
    h*=z*z
    h/=h.sum()
    # cubic interpolation on q, with even extension through q=0
    n=len(q)
    T=np.zeros((n,len(k),n))
    for i,y in enumerate(q):
        p=np.sqrt(np.maximum(y*y+k[:,None]**2-2*y*k[:,None]*z,0))*N/K
        j=p.astype(int)
        f=p-j
        for a,b in [(-1,-f*(f-1)*(f-2)/6),(0,(f+1)*(f-1)*(f-2)/2),
                    (1,-(f+1)*f*(f-2)/2),(2,(f+1)*f*(f-1)/6)]:
            col=abs(j+a)
            mask=col<n
            row=np.broadcast_to(np.arange(N)[:,None],j.shape)
            T[i]+=np.bincount((row*n+col)[mask],(w[:,None]*b*h)[mask],minlength=N*n).reshape(N,n)
    mat=T.reshape(n,-1)
    def evaluate(F):
        return mat @ (F[1:N+1,None]*F[None,:]).ravel()
    return q,w,norm,evaluate
def critical(d,N=64,K=60,Q=1,ng=24):
    q,w,norm,V=vertex(d,N,K,Q,ng)
    l,h=0.,5*d*d
    for _ in range(14):
        rho=(l+h)/2
        F=np.ones(len(q))
        for j in range(600):
            M=rho*norm*V(F)
            new=M/(M+q*q)
            if new[1]<1.e-7 or np.max(abs(new-F))<1.e-8:
                break
            F=new
        if new[1]<1.e-7:
            l=rho
        else:
            h=rho
    return h
def hard_vertex(phi,N,K,Q,ng):
    rho=6*phi/np.pi
    q=np.arange(Q*N+1)*K/N
    k=q[1:N+1]
    r,g=np.polynomial.legendre.leggauss(128)
    r=(1+r)/2
    c=(-((1+2*phi)**2)*(1+phi*r**3/2)+6*phi*(1+phi/2)**2*r)/(1-phi)**4
    grid=np.linspace(0,3*K+1,3601)
    C=CubicSpline(grid,np.sinc(grid[:,None]*r/np.pi) @ (2*np.pi*g*r*r*c))
    S=1/(1-rho*C(q))
    ck=C(k)
    sk=S[1:N+1]
    radial=rho*k**2*K/(2*np.pi**2*N)
    radial[-1]*=.5
    w=radial*k*k*sk*ck**2/3
    M=w.sum()
    w/=M
    z,h=np.polynomial.legendre.leggauss(ng)
    h/=2
    n=len(q)
    T=np.zeros((n,N,n))
    U=np.zeros_like(T)
    kz=k[:,None]*z
    for i,y in enumerate(q):
        p=np.sqrt(np.maximum(y*y+k[:,None]**2-2*y*kz,0))
        cp=C(p)
        sp=1/(1-rho*cp)
        v=(cp+kz*(ck[:,None]-cp)/y) if y else (ck[:,None]+kz*z*C(k,1)[:,None])
        u=(radial*sk)[:,None]*sp*(y*v)**2*h/(2*M)
        w0=3*w[:,None]*h*z*z
        p*=N/K
        j=p.astype(int)
        f=p-j
        for a,b in [(-1,-f*(f-1)*(f-2)/6),(0,(f+1)*(f-1)*(f-2)/2),
                    (1,-(f+1)*f*(f-2)/2),(2,(f+1)*f*(f-1)/6)]:
            col=abs(j+a)
            mask=col<n
            row=np.broadcast_to(np.arange(N)[:,None],j.shape)
            ind=(row*n+col)[mask]
            for A,W in ((T,w0),(U,u)):
                A[i]+=np.bincount(ind,(b*W)[mask],minlength=N*n).reshape(N,n)
    T,U=T.reshape(n,-1),U.reshape(n,-1)
    def V(F):
        Fs,Fc=F[:n],F[n:]
        c=Fc[1:N+1,None]
        return np.r_[T @ (c*Fs[None,:]).ravel(), U @ (c*Fc[None,:]).ravel()]
    return q,w,M,S,V
def solve(d,rho,N=60,K=60,Q=2,ng=20,Y=12,L=480,hard=False):
    if hard:
        q,w,M,S,V=hard_vertex(rho,N,K,Q,ng)
    else:
        q,w,norm,V=vertex(d,N,K,Q,ng)
        M=rho*norm
    r=q*q/M
    x=r[1:N+1]
    h=Y/L
    n=len(q)
    rates=np.r_[r,r/S] if hard else r
    F=np.ones(len(rates))
    mem=np.empty((L+1,len(F)))
    DF=np.zeros_like(mem)
    mem[0]=V(F)
    # A, B, concavity, radial residual, angular curvature
    dy=np.zeros((L+1,5))
    y=np.zeros_like(dy)
    ker=np.zeros((L+1,3))
    tbar=np.zeros(L+1)
    den=1/h+.5
    for i in range(1,L+1):
        fv=mem[1:i]
        hist=np.einsum('ij,ij->j',fv,DF[i-1:0:-1])
        DF[i]=(-rates*F-hist)/(1/h+(mem[0]+rates)/2)
        F+=DF[i]
        mem[i]=V(F)
        spl=CubicSpline(r,F[:n])
        # derivative with respect to squared scaled wave number
        ker[i,0]=mem[i,0]
        wf=w*(F[n+1:n+1+N] if hard else F[1:N+1])
        ker[i,1]=wf @ spl(x,1)
        ker[i,2]=6/(d+2)*((wf*x) @ spl(x,2))
        old=dy[i-1:0:-1]
        a=old[:,0]
        m,tr,tc=ker[1:i].T
        H=m @ old
        dy[i,0]=(1-H[0])/den
        tbar[i]=y[i-1,0]+dy[i,0]/2
        As=y[1:i,0]
        src=np.array([tbar[i]+(tr+tc) @ a,
                  ((tbar[i]-tbar[i-1:0:-1]-As)*m) @ a,
                  (tr+As*m) @ a,tc @ a])
        dy[i,1:]=(src-H[1:])/den
        y[i]=y[i-1]+dy[i]
    comps=2*y[1:,2:]/y[1:,:1]**2
    alpha=2*y[1:,1]/y[1:,0]**2-1
    assert max(abs(alpha-comps.sum(1)))<1.e-9
    # The first grid modes should also agree with the propagated moments.
    # Compare the small-q change to the leading MSD term.
    eps=abs((F[1]-1)/r[1]+y[-1,0]-r[1]*y[-1,1])/y[-1,0]
    assert eps<.001, eps
    return np.arange(1,L+1)*h,alpha,comps,float(w @ x)/(d+2)-1/12,M


def audit_collective():
    # Compute the unscaled collective kernel without the vertex table or
    # interpolation. For q=8 and unit correlators all p stay on the grid.
    phi=.51
    rho=6*phi/np.pi
    N,K,ng=60,60,64
    qs,w,M,S,V=hard_vertex(phi,N,K,2,ng)
    mem=V(np.ones(2*len(qs)))
    assert abs(mem[0]-1)<2e-12 and mem[len(qs)]==0
    k=qs[1:N+1,None]
    q=qs[8]
    z,h=np.polynomial.legendre.leggauss(ng)
    r,g=np.polynomial.legendre.leggauss(192)
    r=(r+1)/2
    val=(-((1+2*phi)**2)*(1+phi*r**3/2)+6*phi*(1+phi/2)**2*r)/(1-phi)**4
    def c(t):
        return np.sinc(t[...,None]*r/np.pi) @ (2*np.pi*g*r*r*val)
    p=np.sqrt(q*q+k*k-2*q*k*z)
    ck,cp=c(k),c(p)
    proj=k*z*ck+(q-k*z)*cp
    integrand=k*k*proj**2/((1-rho*ck)*(1-rho*cp))
    integrand[-1]*=.5
    direct=rho*(K/N)*np.sum(integrand*h)/(8*np.pi**2)
    table=M*mem[len(qs)+8]
    assert abs(table/direct-1)<3e-6,(table,direct)
    print('initial HS kernels, self(0) / M, collective(0), collective(8), direct(8)',
          *['%.8f'%x for x in (mem[0],mem[len(qs)],table,direct)],flush=True)

if __name__=='__main__':
    audit_collective()
    dens={3:22.1,4:31.8,5:42.3,6:53.4,8:77.,12:128.7,16:185.2,20:245.8}
    print('d, estimated threshold, density used')
    for d,rho in dens.items():
        estimate=critical(d,60)
        print(d,round(estimate,4),rho,flush=True)
        assert abs(estimate-rho)<.1
    vals=[]
    print('d K N steps  M    Taylor  alpha(2) alpha(12)   concavity   radial   angular')
    for d,rho in dens.items():
        grids=[(60,60,480,20)]
        if d in (3,4,5,8,12,20):
            grids.extend([(60,90,960,32),(90,90,960,24)])
        ref=0
        for K,N,L,ng in grids:
            norm=vertex(d,N,K,1,ng)[2]
            ref=ref or norm
            T,A,C,c,M=solve(d,rho,N,K,2,ng,12*norm/ref,L)
            values=[M,c,A[L//6-1],A[-1],*C[-1]]
            print(d,K,N,L,*['%.7f'%v for v in values],flush=True)
            if N==60:
                vals.append(A[-1])
            if K==60:
                assert abs(A[-1]-vals[-1])<.0003
            assert (A[-1]<0)==(d>=4)
            assert C[-1,0]<0 and C[-1,2]>0 and C[-1,1]+C[-1,2]>-.04
    assert np.all(np.diff(vals)<0)
    # Independent quadrature of the limiting double convolution.
    from scipy.integrate import quad
    for y in (.5,1.,2.,4.,8.):
        a=lambda t:-np.expm1(-t)
        rhs=lambda t:a(t)-quad(lambda s:a(t-s)*np.exp(-s),0,t)[0]
        B=quad(lambda t:np.exp(t-y)*rhs(t),0,y)[0]
        assert abs(2*B/(a(y)**2)-(y/(2*np.sinh(y/2)))**2)<1.e-10
        print('limit',y,'%.8f'%(2*B/a(y)**2-1))
    print('HS d=3 PY .51  N, ng, steps, M, Taylor, alpha, contributions at y=12')
    for n,ng,t in [(60,32,240),(90,32,480),(120,32,480),(120,64,960)]:
        y,a,c,tc,M=solve(3,.51,N=n,K=60,Q=2,ng=ng,Y=12,L=t,hard=True)
        assert c[-1,0]<0 and a[-1]<0 and c[-1,2]>0
        print(n,ng,t,*['%.7f'%v for v in (M,tc,a[-1],*c[-1])],flush=True)
