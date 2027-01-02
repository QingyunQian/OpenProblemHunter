"""2-D infinite-Prandtl roll equilibria, centered fluxes and variational Stokes.
Requires Python 3, NumPy, SciPy. Run with one BLAS thread. No data files needed.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.interpolate import RectBivariateSpline
import sys
from math import pi
D=sp.diags
def grid(N):
    h=1/N
    n=N+1
    A=sp.eye(n*n,format='csr')
    j,i=np.mgrid[0:n,0:n]
    inside=((i>0)&(i<N)&(j>0)&(j<N)).ravel()
    ps=A[inside].T.tocsr()
    th=A[((j>0)&(j<N)).ravel()].T.tocsr()
    B=1-j.ravel()*h
    # Rows at cell centers. E is twice the mixed derivative.
    ll,lr,ul,ur=[(A[(j0*n+i0).ravel()]@ps).tocsr()
                 for i0,j0 in [(i[:-1,:-1],j[:-1,:-1]),(i[:-1,1:],j[:-1,1:]),
                              (i[1:,:-1],j[1:,:-1]),(i[1:,1:],j[1:,1:])]]
    C=(ll+lr+ul+ur)*.25
    I=A[np.arange(n*n).reshape(n,n)[:-1,:-1].ravel()]
    def move(a):return A[I.indices+a]
    Q=(I+move(1)+move(n)+move(n+1))*.25
    E=(ll+ur-lr-ul)*(2/h**2)
    ix=np.flatnonzero(inside)
    G=(A[ix-1]+A[ix+1]-A[ix-n]-A[ix+n])@ps/h**2
    # Horizontal and vertical volume transports through dual faces.
    node=np.arange(n*n).reshape(n,n)
    left=node[:,:-1].ravel()
    low=node[:-1,:].ravel()
    out=sp.vstack((A[left]-A[left+1],A[low]-A[low+n]),format='csr')
    avg=sp.vstack(((A[left]+A[left+1])*.5,(A[low]+A[low+n])*.5),format='csr')
    cells=np.arange(N*N).reshape(N,N)
    P=sp.eye(N*N,format='csr')
    zero=sp.csr_matrix((N,N*N))
    Fx=sp.vstack((zero,P))-sp.vstack((P,zero))
    # Put zero streamfunction on every wall; transpose the cell layout for x differences.
    V=P[cells.T.ravel()]
    Fz=(sp.vstack((V,zero))-sp.vstack((zero,V))).tocsr()[np.arange(n*N).reshape(n,N).T.ravel()]
    F=sp.vstack((Fx@C,Fz@C),format='csr')
    assert abs(out.T@F).max()<1e-13
    W=F[len(left):].T@avg[len(left):]*h
    wx=np.ones(n);wx[0]=wx[-1]=.5
    mass=np.outer(wx,wx).ravel()*h*h
    L=out.T@D(np.r_[np.repeat(wx,N),np.tile(wx,N)])@out
    S=Q@ps
    # Center averages of squared shear use zero shear at the four free-slip walls.
    contrast=np.log(100.)
    def residual(y,params,mode='jac'):
        Ra,H,Y,beta=params
        f=y[:ps.shape[1]]
        T=B+th@y[ps.shape[1]:]
        e=E@f;g=G@f
        q2=e**2+S@(g**2)
        eta0=np.exp(beta*(1-Q@T))
        a=np.maximum(eta0-1,0.)
        r=1/np.sqrt(1+q2*(a/Y)**2)
        mu=1+a*r
        vel=F@f;temp=avg@T
        rs=h*h*(E.T@(mu*e)+G.T@((S.T@mu)*g))-Ra*(W@T)
        rt=L@T+out.T@(vel*temp)-H*mass
        v=np.r_[rs,th.T@rt]
        if mode=='res':return v
        if mode=='measure':
            psi=(ps@f).reshape(n,n)
            wc=vel[len(left):].reshape(N,n)/h/wx[None,:]
            uc=vel[:len(left)].reshape(n,N)/h/wx[:,None]
            vrms=np.sqrt(h*h*(np.sum(wc**2*wx[None,:])+np.sum(uc**2*wx[:,None])))
            vs=(4*psi[-2]-psi[-3])/(2*h)
            mob=np.sqrt(np.sum(wx*vs**2)*h)/vrms
            top=-sum(rt[-n:]);bottom=sum(rt[:n]);q=f@(W@T)
            power=h*h*mu@q2/Ra
            err=max(abs(top-bottom-H),abs(top-1-H/2-q),abs(power-q))
            assert err<3.e-6 and q>.005,(N,params,err,q)
            return np.array([q,top,bottom,mob,np.mean(q2*(a/Y)**2>1),T.min(),T.max(),err])
        J=D(e)@E+S@D(g)@G
        K=h*h*(E.T@D(mu)@E+G.T@D(S.T@mu)@G-J.T@D((a*r)**3/Y**2)@J)
        M=(-Ra*W-h*h*beta*J.T@D(eta0*(eta0>1)*r**3)@Q)@th
        Z=th.T@out.T
        B1=Z@D(temp)@F
        B2=th.T@(L+out.T@D(vel)@avg)@th
        return v,sp.bmat([[K,M],[B1,B2]],format='csc')
    def solve(y,params):
        def merit(v):
            m=ps.shape[1]
            return np.linalg.norm(v[:m])/params[0]+np.linalg.norm(v[m:])
        for it in range(45):
            f,J=residual(y,params)
            norm=np.linalg.norm(f)
            if norm<max(2.e-8,3.e-8*(N/48)**3):
                return y
            delta=spsolve(J,-f)
            for l in range(14):
                trial=y+(.5**l)*delta
                if merit(residual(trial,params,'res'))<merit(f):break
            else:
                if norm<1.e-5:return y
                raise ValueError(('line search',N,params,norm))
            y=trial
        raise ValueError(('iteration',N,params,norm))
    def start():
        Ra=2200.
        amp=np.sqrt(8*pi**2*(Ra/(8*pi**4)-1))
        tt=4*pi**2*amp/Ra
        X=i*pi*h;Z=j*pi*h
        psi=amp/pi*np.sin(X)*np.sin(Z)
        pert=tt*np.cos(X)*np.sin(Z)-amp*tt/(8*pi)*np.sin(2*Z)
        y=np.r_[ps.T@psi.ravel(),th.T@pert.ravel()]
        for ra,beta in [(2200,0),(3000,.6),(4000,1.3),(5400,2),(7200,2.7),(9500,3.4),(12500,4),(15000,contrast)]:
            y=solve(y,(ra,0,1.e5,beta))
        return y
    def up(y,small):
        r=np.linspace(0,1,small+1)
        t=np.linspace(0,1,n)
        xy=y[:(small-1)**2].reshape(small-1,small-1)
        theta=y[(small-1)**2:].reshape(small-1,small+1)
        def interp(v):return RectBivariateSpline(r,r,v)(t,t).ravel()
        return np.r_[ps.T@interp(np.pad(xy,1)),th.T@interp(np.pad(theta,((1,1),(0,0))))]
    return solve,residual,start,up

def go(sizes):
    levels=[grid(N) for N in sizes]
    solve,meas,start,_=levels[0]
    b=np.log(100.)
    y=start()
    print('N Ra H Y q top bottom mobility softened Tmin Tmax error',flush=True)
    def emit(z,params):
        prev=sizes[0]
        for N,(sl,ms,st,up) in zip(sizes,levels):
            if N!=prev:z=sl(up(z,prev),params)
            v=ms(z,params,'measure')
            print(N,*params[:3],*['%.10g'%u for u in v],flush=True)
            prev=N
    for k in range(5):
        R=25000*2**(k/2)
        if k==0:y=solve(y,(20000,0,1.e5,b))
        y=solve(y,(R,0,1.e5,b))
        z=y
        for Y in [24000,12000,6000,3000,1500]:
            z=solve(z,(R,0,Y,b))
            if k%2 != ([24000,12000,6000,3000,1500].index(Y)%2):continue
            l=z
            for j in range(5):
                p=(R,j*.25,Y,b)
                if j:l=solve(l,p)
                if j%2==k%2:emit(l,p)
if __name__=='__main__':
    go([24,48,72,96])
