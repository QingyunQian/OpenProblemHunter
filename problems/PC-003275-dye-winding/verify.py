"""Annular mode and saturable dye controls, all rates in filtering units."""
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from scipy.integrate import solve_ivp

def simulate(M,sign,obstacle,*,K=20.,tau=0.,global_only=False,seed=11,tol=2.e-8):
    # Lab angular coordinate, exact polynomial convolutions without aliasing.
    m=np.arange(-M,M+1)
    D=len(m)
    size=4*M+1
    pump=np.zeros(size,dtype=complex)
    rng=np.random.default_rng(seed)
    u=.002*(rng.normal(size=D)+1j*rng.normal(size=D))
    if tau:
        u=np.r_[u,np.zeros(size)]
    times=np.arange(-9,12.001,.05)
    def integrate(u,start,stop,drive,barrier):
        def rhs(t,y):
            z=y[:D]
            density=np.convolve(z,z[::-1].conj())
            pump[2*M]=-.5 if drive else 4.
            pump[2*M+1]=4*np.exp(-3j*sign*K*t) if drive and sign else 0.
            pump[2*M-1]=pump[2*M+1].conjugate()
            if tau:
                a=y[D:]
                change=(pump-a-density-.01*np.convolve(a,density,mode='same'))/tau
            elif global_only:
                a=pump.copy()
                a[2*M]-=density[2*M]
            else:
                a=pump-density
            h=a.copy()
            if barrier:
                h[2*M+2]-=.5j*barrier
                h[2*M-2]-=.5j*barrier
            out=-(1+1j*K)*m*m*z+np.convolve(h,z,'valid')
            return np.r_[out,change] if tau else out
        sol=solve_ivp(rhs,(start,stop),u,method="DOP853",t_eval=np.linspace(start,stop,int((stop-start)*20)+1),
                      atol=tol*.001,rtol=tol)
        assert sol.success
        return sol.y
    a=integrate(u,-9.,0.,True,0.)
    b=integrate(a[:,-1],0.,4.,False,0.)
    c=integrate(b[:,-1],4.,12.,False,obstacle)
    Z=np.concatenate([a[:D,:-1],b[:D,:-1],c[:D]],axis=1)
    p=abs(Z)**2
    L=m@p/p.sum(axis=0)
    cut=180
    idx=M+sign
    margin=(2*abs(Z[idx])-np.sum(abs(Z),axis=0))/np.sqrt(p.sum(axis=0))
    post=margin[cut:]
    # Check topological winding by the argument principle on the trigonometric polynomial.
    def winding(z):
        roots=np.roots(z[::-1])
        assert np.min(abs(abs(roots)-1))>1.e-6
        return np.sum(abs(roots)<1)-M
    w=[winding(Z[:,i]) for i in (cut,cut+80,-1)]
    if sign and not global_only:
        assert min(post)>.01 and w==[sign]*3
    result=(L[cut],L[cut+80],L[-1],np.min(post),p[idx,-1]/p[:,-1].sum())
    print('M=%d q=%+d seed=%d K=%g tau=%g V=%g global=%d'%(M,sign,seed,K,tau,obstacle,global_only),
          'wind',*w,'L(0,4,12), margin, final frac',' '.join('%.7f'%z for z in result))
    return np.array(result)

if __name__=='__main__':
    gap=4.-np.sqrt(13.)
    print('post norm decay gap %.9f'%gap)
    for K in (5.,20.,80.):
        n=np.arange(-5,6)
        A=np.diag(-.5-n*n-1j*K*(n*n-3*n))+4*(np.eye(len(n),k=1)+np.eye(len(n),k=-1))
        v=np.sort(np.linalg.eigvals(A).real)
        print('drive K=%g top real parts %.7f %.7f'%(K,v[-1],v[-2]))
    for s in (11,18,37):
        simulate(3,1,0.,seed=s)
    simulate(3,-1,.12)
    simulate(3,0,0.)
    simulate(3,1,.12,global_only=True)
    a=simulate(3,1,.12)
    b=simulate(5,1,.12)
    c=simulate(5,1,.12,tol=1.e-9)
    print('tolerance effect %.3e, cutoff effect %.3e'%(max(abs(b-c)),max(abs(a-b))))
    simulate(3,1,.12,tau=.005)
