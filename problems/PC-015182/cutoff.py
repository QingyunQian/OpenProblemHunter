"""One-current norm in the 250-state interaction-picture subspace, Dirichlet box."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.linalg.lapack import zgtsv
from math import pi
def run(dx,steps):
    n=round(6000/dx)-1
    x=(np.arange(1,n+1)-.5*(n+1))*dx
    diag=dx**-2-1/np.sqrt(x*x+.816**2)
    off=np.full(n-1,-.5/dx**2)
    val,U=eigh_tridiagonal(diag,off,select='i',select_range=(0,249),lapack_driver='stebz')
    w=.057
    orders=np.array([7.,8.5,10.4])
    T=40*pi/w
    dt=T/steps
    Y=np.zeros((n,4),complex,order='F')
    Y[:,0]=U[:,0]
    # Midpoint-Cayley evolution with the central difference derivative.
    # Scalar A^2/2 removed by a phase. j is canonical momentum as in Eq. 34.
    shifted=1+(.5j*dt)*(diag-val[0])
    def cn(Y,i,forward):
        t=(i+.5)*dt
        a=.053/w*np.sin(pi*t/T)**2*np.cos(w*t)
        upper=-.5/dx**2-.5j*a/dx
        up=.5j*dt*upper
        low=-up.conjugate()
        l=np.full(n-1,low if forward else -low,complex)
        h=np.full(n-1,up if forward else -up,complex)
        d=shifted.copy() if forward else shifted.conj()
        # symmetric insertion at endpoints of each unitary time step
        def add(Y):
            p=np.zeros(n,complex)
            p[1:]+=Y[:-1,0]
            p[:-1]-=Y[1:,0]
            Y[:,1:]+=p[:,None]*(.25j*dt/dx*np.exp(1j*w*orders*t))
        if forward:add(Y)
        *_,X,info=zgtsv(l,d,h,Y,overwrite_dl=True,overwrite_d=True,overwrite_du=True,overwrite_b=False)
        assert info==0
        X*=2
        X-=Y
        if forward:add(X)
        return X
    for i in range(steps):Y=cn(Y,i,True)
    for i in reversed(range(steps)):Y=cn(Y,i,False)
    e=np.linalg.norm(Y[:,0]-U[:,0])
    print('dx, steps, E0, E250, roundtrip error',dx,steps,val[0],val[-1],e,flush=True)
    assert e<1e-8
    C=U.T@Y[:,1:]
    full=np.sum(abs(Y[:,1:])**2,axis=0)-abs(C[0])**2
    for h,z,a in zip(orders,C.T,full):
        b=np.cumsum(abs(z[1:])**2)
        print(h,'I v100 v180 v250 vall',abs(z[0])**2,b[98],b[178],b[248],a,flush=True)
        assert b[-1]<=a+1e-9
if __name__=='__main__':
    for d,k in [(.5,15500),(.25,31000)]:run(d,k)
