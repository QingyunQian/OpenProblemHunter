"""Optional independent local stability diagnostic on the two coarser grids.
Use one BLAS thread. Eliminate the Stokes increment before dense thermal eigensolve.
"""
import numpy as np
from scipy.sparse.linalg import splu
from scipy.linalg import eigvals
import convection
original=convection.grid
def stability_grid(N):
    solve,residual,start,up=original(N)
    def test(y,params,mode='jac'):
        v=residual(y,params,mode)
        if mode=='measure':
            r,J=residual(y,params)
            m=(N-1)**2
            L=splu(J[:m,:m].tocsc())
            H=J[m:,m:].toarray()-J[m:,:m]@L.solve(J[:m,m:].toarray())
            weights=np.ones(N+1)
            weights[[0,-1]]=.5
            H*=(-N*N/np.tile(weights,N-1))[:,None]
            lam=eigvals(H,overwrite_a=True,check_finite=True)
            a=lam[np.argmax(lam.real)]
            return [a.real,abs(a.imag),np.linalg.norm(r)]
        return v
    return solve,test,start,up
if __name__=='__main__':
    convection.grid=stability_grid
    import builtins
    def emit(first,*values,**kwargs):
        if isinstance(first,str):
            builtins.print("N Ra H Y growth abs_frequency residual",**kwargs)
        else:
            builtins.print(first,*values,**kwargs)
    convection.print=emit
    convection.go([24,48])
