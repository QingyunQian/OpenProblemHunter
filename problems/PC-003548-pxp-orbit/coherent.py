# SPDX-License-Identifier: Apache-2.0
"""Resolve coherent error vectors in the staggered real gauge."""
import numpy as np
from scipy.special import jv
from scipy.integrate import simpson
from scipy.linalg import expm

def coherent(H,h,amps,lev,j0,coord,obs,refine=False):
    theta,c,dc,v,t=coord
    n=len(h)
    # In layer j, d is the part of H|j+1> orthogonal to |j>.
    nxt=np.r_[h,0]
    d=(H@(amps*(lev%2==1)))*(lev%2==0)+(H@(amps*(lev%2==0)))*(lev%2==1)
    # Forward action from layer j-1 is exactly h[j-1] |j>.
    d-=amps*(nxt[lev]+np.r_[0,h][lev])
    a=H.tocoo()
    K=H.copy()
    assert np.array_equal(K.indices,a.col)
    K.data*=(lev[a.col]-lev[a.row])/float(n)
    seed=(lev==0).astype(float)
    assert seed[j0]==1
    residual=-dc*v
    residual[1:]+=h[:,None]*c[:-1]
    residual[:-1]-=h[:,None]*c[1:]
    m=int(np.ceil(n*t[-1]*1.65))+36+(20 if refine else 0)
    # The two real columns are the tangential-space (Jacobi subspace)
    # and orthogonal contributions. Third column is the exact endpoint.
    J=jv(np.arange(m+1)[:,None],n*t)
    u=(theta[1]-theta[0])/3*np.ones_like(theta)
    u[1:-1:2]*=4
    u[2:-1:2]*=2
    A=-(J*(u/v))@residual.T
    B=(J*(u/v))@np.vstack([c[1:],np.zeros_like(t)]).T
    p1=np.zeros((len(lev),3));p2=np.zeros_like(p1)
    for r in range(m,-1,-1):
        vec=np.column_stack([amps*A[r,lev],d*B[r,lev],seed*J[r,-1]])
        cur=(1+(r>0))*(vec+K@p1)+p2
        p2,p1=p1,cur
    di,do,final=cur.T
    assert abs(final[j0]-obs[2])<1.e-10 and abs(final@final-1)<1.e-10
    diff=np.linalg.norm(di+do-final+seed)
    assert diff<1.e-7,diff
    return np.array([np.linalg.norm(di),np.linalg.norm(do),2*di@do,
                     di[j0],do[j0],np.linalg.norm(final-seed)])
    
def monodromy(H,lev,amps,coord,I):
    # On L=10 compare the analytic linearization to the energy Hessian
    # on the two transverse coordinates, using a legal orbit-sector vector
    # from the one-spin space outside the reduced block (zero energy mean).
    theta,c,dc,v,t=coord
    G=amps*(-1j)**lev
    k=12.
    for r in [350,735,1127,1467,2048,2318,3033]:
        psi=G*c[lev,r]
        R=H@psi-1j*v[r]*G*dc[lev,r]
        rho=np.vdot(R,R).real
        assert abs(np.vdot(psi,R))<1.e-12
        def E(z,a,b):
            q=psi+.5*(a*z*z+b*abs(z)**2)*R
            return np.vdot(q,H@q).real/(np.vdot(q,q).real+abs(z)**2)
        eps=1.e-5
        for a,b in [(k,0),(0,k)]:
            for z in [eps,1j*eps,(1+1j)*eps]:
                assert abs((E(z,a,b)-E(0,a,b))/eps**2-rho*
                           (a*(z*z).real+b*abs(z)**2)/eps**2)<1.e-5
    M=expm(np.array([[0.,-k],[-k,0.]])*I)
    assert abs(np.log(max(np.linalg.eigvals(M)))-k*I)<1.e-10
