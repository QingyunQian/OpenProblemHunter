# SPDX-License-Identifier: Apache-2.0
"""Conditional risk for a deterministic, possibly aligned octupole."""
import numpy as np
import sys,csv
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scipy.optimize import minimize
from counts import sky,design,estimator,nominal,dip,stats,q95,mahal
def instance(G,m):
    A=estimator(G,m)
    R=np.zeros((7,64))
    R[:,9:16]=np.eye(7)
    R[:,:4]=-np.linalg.solve(G[:4,:4],G[:4,9:16]).T
    H=R @ G @ R.T
    T=A @ G[:,9:16]
    assert np.linalg.eigvalsh(H).min()>100
    return A,R,H,T
def solution(G,m,s,S):
    A,R,H,T=instance(G,m)
    K=np.linalg.solve(np.eye(7)+m*s*s*H @ S,T.T).T
    B=A-m*s*s*K @ S @ R
    v0=np.trace(B @ G @ B.T)/m
    L=K.T @ K*s*s
    np.testing.assert_allclose(B @ G[:,9:16],K,atol=3e-12)
    np.testing.assert_allclose(B @ G[:,:4],np.eye(4)[1:],atol=3e-12)
    return B,v0+np.sum(S*L),v0+np.linalg.eigvalsh(L)[-1],L
def solve(G,m,s):
    # Parametrize a PSD matrix with unit trace. Any optimizer supported
    # on a positive top eigenspace of K^T K has rank at most 3.
    A,R,H,T=instance(G,m)
    def objective(x):
        Y=x.reshape(3,7)
        P=Y.T @ Y
        a=np.trace(P)
        S=P/a
        K=np.linalg.solve(np.eye(7)+m*s*s*H @ S,T.T).T
        L=K.T @ K
        B=A-m*s*s*K @ S @ R
        val=np.trace(B @ G @ B.T)/(m*s*s)+np.sum(S*L)
        grad=2/a*(Y @ L-np.sum(S*L)*Y)
        return -val,-grad.ravel()
    opt=minimize(objective,(T/np.linalg.norm(T)).ravel(),method="L-BFGS-B",jac=True,
                 options=dict(gtol=1e-12,ftol=2e-16,maxiter=1000,maxls=50))
    Y=opt.x.reshape(3,7)
    Y=Y/np.linalg.norm(Y)
    B,lower,upper,L=solution(G,m,s,Y.T @ Y)
    assert upper/lower<1+2e-7,(lower,upper)
    return Y,B,lower,upper
def worst(G,m,s,B):
    return np.trace(B @ G @ B.T)/m+s*s*np.linalg.norm(B @ G[:,9:16],2)**2
def rows():
    Z=design(sky("paired"))
    G=Z.T @ Z
    for h,mult in enumerate((.25,1.,4.)):
        m=nominal*mult/(3*128**2)
        for i,s in enumerate((.0015,.006)):
            Y,B,lower,upper=solve(G,m,s)
            fits=[estimator(G,m),estimator(G,m,[3]),
                  estimator(G,m,rms=np.array([0,s,0,0,0,0])),B]
            print(mult,s,"dual",lower*1e6,"upper",
                  [round(float(worst(G,m,s,b)*1e6),6) for b in fits],
                  "singular",np.linalg.svd(B @ G[:,9:16],compute_uv=False),flush=True)
            yield h,i,mult,s,Z,G,m,Y,fits
def simulate():
    out=[]
    for h,i,mult,s,Z,G,m,Y,fits in rows():
        rng=np.random.default_rng([20261225,6488,h,i])
        # This deliberately aligns a single sky with the dipole-only
        # leakage direction, the same sky for all four fits.
        d=np.linalg.svd(fits[0] @ G[:,9:16],full_matrices=False)[2][0]
        if d[np.argmax(abs(d))]<0:d=-d
        sky0=1.+Z[:,1:4] @ dip+Z[:,9:16] @ (s*d)
        assert sky0.min()>.90
        y=np.hstack([Z.T @ (rng.poisson(m*sky0[:,None],size=(len(Z),40))/m-1)
                     for j in range(100)])
        for name,B in zip(("1","13","match","aligned"),fits):
            e=B @ y-dip[:,None]
            K=B @ G[:,9:16]
            bias=s*K @ d
            C=B @ G @ B.T/m
            L=C+s*s/7*K @ K.T
            N=B @ Z.T
            np.testing.assert_allclose((N*sky0) @ N.T/m,C,rtol=1e-10,atol=1e-17)
            jump=np.max(np.sqrt(mahal(N,C)))/m
            rho=np.linalg.norm(dip)+np.sqrt(7)*s
            assert 3.3*jump<3
            Q=C*((1+rho)/(1-3.3*jump/3))
            bound=3.57+s*np.linalg.norm(np.linalg.solve(np.linalg.cholesky(Q),K),2)
            loss=(e**2).sum(axis=0)
            risk=bias @ bias+np.trace(C)
            se=loss.std(ddof=1)/np.sqrt(len(loss))
            assert abs(loss.mean()-risk)<6*se
            assert np.all(abs(e.mean(axis=1)-bias)<6*np.sqrt(np.diag(C)/len(loss)))
            out.append([mult,s,name,risk,worst(G,m,s,B),loss.mean(),se,*bias,*e.mean(axis=1),
                        *stats(C),*stats(np.cov(e)),np.mean(mahal(e,C)<=q95),
                        np.mean(mahal(e,L)<=q95),np.mean(mahal(e,Q)<=bound**2),bound])
    with open("aligned.csv","w",newline="") as f:
        wr=csv.writer(f,lineterminator="\n")
        cols=("density rms fit risk worst mc_risk se_risk bx by bz mc_bx mc_by mc_bz "
              "cx cxy cxz cy cyz cz mc_cx mc_cxy mc_cxz mc_cy mc_cyz mc_cz "
              "cover_noise cover_isotropic cover_bound radius").split()
        wr.writerow(cols)
        for row in out:
            assert len(row)==len(cols)
            wr.writerow([(v if isinstance(v,str) else "%.12g"%v) for v in row])

if __name__=="__main__":simulate()
