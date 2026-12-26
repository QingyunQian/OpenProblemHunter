# SPDX-License-Identifier: Apache-2.0
"""Generate eigenpair candidates. Validation uses independent integer arithmetic."""
import numpy as np
import scipy.linalg as la
import waves
import sys
from pathlib import Path

def even(N):
    i=np.arange(N*N)
    j=(-((i//N))%N)*N+(-(i%N)%N)
    rep=i[i<=j]
    inv=j[rep]
    weight=np.where(rep==inv,1.,np.sqrt(2.))
    return rep,inv,weight

def matrix(N,K):
    p,_,h,mask=waves.setup(N,K/1000)
    rep,inv,w=even(N)
    m=len(w)
    h=h.ravel()[rep]
    p=p.ravel()[rep]*w*h.conj()
    d=mask[0].ravel()[rep]
    T=np.exp(1j*np.pi*((np.arange(N)**2)%(2*N))/N)
    i,j=rep//N,rep%N
    S=np.empty((m,m),complex,order='F')
    for start in range(0,m,64):
        a=slice(start,start+64)
        b=i[a,None];c=j[a,None]
        v=T[(b-i)%N]*T[(c-j)%N].conj()+T[(b+i)%N]*T[(c+j)%N].conj()
        S[:,a]=(v*(h*w)[a,None]*(h*w)[None,:]/(2*N)).T
    return S,p,d

def solve(N,K,correct=True):
    S,p,d=matrix(N,K)
    m=S.shape[0]
    rot=np.exp(.378j)
    A=rot.real*S.real-rot.imag*S.imag
    x,V=la.eigh(A,driver="evd",overwrite_a=True)
    del A
    Y=S@V
    # In each close cluster of real parts, resolve imaginary parts as well.
    indices=np.r_[0,1+np.flatnonzero(np.diff(x)>1.e-5),m]
    for i,j in zip(indices,indices[1:]):
        if i+1==j:continue
        B=(V[:,i:j].T@(rot*Y[:,i:j])).imag
        _,W=la.eigh(B)
        V[:,i:j]=V[:,i:j]@W
        Y[:,i:j]=Y[:,i:j]@W
    if correct:
        # One Jacobi correction using the full complex separations.
        G=V.T@Y
        del Y
        z=G.diagonal().copy()
        D=np.empty((m,m))
        for i in range(0,m,64):
            a=slice(i,i+64)
            diff=z[None,:]-z[a,None]
            diff[diff==0]=1
            D[a]=(G[a]/diff).real
        del G
        np.fill_diagonal(D,0.)
        D=(D-D.T)/2
        V+=V@D
        del D
        V/=np.linalg.norm(V,axis=0)
        Y=S@V
    z=np.einsum('ij,ij->j',V,Y)
    z/=abs(z)
    res=np.linalg.norm(Y-z*V,axis=0)
    del Y,S
    x=np.argsort(np.angle(z))
    g=np.abs(np.roll(z[x],1)-z[x])
    gap=np.empty_like(res)
    gap[x]=np.minimum(g,np.roll(g,-1))
    assert abs(np.linalg.norm(p)-1)<2e-13
    e=np.sum(V[d,:]**2,axis=0)
    w=abs(p.conj()@V)**2
    assert abs(w.sum()-1)<1.e-8
    print("spectral",N,K,m,"closed %.10f | min d %.4g | min gap %.4g | max res %.4g | max r/g %.4g | max r/(g*sqrt(d)) %.4g | IPR %.5g"%(w@e,e.min(),g.min(),res.max(),max(res/gap),max(res/gap/np.sqrt(e)),w@w),flush=True)
    return z,V,e,w,res,gap
if __name__=="__main__":
    for N in map(int,sys.argv[1:]):
        for K in [280,290]:solve(N,K)
