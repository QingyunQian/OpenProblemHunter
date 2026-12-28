# SPDX-License-Identifier: Apache-2.0
"""Hard-wall continuum in a sine basis. k and -k sectors are added using particle-hole symmetry."""
import os
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):os.environ[key]="1"
import numpy as np
from numpy import pi
from pathlib import Path
import sys,time
from scipy.linalg import eigh
sx=np.array([[0.,1.],[1.,0.]])
sy=np.array([[0.,-1j],[1j,0.]])
sz=np.diag([1.,-1.])
em=np.eye(2)
one=np.eye(4)
r=np.kron(sz,em)
x=np.kron(em,sz)
y=-np.kron(em,sy)
z=np.kron(em,sx)
pair=np.kron(sx,em)
so=.90
gap=.25
def static(k,h=.55):
    return (k*k-.1)*r-so*k*(r@y)+h*z+gap*pair
def operators(n,H):
    j=np.arange(1,n+1)
    i=j[:,None]
    p=-4j*i*j/H/np.where(i==j,1,i*i-j*j)*((i+j)%2)
    return p,np.diag((pi*j/H)**2)
def gates(n,H,M,a,b):
    p,p2=operators(n,H)
    N=6*M
    h=2*pi/5/M
    d=1/(2-2**(1/3))
    time=(np.arange(N)[:,None]+np.array([0,d/2,.5,1-d/2]))/M
    amp=.8*np.sin(pi*time/6)**2
    ax=amp*a*np.cos(2*pi*time)
    ay=amp*b*np.sin(2*pi*time)
    ds=h*np.array([d,1-2*d,d])
    # y kinetic and momentum-dependent terms diagonal in particle and spin-x indices
    U=np.empty((N,3,4,n,n),complex)
    for m,(R,X) in enumerate(zip(r.diagonal(),x.diagonal())):
        for i,t in enumerate(ds):
            yv=ay[:,i+1] if b else np.zeros(1)
            eig,V=np.linalg.eigh(R*p2+(R*so*X+2*yv[:,None,None])*p)
            U[:,i,m]=(V*np.exp(-1j*t*eig[:,None,:]))@V.conj().swapaxes(-1,-2)
    return ax,ay,ds,U
def propagate(k,n,H,G,hz=.55,cut=.195,partner=False):
    ax,ay,ds,U=G
    p,p2=operators(n,H)
    H0=np.kron(static(k,hz),np.eye(n))+np.kron(r,p2)+so*np.kron(r@x,p)
    e,V=eigh(H0,driver='evd')
    assert e[2*n-1]<0<e[2*n]
    l=np.sum(e[:2*n]>-cut)
    if partner:
        if not l:return np.zeros((len(ax),2),complex),0
        assert np.sum(e[2*n:]<cut)==l
        # First block positive energies, second block negative. PHS converts
        # the positive block to the occupied contribution at opposite k.
        q=np.ascontiguousarray(V[:,np.r_[2*n:2*n+l,2*n-l:2*n]]).reshape(4,n,2*l)
    else:
        q=np.ascontiguousarray(V[:,2*n-1::-1]).reshape(4,n,2*n)
    # drop scalar 2*k*Ax from the propagator
    u=ax[:,1:,None,None]
    v=ay[:,1:,None,None]
    he=static(k,hz)+(u*u+v*v)*r+so*(v*x-u*y)
    val,B=np.linalg.eigh(he)
    M=(B*np.exp(-.5j*ds[None,:,None,None]*val[:,:,None,:]))@B.conj().swapaxes(-1,-2)
    res=[]
    for i in range(len(M)):
        jx=(2*k*one+2*ax[i,0]*r-so*y)@q.reshape(4,-1)
        jy=(so*x+2*ay[i,0]*r)@q.reshape(4,-1)
        jy=jy.reshape(q.shape)+2*(p@q)
        def block(val):
            A=val.reshape(q.shape)
            return np.array([np.vdot(q,A).real, np.vdot(q[:,:,:l],A[:,:,:l]).real])
        # subtract the empty-electron (filled-hole) reference
        J=block(jx)+1j*block(jy)
        if partner:J=np.array([J[0]-J[1],-J[1]])
        else:J[0]-=4*n*(k-ax[i,0]-1j*ay[i,0])
        res.append(-J/2)
        for X,Y in zip(M[i],U[i]):
            q=(X@q.reshape(4,-1)).reshape(q.shape)
            q=Y@q
            q=(X@q.reshape(4,-1)).reshape(q.shape)
    assert np.max(abs(q.reshape(4*n,-1).conj().T@q.reshape(4*n,-1)-np.eye(q.shape[-1])))<5.e-10
    return np.array(res),l
def project(y):
    s=np.arange(len(y))/len(y)
    k=np.r_[16:21,28:33]
    f=np.r_[k,-k]
    w=np.sin(pi*s)**4
    return (np.exp(-2j*pi*f[:,None]*s)*w/w.sum())@y
def run(n,K,M,H,field,rank,total,L=48,hz=.55,cut=.195):
    a,b=[(1,0),(2**-.5,2**-.5),(2**-.5,-2**-.5),(.983871,.983871),(.983871,-.983871),(0,1)][field]
    G=gates(n,H,M,a,b)
    A=np.zeros((20,2),complex)
    sub=0
    for i in range(rank,K,total):
        k=(i+.5)*2*pi/L
        v,l=propagate(k,n,H,G,hz,cut)
        A+=project(v)
        sub+=l
    return 2*A/(H*L),2*sub
configs=[(20,24,48,20),(28,32,72,20),(36,40,108,20),(36,40,162,20),(44,48,144,20),(40,32,108,28),(56,56,180,20),(64,56,216,20),(72,56,256,20),(68,48,168,28)]
def compute(rank,total):
    dst=Path('sine')
    dst.mkdir(exist_ok=True)
    for j,q in enumerate(configs):
        for field in range(3):
            f=dst/('%d_%d_%d.npz'%(j,field,rank))
            if f.exists():continue
            start=time.monotonic()
            A,l=run(*q,field,rank,total)
            with f.with_suffix('.tmp').open('wb') as w:np.savez(w,A=A,l=l)
            f.with_suffix('.tmp').replace(f)
            print('saved',j,field,rank,l,'%.2f'%(time.monotonic()-start),flush=True)
    print('DONE',rank)
def pack(total,num):
    z=np.zeros((num,3,20,2),complex)
    count=np.zeros((num,3),int)
    for j in range(num):
        for field in range(3):
            for rank in range(total):
                with np.load('sine/%d_%d_%d.npz'%(j,field,rank)) as f:
                    z[j,field]+=f['A']
                    count[j,field]+=f['l']
    np.savez('sine.npz',data=z,count=count,configs=configs[:num])
    k=np.r_[16:21,28:33]
    for j in range(num):
        v=z[j,:,:,0]
        S=(.5*(abs(v[:,:10])**2+abs(v[:,10:])**2)*(k/6)**2).reshape(3,2,5).sum(-1)
        print(configs[j],count[j],S,S[1:]/S[:1])
if __name__=='__main__':
    if sys.argv[1]=='--pack':pack(*map(int,sys.argv[2:]))
    else:compute(*map(int,sys.argv[1:]))
