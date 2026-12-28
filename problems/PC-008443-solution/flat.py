# SPDX-License-Identifier: Apache-2.0
"""Exact plane-wave kinetic and spin factors for the matched continuum torus."""
import os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sine
from sine import np,pi,static,r,x,y,so,project
def flat(L,H,K,J,M,pol,rank,total,hz=.55,gap=.25):
    k,q=np.meshgrid((np.arange(K)+.5)*2*pi/L,np.arange(-J,J+1)*2*pi/H)
    k=k.ravel()[rank::total]
    q=q.ravel()[rank::total]
    ham=np.stack([static(i, hz) + (gap - sine.gap) * sine.pair+j*j*r+so*j*(r@x) for i,j in zip(k,q)])
    d,V=np.linalg.eigh(ham)
    assert abs(d).min()>1.e-10 and np.all(d[:,1]<0) and np.all(d[:,2]>0)
    u=V[:,:,:2].reshape(-1,2,2,2).copy()
    a,b=[(1,0),(2**-.5,2**-.5),(2**-.5,-2**-.5)][pol]
    D=1/(2-2**(1/3))
    h=2*pi/(5*M)
    steps=np.array([D,1-2*D,D])*h
    time=(np.arange(6*M)[:,None]+np.array([0,D/2,.5,1-D/2]))/M
    amp=.8*np.sin(pi*time/6)**2
    ax=amp*a*np.cos(2*pi*time)
    ay=amp*b*np.sin(2*pi*time)
    tau=np.array([1,-1])[None,:]
    out=[]
    # spin-z axis in this implementation is physical spin x
    for i in range(6*M):
        v=u.reshape(-1,4,2)
        jx=-so*y@v
        jy=so*x@v
        num=np.vdot(u[:,0],u[:,0]).real
        out.append(-.5*(np.vdot(v,jx).real+1j*np.vdot(v,jy).real+4*num*(ax[i,0]+1j*ay[i,0])))
        for j,dt in enumerate(steps,1):
            X=k[:,None]+tau*ax[i,j]
            Y=q[:,None]+tau*ay[i,j]
            # Pauli coefficients in the spin x eigenbasis
            Z=so*tau*Y
            S=so*tau*X
            norm=np.sqrt(hz**2+S*S+Z*Z)
            P=np.exp(-1j*dt*tau*(X*X+Y*Y-.1))
            A=P*np.cos(dt*norm)
            B=-1j*P*np.sin(dt*norm)/norm
            c,g=np.cos(.5*gap*dt),-1j*np.sin(.5*gap*dt)
            u=c*u+g*u[:,::-1]
            v0,v1=u[:,:,0].copy(),u[:,:,1].copy()
            u[:,:,0]=(A+B*Z)[:,:,None]*v0+(B*(hz-1j*S))[:,:,None]*v1
            u[:,:,1]=(A-B*Z)[:,:,None]*v1+(B*(hz+1j*S))[:,:,None]*v0
            u=c*u+g*u[:,::-1]
    assert np.max(abs(np.sum(abs(u)**2,axis=(1,2))-1))<1e-10
    return 2*project(np.array(out))/(L*H)
cases=[(48,20,40,16,108),(48,20,56,23,192),(48,20,64,27,240),(48,28,56,32,192)]
def run(rank,count):
    p=Path('flat')
    p.mkdir(exist_ok=True)
    for j,q in enumerate(cases):
        for pol in range(3):
            f=p/('%d_%d_%d.npy'%(j,pol,rank))
            if f.exists():continue
            arr=flat(*q,pol,rank,count)
            np.save(f,arr)
            print('saved',j,pol,rank,flush=True)
    print('DONE',rank)
def pack(count):
    a=np.array([[sum(np.load('flat/%d_%d_%d.npy'%(j,pol,rank)) for rank in range(count)) for pol in range(3)] for j in range(len(cases))])
    np.savez('flat.npz',data=a,cases=cases)
    k=np.r_[16:21,28:33]
    for q,v in zip(cases,a):
        S=(.5*(abs(v[:,:10])**2+abs(v[:,10:])**2)*(k/6)**2).reshape(3,2,5).sum(-1)
        print(q,S,S[1:]/S[:1])
if __name__=='__main__':
    if sys.argv[1]=='--pack':pack(int(sys.argv[2]))
    else:run(*map(int,sys.argv[1:]))
