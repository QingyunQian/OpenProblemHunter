# SPDX-License-Identifier: Apache-2.0
"""Is the split pair stationary in the drive frame? Measure rotations of the full field."""
from pathlib import Path
import os,sys
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):os.environ[key]="1"
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import np,grid,eig

def orbit(N,n,dt,gamma,final=800,snap=100,L=3,R=13,b=.001,seed=.01,pert=0):
    f,r,T,J=grid(L,R,N,b)
    sr=np.sqrt(r)
    om,V=eig(J(2))
    k=np.argmax(om.imag)
    g=V[:,k]
    g/=np.max(np.abs(g[N:]/sr))
    per=1 if pert else 2
    phi=np.arange(n)*2*np.pi/n/per
    U=seed*(np.exp(2j*phi[:,None])*g[:N]+np.exp(-2j*phi[:,None])*np.conj(g[N:]))
    if pert: U+=pert*np.exp(-3j*phi[:,None])*np.exp(-r*r/4)*sr
    G=np.empty((n,N,N),complex)
    for q,m in enumerate(np.fft.fftfreq(n,1/n)):
        e,Z=np.linalg.eigh(T(L+per*m)+np.diag(f*f-1+b))
        G[q]=(Z*(np.exp((-1j*e-gamma)*dt)*(e<1.75/dt))) @ Z.T

    def half(U):
        P=U/sr+f
        return (P*np.exp(-.5j*dt*(abs(P)**2-f*f))-f)*sr
    base=np.linalg.norm(U)
    for it in range(round(final/dt)+1):

        if it%round(1.2/dt)==0:
            A=np.fft.fft(U,axis=0)/n
            m=per*np.fft.fftfreq(n,1/n)
            wt=(abs(A)**2).sum(axis=1)
            P0=np.dot(r,f*f)
            K=(m@wt)/P0
            A[0]+=sr*f
            if it==0:
                K0=K
                drift=0.
                data=[]
            drift=max(drift,abs(K-K0*np.exp(-2*gamma*it*dt)))
            if it*dt>=final-240-1.e-9:
                z=A[2//per]
                # Measure the m=2 orientation advance, then test all harmonics at that angle.
                if it*dt>final-240+1.e-9:
                    angle=-np.angle(np.vdot(prev[2//per],z))/2
                    shift=np.exp((-1j*angle)*m)
                    data.append([angle/1.2,np.linalg.norm(A-prev*shift[:,None])/np.sqrt(P0),np.linalg.norm(A-prev)/np.sqrt(P0),np.linalg.norm(A)**2/P0])
                prev=A
        if it==round(final/dt): break
        U=half(np.fft.ifft((G @ np.fft.fft(half(U),axis=0)[...,None])[...,0],axis=0))
    data=np.asarray(data)
    assert len(data)==200
    return [N,n,dt,gamma,final,b,pert,drift,*data.min(axis=0),*data.max(axis=0)]
def runs():
    for b in (.002,.003,.004):
        for N,n,step,pert in [(52,16,.03,0.),(78,24,.02,0.),(52,40,.03,.0001)]:
            yield N,n,step,b,pert
if __name__=='__main__':
    if sys.argv[1]=='--pack':
        data=[np.loadtxt('rot/%d.dat'%i) for i,_ in enumerate(runs())]
        np.savetxt('orbits.txt',data,fmt='%.12g',header='N n step gamma T b perturbation max_drift min(omega defect raw population) max(same)')
    else:
        path=Path('rot')
        path.mkdir(exist_ok=True)
        rank,count=map(int,sys.argv[1:])
        for i,(N,n,step,b,pert) in enumerate(runs()):
            if i%count!=rank:continue
            f=path/('%d.dat'%i)
            if f.exists():continue
            row=orbit(N,n,step,.004,final=4800,b=b,pert=pert)
            np.savetxt(f,np.array([row]),fmt='%.12g')
            print('saved',i,*('%.5g'%v for v in row[7:]),flush=True)
        print('DONE',rank)
