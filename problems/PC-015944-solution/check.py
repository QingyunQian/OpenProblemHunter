# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.linalg import eig,solve,eigvals
def grid(L=2,R=24,N=144,b=0.):
    d=R/N
    r=(np.arange(N)+.5)*d
    sr=np.sqrt(r)
    e=np.arange(N+1)*d
    e[-1]=0.
    e=e/(2*d*d)
    main=(e[1:]+e[:-1])/r
    off=-e[1:-1]/sr[1:]/sr[:-1]
    def T(m): return np.diag(main+.5*(m/r)**2)+np.diag(off,1)+np.diag(off,-1)
    H=T(L)-np.eye(N)
    x=sr*np.tanh(r/L)**L
    for _ in range(30):
        f=H @ x+x**3/r
        if abs(f).max()<1e-10: break
        x-=solve(H+np.diag(3*x**2/r),f,assume_a='sym')
    a=x/sr
    assert a.min()>0 and abs(f).max()<1e-9
    c=np.diag(a*a)
    P=np.diag(2*a*a-1+b)
    def J(m):
        return np.block([[T(L+m)+P,c],[-c,-T(L-m)-P]])
    return a,r,T,J

def spectrum(N=78,R=13):
    f,r,T,J=grid(3,R,N,.001)
    B=J(2)
    z,V=eig(B)
    W=np.linalg.inv(V)
    j=np.argmax(z.imag)
    k=z[j].real
    print('pole',N,'%.8g %.8g'%(k,z[j].imag))
    rho=abs(V[:N,j])**2-abs(V[N:,j])**2
    print('core', '%.5g %.5g'%(rho[r<4].sum(),rho[r>=4].sum()))
    assert abs(rho.sum())<1e-7 and rho[r<4].sum()<-.01
    M=(V[:N].conj().T @ V[:N]).T*(W[:,N:] @ W[:,N:].conj().T)
    def D(x,t):
        y=x*t
        return np.expm1(y)/x
    def gate(w,g,t):
        a=1j*(w-z)-g
        c=D(a,t)
        H=(D(a[:,None]+a[None,:].conj(),t)-c[:,None]-c[None,:].conj()+t)/(a[:,None]*a[None,:].conj())
        C=c[:,None]*c[None,:].conj()
        return 2*g/t*np.sum(M*(C+2*g*H)).real
    for t in (60,120,180,240):
        print('gate',t,*('%.6g'%gate(k+dk,.004,t) for dk in [-.05,-.02,0,.02,.05]))
    def cw(w,g):
        a=1j*(w-z)-g
        return 4*g**2*np.sum(M/(a[:,None]*a[None,:].conj())).real
    print('stable CW',*('%.6g'%cw(k+dk,.025) for dk in [-.05,-.02,0,.02,.05]))
    for g in (.025,.05):
        exact=4*g*g*np.linalg.norm(np.linalg.inv((k+1j*g)*np.eye(2*N)-B)[:N,N:])**2
        assert abs(cw(k,g)-exact)<1e-8
    print('R scan')
    for R in (11,11.5,12,13,14,15,16):
        f,r,T,J=grid(3,R,N,.001)
        z,V=eig(J(2))
        print(R,[(round(float(w.real),6),round(float(w.imag),6),round(float((abs(V[:N,j])**2-abs(V[N:,j])**2).sum()),5)) for j,w in enumerate(z) if abs(w.real-.29)<.09 and w.imag>=0])
def classify(N=78):
    a,r,T,J=grid(3,13,N,.001)
    peak=[]
    for m in range(6):
        z=eigvals(J(m))
        peak.extend((m,float(w.real),float(w.imag)) for w in z if w.imag>1e-7)
    print('positive growth before damping',N,peak)
    assert len(peak)==1 and peak[0][0]==2
    return peak[0][1:]

def nonlinear(N,n,dt,gamma,final=800,snap=100,L=3,R=13,b=.001,seed=.01,pert=0):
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
    print('run', N,n,dt,gamma,pert,'eigen',round(float(om[k].real),6),round(float(om[k].imag),6))
    def half(U):
        P=U/sr+f
        return (P*np.exp(-.5j*dt*(abs(P)**2-f*f))-f)*sr
    base=np.linalg.norm(U)
    for it in range(round(final/dt)+1):
        if it%round(snap/dt)==0:
            P=(U/sr+f)*np.exp(1j*L*phi[:,None])
            Z=np.roll(P,-1,axis=0)
            Z[-1]*=np.exp(2j*np.pi*L/per)
            ep=np.angle(Z*P.conj())
            er=np.angle(P[:,1:]*P[:,:-1].conj())
            charge=np.rint((er+ep[:,1:]-np.roll(er,-1,axis=0)-ep[:,:-1])/(2*np.pi)).astype(int)
            W=per*ep.sum(axis=0)/(2*np.pi)
            W=np.rint(W).astype(int)
            jumps=np.flatnonzero(W[1:]!=W[:-1])
            mag=np.linalg.norm(U)/base
            p2=abs(np.mean(U*np.exp(-2j*phi[:,None]),axis=0))**2
            rel=(abs(P)**2*r).sum()/(n*np.dot(r,f*f))
            nc=per*np.sum(abs(charge))
            print('%.5g'%rel,int(nc),round(it*dt),'%.6g %.5g %.4g'%(mag,p2.sum()/np.dot(r,f*f),abs(P).max()),W[0],[(float(round(r[j]+R/N/2,4)),int(W[j+1])) for j in jumps])
        if it==round(final/dt): break
        U=half(np.fft.ifft((G @ np.fft.fft(half(U),axis=0)[...,None])[...,0],axis=0))

if __name__=='__main__':
    v=[classify(N) for N in (52,78,104,156)]
    assert np.max(np.abs(np.subtract(v[2],v[3])))<.0001
    spectrum(78)
    spectrum(156)
    print('relative density, off-axis vortex count, time, gain, m=+2 fraction of reference, max amplitude, central winding, changes')
    nonlinear(52,16,.06,.025,final=360,snap=60)
    nonlinear(52,16,.06,.004,final=1800,snap=120)
    nonlinear(78,24,.04,.004,final=600,snap=60)
    nonlinear(52,32,.06,.004,final=480,snap=120,pert=.0001)

    from pathlib import Path
    from scipy.optimize import brentq
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from window import cases
    from orbit import runs
    lin=np.loadtxt('modes.txt').reshape(10,8,2,18)
    assert np.isfinite(lin).all()
    diff=[]
    print('Radius, b in thousandths, m, bare growth on both grids')
    for R,block in enumerate(lin,11):
        for j,(p,q) in zip((1,2,3,4,5,6,8,10),block):
            for d,v in zip((6,10),(p,q)):
                np.testing.assert_allclose(v[:3],[R,j/1000,d*R])
                assert np.all(v[3::3]==(v[5::3]>1.e-7))
            for m,(x,y) in enumerate(zip(p[5::3],q[5::3]),1):
                if max(x,y)>0:
                    print(R,j,m,'%.7f %.7f'%(x,y))
                    diff.append((abs(x-y),(x>0)!=(y>0),(x>.004)!=(y>.004)))
            if (R==13 and j in (1,3,6,10)) or (j==1 and R in (11,15,17,20)):
                B=grid(3,R,int(q[2]),j/1000)[3]
                np.testing.assert_allclose([eigvals(B(m)).imag.max() for m in range(1,6)],q[5::3],atol=1e-8)
    print('max change, changed bare/net decisions','%.7f'%max(x[0] for x in diff),*np.sum(np.array(diff)[:,1:].astype(int),axis=0))
    for N in (78,130,182):
        def exponent(b):
            return eigvals(grid(3,13,N,b)[3](2)).imag.max()-.004
        x=brentq(exponent,.005,.006,xtol=2.e-10)
        print('R=13 loss crossing',N,'%.8f'%x)
        assert .005<x<.006
    data=iter(Path('nonlinear.txt').read_text().splitlines())
    for N,n,dt,b,end,pert in cases():
        np.testing.assert_allclose([float(x) for x in next(data).split()[1::2]],[b,pert,end])
        np.testing.assert_allclose(list(map(float,next(data).split()[1:6])),[N,n,dt,.004,pert])
        for t in range(0,end+1,120):
            rec=next(data).split()
            assert int(rec[2])==t
        print('terminal',N,n,b,end,*rec[:2])
        if b==.001: assert float(rec[0])<.00005
        else: assert .99<float(rec[0])<1.01 and int(rec[1])==2 and int(rec[6])==1
    assert not list(data)
    orbits=np.loadtxt('orbits.txt')
    assert orbits.shape==(9,16)
    for row,(N,n,dt,b,pert) in zip(orbits,runs()):
        np.testing.assert_allclose(row[:7],[N,n,dt,.004,4800,b,pert])
        assert row[7]<.00035 and row[10]>.065
        assert np.all(row[8:12]<=row[12:])
        assert .137<row[8]<=row[12]<.144 and 1.<row[11]<=row[15]<1.003
        assert row[13] < (.0024 if b==.002 else 5e-6)
    for q in orbits.reshape(3,3,16):
        print('b omega-min omega-max defect-max raw-min drift-max',q[0,5],*('%.7g'%v for v in [min(q[:,8]),max(q[:,12]),max(q[:,13]),min(q[:,10]),max(q[:,7])]))
    print('window checks passed')
