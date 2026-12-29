"""Classical segmented spectra and quantum gap spectra, all quantities dimensionless."""
import math
import numpy as np
from scipy.linalg import eigh
h=.12
w=4.
b=.42
# H=(p^2+q^2)/2+(x^2-1)^2+(w^2/2)*(y-b*(x^2-1))^2
def pair(n,f):
    a=np.diag(np.sqrt(np.arange(1,n)),1)
    return np.sqrt(h/(2*f))*(a+a.T),(-h*f/4)*(a-a.T)@(a-a.T)
def quantum(n,m):
    x,K=pair(n+4,2.)
    y,J=pair(m+4,w)
    X=x@x-np.eye(n+4)
    a=np.diag(np.arange(m)+.5)*h*w
    mat=np.kron((K+(1+.5*w*w*b*b)*X@X)[:n,:n],np.eye(m))
    mat+=np.kron(np.eye(n),a)-w*w*b*np.kron(X[:n,:n],y[:m,:m])
    e,V=eigh(mat,subset_by_value=(-.1,2.6),check_finite=False)
    e0=e[0]
    z=e-e0
    # Excite an incoherent energy window. List positive and negative gaps.
    sel=np.flatnonzero((z>1.00)&(z<1.24))
    print('basis',n,m,'ground',round(e0,8),'initial levels',sel,'energies',np.round(z[sel],6))
    # multiplication by sign x evaluated in the oscillator basis from the
    # boundary Wronskian on the positive half line (dimensionless x).
    phi=np.zeros(n+1)
    phi[0]=np.pi**(-.25)
    for i in range(2,n+1,2): phi[i]=-np.sqrt((i-1)/i)*phi[i-2]
    Z=np.zeros((n,n))
    for i in range(0,n,2):
        for j in range(1,n,2):
            Z[i,j]=Z[j,i]=phi[i]*np.sqrt(2*j)*phi[j-1]/(j-i)
    A=np.kron(Z,np.eye(m))
    B=np.kron(np.eye(n),y[:m,:m])-b*np.kron(X[:n,:n],np.eye(m))
    for op in [A,B]:
        c=(V.T@op@V[:,sel])**2/len(sel)
        omega=(z[:,None]-z[sel])/h
        cut=(np.abs(omega)<6)&(np.abs(omega)>1e-6)
        c*=cut
        out=[]
        for i,j in zip(*np.unravel_index(np.argsort(c.ravel())[-4:][::-1],c.shape)):
            out.append((int(sel[j]),int(i),round(float(omega[i,j]),5),round(float(c[i,j]),7)))
        print('transition list',out)
        print('weight below 1.5, weight up to 6',c[abs(omega)<1.5].sum(),c.sum())
    return e0,z
E,z=quantum(52,18)
E0,z0=quantum(70,24)
assert abs(E0-E)<1.e-6 and abs(z0[:28]-z[:28]).max()<.005
def classical(dt):
    x,y,p,q=-1.,0.,math.sqrt(3.10-.49),.7
    u,v,j,k=1.,0.,0.,0.
    def acc(x,y,u,v):
        D=x*x-1.
        L=w*w*(y-b*D)
        ax=-4*x*D+2*b*x*L
        du=-4*(3*x*x-1)*u+2*b*(u*L+x*w*w*(v-2*b*x*u))
        return ax,-L,du,-w*w*(v-2*b*x*u)
    ax,ay,au,av=acc(x,y,u,v)
    data=[]
    err=ly=0.
    nsub=round(.05/dt)
    for i in range(4*8192):
        for r in range(nsub):
            p+=.5*dt*ax; q+=.5*dt*ay; j+=.5*dt*au; k+=.5*dt*av
            x+=dt*p; y+=dt*q; u+=dt*j; v+=dt*k
            ax,ay,au,av=acc(x,y,u,v)
            p+=.5*dt*ax; q+=.5*dt*ay; j+=.5*dt*au; k+=.5*dt*av
        size=math.sqrt(u*u+v*v+j*j+k*k)
        ly+=math.log(size)
        u/=size; v/=size; j/=size; k/=size; au/=size; av/=size
        D=x*x-1.; B=y-b*D
        err=max(err,abs(.5*(p*p+q*q)+D*D+.5*w*w*B*B-1.55))
        data.append([np.sign(x),B,x])
    data=np.array(data)
    print('step',dt,'excess',1.55-E0,'max drift',err,'finite tangent growth',ly/(len(data)*.05))
    assert err<.001
    for m,arr in enumerate(list(np.split(data,4))+[data]):
        a=arr[:,0]
        N=len(a)
        changes=np.sum(a[1:]!=a[:-1])
        d=np.flatnonzero(a[1:]!=a[:-1])+1
        # Use zero padding for linear correlation, no end-to-start jump.
        c=np.fft.irfft(abs(np.fft.rfft(a,2*N))**2,2*N)[:N]
        assert abs((c[0]-1-c[1])/2-changes)<1e-6
        durations=np.diff(d)
        # interval indicators: multiply each run by an independent channel
        # index. The summed diagonal spectrum retains dwell distributions.
        runs=np.diff(np.r_[0,d,N])
        F=np.zeros(2*N)
        for length in runs:
            F[:length]+=np.arange(length,0,-1)
        F[N+1:]=F[1:N][::-1]
        sp=np.fft.rfft(F).real
        assert min(sp)>-1.e-6
        rec=np.fft.irfft(sp)
        assert np.allclose(np.diff(rec[:N+1],2),np.bincount(runs,minlength=N)[1:N])
        def band(sig):
            P=abs(np.fft.rfft(sig-sig.mean()))**2
            P[1:-1]*=2
            freq=2*np.pi*np.fft.rfftfreq(N,.05)
            return (freq[P.argmax()],P[freq<1.5].sum()/P.sum())
        print(m,'flips',changes,'internal dwell, sign peak & frac, stretch peak & frac',
              np.round([.05*durations.mean(),*band(a),*band(arr[:,1])],5))
for step in [.0025,.00125]:
    classical(step)
