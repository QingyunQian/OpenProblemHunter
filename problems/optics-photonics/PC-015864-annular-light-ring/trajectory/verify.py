import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import least_squares,minimize_scalar
A=.76
D=.30
k=.033
def scan(m,C,R,h,b=5,G=.27):
    def barrier(r,p=0):
        n=G/np.cosh((r-R)/b)**2
        X=A*(m*m+C*C-.25)/r**2 +D+2*n+A*p*p
        return 2*A*C*m/r**2+np.sqrt(X**2-n**2)
    rp=minimize_scalar(lambda r:-barrier(r),bounds=(R-b,R+b),method='bounded').x
    top=barrier(rp)
    dd=lambda f:(f(.001)+f(-.001)-2*f(0))*1e6
    half=np.sqrt(-dd(lambda x:barrier(rp+x))*dd(lambda x:barrier(rp,x)))/2
    E=np.linspace(top-.17,top+.17,69)
    r=np.arange(h,2*R-h/2,h)
    n=G/np.cosh((r-R)/b)**2
    ab=np.zeros((5,2*len(r)),complex)
    ab[2,0::2]=D+2*n+A*((m+C)**2-.25)/r**2+2*A/h**2
    ab[2,1::2]=-D-2*n-A*((m-C)**2-.25)/r**2-2*A/h**2
    ab[1,1::2]=n
    ab[3,::2]=-n
    ab[0,2:]=ab[4,:-2]=np.tile([-A,A],len(r)-1)/h**2
    f=np.zeros(2*len(r),complex)
    f[::2]=np.exp(-.5*((r-R)/1.7)**2)
    mask=abs(r-R)<10.01
    def probe(x):
        q=ab.copy()
        q[2]-=x+1j*k
        return solve_banded((2,2),q,f)[::2][mask]
    X=np.stack([probe(x) for x in E])
    signal=X[:,len(X[0])//2]
    def fit(j):
        ex=E[j]
        def basis(v):
            return np.column_stack([1/(ex-v[0]+1j*v[1]),np.ones(len(ex)),ex-top])
        def err(v):
            a=basis(v)
            sx=signal[j]
            return (a@np.linalg.lstsq(a,sx,rcond=None)[0]-sx).view(float)
        z=least_squares(err,[top,half+k],bounds=([top-.2,.015],[top+.2,.4])).x
        a=basis(z)
        U=np.linalg.lstsq(a,X[j],rcond=None)[0]
        return *z,np.linalg.norm(a@U-X[j])/np.linalg.norm(X[j]),U[0]
    w,g,err,u=fit(slice(None))
    y,t,err2,_=fit(slice(8,-8))
    v=np.abs(u/u[len(u)//2])
    print(m,C,R,h,b,'top,escape',round(top,5),round(half,5),'pole',round(w,6),round(g,6),'scatter',round(err,6),'window',round(y,6),round(t,6),'peak',round(E[np.argmax(abs(signal))],5),'contrast',round(max(abs(signal))/max(abs(signal[[0,-1]])),3),'contour',v[::round(5/h)].round(3),flush=True)

    # independently rotate the planar open-channel contour, freezing only 1/r^2
    from scipy.sparse import diags,bmat
    from scipy.sparse.linalg import eigs
    for angle in [.42,.58]:
        Z=np.arange(-70+h,70-h/2,h)*np.exp(1j*angle)
        U=diags(G/np.cosh(Z/b)**2)
        H=diags([-np.ones(len(Z)-1),2*np.ones(len(Z)),-np.ones(len(Z)-1)],[-1,0,1])*A*np.exp(-2j*angle)/h**2
        H+=2*U+diags(np.full(len(Z),D+A*(m*m+C*C-.25)/R**2))
        M=bmat([[H,U],[-U,-H]],format='csc')
        sigma=2*A*m*C/R**2
        root=eigs(M,sigma=top-sigma-1j*half,k=1,return_eigenvectors=False,v0=np.ones(2*len(Z),complex))[0]+sigma-1j*k
        print("open",angle,round(root.real,6),round(-root.imag,6),flush=True)
    # direct unforced evolution on the entire real disk
    if h>.15:
        dt=.02
        t=np.arange(0,25,dt)
        M=1j*dt/(2*.658212)*ab
        M[2]+=1+k*dt/(2*.658212)
        z=f.copy()
        ys=[]
        for time in t:
            ys.append(z[2*(round(R/h)-1)])
            z=2*solve_banded((2,2),M,z)-z
        j=(t>7)&(t<20)
        sig=np.array(ys)[j]
        line=lambda x:-.658212*np.polyfit(t[j],x,1)[0]
        print("time",line(np.unwrap(np.angle(sig))),line(np.log(abs(sig))))
for m in [-48,24,48,72]:
    scan(m,4,140,.2)
for b in [4,5,7]:
    scan(48,4,140,.1,b)
    scan(48,4,140,.2,b)
scan(48,4,120,.2)
scan(48,4,160,.2)
