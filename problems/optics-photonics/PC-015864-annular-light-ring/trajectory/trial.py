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
for m in [-48,24,48,72]:
    scan(m,4,140,.2)
