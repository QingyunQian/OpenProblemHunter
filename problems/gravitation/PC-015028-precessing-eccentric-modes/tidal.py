"""Numerical first variation at fixed initial elements. Build tide.so as in tide.cpp."""
import numpy as np, ctypes as ct, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
lib=ct.CDLL('./tide.so')
func=lib.evaluate
func.argtypes=[ct.c_void_p]*3
func.restype=None
def field(t,y,rad=False):
    z=np.ascontiguousarray(y,dtype=np.float64)
    out=np.zeros(96)
    rr=np.zeros(18)
    func(z.ctypes.data,out.ctypes.data,rr.ctypes.data)
    return rr[:9].reshape(3,3) if rad else out
def basis(X,Y,Z):
    e=(X+1j*Y)/np.sqrt(2)
    A=np.outer(e,e)
    B=(np.outer(e,Z)+np.outer(Z,e))/np.sqrt(2)
    C=(3*np.outer(Z,Z)-np.eye(3))/np.sqrt(6)
    return np.array([A,B,C,B.conj(),A.conj()])
ex,ey,ez=np.eye(3)
spin=np.array([np.sqrt(.75),0,.5])
T=basis(np.cross(ey,spin),ey,spin).reshape(5,9)
m=np.arange(2,-3,-1)
lam=np.tile([.5/32,300/32],2)
w=np.tile([.04,.15],2)
g=np.tile([1e-6,1e-5],2)
h=np.sqrt(lam*w)
x0=.03
e0=.02
def orbital(x,e):
    j=np.sqrt(1-e*e)
    K=3.5*x**3/j**3
    G=.25*j/np.sqrt(x)
    n=x**1.5
    dl=n*(1+x*(9/j-7.375))-3*K*j*.0075
    dp=3*n*x/j**2-3*K*.0075-K*G
    nu=w[:,None]*(1-.625*x)+.015*(np.array([1/3,1/3,0,0])[:,None]-K)*m
    return dl,dp,nu

def initial(count):
    # Two-angle transform of the full effective tensor on a frozen torus.
    y=np.zeros(96)
    y[6:9]=.015*spin
    j=np.sqrt(1-e0**2)
    grid=np.empty((count,5,9))
    for a in range(count):
        l=-2*np.pi*a/count
        u=l
        for _ in range(6):u=l+e0*np.sin(u)
        for b in range(5):
            p=-2*np.pi*b/5
            X=ex*np.cos(p)+ey*np.sin(p)
            Y=-ex*np.sin(p)+ey*np.cos(p)
            r=((np.cos(u)-e0)*X+j*np.sin(u)*Y)/x0
            y[:3]=r
            y[3:6]=.25*np.sqrt(x0)*(-np.sin(u)*X+j*np.cos(u)*Y)/(1-e0*np.cos(u))
            if a==b==0:y0=y.copy()
            r2=r@r
            E=.5/r2**1.5*(3*np.outer(r,r)/r2-np.eye(3))
            grid[a,b]=(E-.4*field(0,y,True)).ravel()
    spec=np.fft.fft2(grid,axes=(0,1))/(5*count)
    dl,dp,nu=orbital(x0,e0)
    a=np.zeros((4,5),complex)
    for n,coeff in zip(np.fft.fftfreq(count)*count,spec):
        for k,C in zip([0,1,2,-2,-1],coeff):
            a+=.5j*h[:,None]*(T.conj()@C)[None,:]/(g[:,None]+1j*(nu-n*dl-k*dp))
    v=2*h[:,None]*(a@T)
    y0[24:]=np.stack([v.real,v.imag],axis=1).ravel()
    return y0

def elements(y):
    r,p=y[:3],y[3:6]
    x=2/np.linalg.norm(r)-16*(p@p)
    L=np.cross(r,p)
    e=np.linalg.norm(16*np.cross(p,L)-r/np.linalg.norm(r))
    return x,e,L
def end(t,y):return elements(y)[0]-.09
end.terminal=True
end.direction=1
def metrics(y):
    x,e,L=elements(y)
    Z=L/np.linalg.norm(L)
    Y=np.cross(Z,y[6:9]);Y/=np.linalg.norm(Y)
    P=np.stack([np.cross(Y,Z),Y,Z],axis=1)
    V=y[24:].reshape(4,2,3,3)
    A=P.T@(V[:,0]+1j*V[:,1])@P
    u=A.reshape(4,9)@T.conj().T/(2*h[:,None])
    return abs(u),2*np.dot(Z,np.cross(y[:3],y[12:15]))/(y[:3]@y[:3])
def wave(y):
    v=ex-1j*ey
    r=v@y[:3]
    return np.array([.25*r*r,.5*r*(v@y[12:15]),v@y[24:].reshape(4,2,3,3)[:,0].sum(axis=0)@v])
def show(step,rtol,count):
    y0=initial(count)
    sol=solve_ivp(field,(0,110000.),y0,method='DOP853',atol=rtol*1.e-5,rtol=rtol,
                  dense_output=True,max_step=step,events=end)
    assert sol.status==1
    t1=sol.t[-1]
    # Check the background spin precession against K L x S at start.
    _,_,L=elements(y0)
    assert np.linalg.norm(field(0,y0)[6:9]-3.5*x0**3/(1-e0**2)**1.5*np.cross(L,y0[6:9]))<1.e-16
    # Compare point arrival time with an independent Peters equation in x.
    def peters(x,Y):
        t,e=Y
        xp=3.2*x**5/(1-e*e)**3.5*(1+73*e*e/24+37*e**4/96)
        ep=-304/60*x**4*e*(1+121*e*e/304)/(1-e*e)**2.5
        return 1/xp,ep/xp
    ref=solve_ivp(peters,(x0,.09),(0,e0),method="DOP853",rtol=1.e-12,atol=1.e-14)
    print("Peters reference and difference",ref.y[0,-1],t1-ref.y[0,-1])
    assert abs(t1-ref.y[0,-1])<.01
    print('step rtol initial_fft t1 nfev',step,rtol,count,t1,sol.nfev)
    def at(x):
        if x==.09:return t1
        return brentq(lambda t:elements(sol.sol(t))[0]-x,0,t1)
    for N in [3,2]:
        for b in (0,2):
            for k in range(5):
                def detune(t):
                    x,e,_=elements(sol.sol(t))
                    dl,dp,nu=orbital(x,e)
                    return N*dl+2*dp-nu[b,k]
                t=brentq(detune,0,t1)
                tau=((detune(t+1)-detune(t-1))/2)**(-.5)
                points=[t-2*tau,t,t+2*tau]
                print('N star m x width |a| (before center after)',N,b//2+1,m[k],
                      '%.7g %.5g'%(elements(sol.sol(t))[0],tau),
                      *['%.7g'%metrics(sol.sol(q))[0][b,k] if 0<=q<=t1 else '-' for q in points])
    print('x amplitudes (norms: lower upper for each star) phase2 dtide_h/h complex, direct abs ratio')
    for x in [.04,.05,.055,.06,.065,.07,.08,.09]:
        t=at(x)
        y=sol.sol(t)
        a,phi=metrics(y)
        def deriv(dt):
            j=np.arange(-4,1) if x==.09 else np.arange(-2,3)
            c=np.linalg.solve(np.vander(j,5,increasing=True).T,[0.,0.,2.,0.,0.])
            return c@np.array([wave(sol.sol(t+k*dt)) for k in j])/dt**2
        out=deriv(.4)
        ratio=(out[1]+out[2])/out[0]
        check=deriv(.2)
        print('%.3f'%x,*['%.7g'%v for v in [*np.linalg.norm(a,axis=1),phi,
              ratio.real,ratio.imag,abs(out[2]/out[0]),abs((check[1]+check[2])/check[0]-ratio)]])
    print('final first order primary spin correction norm',np.linalg.norm(sol.y[18:21,-1]))
if __name__=='__main__':
    show(*[(12.,2.e-8,32),(6.,1.e-9,64),(3.,5.e-11,128)][int(sys.argv[1])])
