"""Hall tearing in a frictional sheet. One CPU thread suffices."""
from math import sqrt
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import eigs,splu,LinearOperator
def tearing(N,nu,D,prod=1.e-7,beta=1.e-8,mult=1.,boundary=9.,shift=1.):
    eta=prod/nu
    di=sqrt(eta/nu/D)
    scale=prod**(1/6)
    k=mult*scale
    pred=eta/scale**2
    i=np.arange(N)
    h=np.arcsinh(boundary/k/scale)/N
    x=scale*np.sinh(i*h)
    # Grid includes x=0. Even psi and v_z use reflection, odd u and w vanish there.
    f=np.tanh(x)
    B=sp.diags(f)
    Bpp=sp.diags(-2*f*(1-f*f))
    l=1./(h*h*(scale**2+x**2))
    # second derivative under x=s*sinh(t)
    j=x/(2*h*(scale**2+x**2)**1.5)
    lap=sp.diags([(l+j)[1:],-2*l-k*k,(l-j)[:-1]],[-1,0,1],format='lil')
    lap[0,1]=2*l[0]
    lap=lap.tocsr()
    ie=sp.eye(N,format='csr')
    io=sp.eye(N-1,format='csr')
    cut=ie[1:,:]
    lapo=lap[1:,1:]
    G=cut@(B@lap-Bpp)
    BO=B@cut.T
    BI=cut@B
    # Unknowns are psi, u_i, w, v_i, u_n, v_n, with transverse parity.
    A=sp.bmat([[eta*lap,k*BO,-di*k*BO,None,None,None],
               [-k*G,-nu*lapo,None,None,nu*lapo,None],
               [-di*k*G,None,eta*lapo,-k*BI,None,None],
               [None,None,k*BO,-nu*ie,None,nu*ie],
               [None,beta*nu*io,None,None,-beta*nu*io,None],
               [None,None,None,beta*nu*ie,None,-beta*nu*ie]],format='csc')
    M=sp.block_diag((ie,lapo,io,ie,io,ie),format='csc')
    sigma=shift*pred
    op=splu(A-sigma*M)
    O=LinearOperator(A.shape,matvec=lambda v:op.solve(M@v),dtype=float)
    z,f=eigs(O,k=1,which='LM',tol=1.e-10,v0=np.random.default_rng(42).normal(size=A.shape[0]),maxiter=4000)
    p=sigma+1/z
    ix=np.argmax(p.real)
    u=f[:,ix]
    err=np.linalg.norm(A@u-p[ix]*(M@u))/(np.linalg.norm(A@u)+np.linalg.norm(p[ix]*M@u))
    return p[ix].real/pred,p[ix].imag/pred,err,abs(u[0])/np.max(abs(u[:N]))

def test_modes():
    print("Harris tearing branch. N, nu_in, D, growth/scale, relative residual")
    for D in (np.inf,4,1,.25,.04):
        best=[]
        for nu in (.1,.4):
            seq=[]
            for N in (300,600,1200):
                g,im,err,flux=tearing(N,nu,D)
                print("%4d %.1f %5s %.7f %.2e"%(N,nu,D,g,err))
                assert abs(im)<1.e-8 and err<3.e-6 and flux>.1
                seq.append(g)
            assert abs(seq[-2]/seq[-1]-1)<1.e-4
            assert abs(seq[2]-seq[1])<.3*abs(seq[1]-seq[0])
            best.append(g)
            # A different inverse shift and a boundary farther out.
            gt,im,err,flux=tearing(1200,nu,D,boundary=12,shift=.85)
            assert abs(gt/g-1)<1.e-4 and err<3.e-6 and abs(im)<1.e-8
        assert abs(best[0]/best[1]-1)<.0005
    print("Three grids, two boundaries and two shifts pass.")
    print("Scaled growth at other wave numbers, nu=.1 and .4")
    for f in (.8,1.25):
        for D in (np.inf,1,.25):
            a,b=[tearing(600,nu,D,mult=f)[0] for nu in (.1,.4)]
            print(f,D,round(a,6),round(b,6))
            assert abs(a/b-1)<.0008

def test_rates():
    from scipy.optimize import brentq
    b=1.e-8
    print("Steady outflow: length/Lin, U_i/VA, Un/Ui, dimensionless U_i*length")
    for N in (.001,1,10,100,500,10000,1.e6):
        def velocity(y):
            return 1/sqrt(1+y*y/b)
        y=brentq(lambda z:z*z*velocity(z)-b*N*(1-z),0,1,xtol=1.e-15)
        r=velocity(y)
        assert abs(r*r+N*r*(1-y)-1)<1.e-8
        print("%8g %.8f %.8f %.7f"%(N,r,y,N*r))
        if N==100:
            assert abs(N*r-1)<.011
    print("Neutral response crossover: D, gamma_H/nu_in")
    for D in (.04,.25,1,4,25):
        w=D-1-b
        disc=sqrt(w*w+4*b*D)
        g=(w+disc)/2 if w>=0 else 2*b*D/(disc-w)
        assert abs(g+g/(g+b)-D)<1.e-12
        print(D,"%.8g"%g)

def level(t):
    # Minimum threshold for connected left and right sublevel components.
    from scipy.ndimage import label
    x,y=np.linspace(-1,1,101)[:,None],np.linspace(-.5*np.pi,1.5*np.pi,201)
    A=(1-x*x)*(4-.3*t-np.cos(2*y)+.1*t*np.cos(y))
    low,high=0.,6.
    for _ in range(43):
        mid=(low+high)/2
        lbl,_=label(A<=mid)
        if lbl[0,0]==lbl[-1,0]:
            high=mid
        else:
            low=mid
    return high
def test_flux():
    for t,expect in ((-.5,.2),(.5,.4)):
        g=level(t)
        change=(level(t-.001)-level(t+.001))/.002
        print("Time, joining level, depletion rate",t,round(g,6),round(change,6))
        assert abs(g-(3-.3*t-.1*abs(t)))<1.e-10 and abs(change-expect)<1.e-7

if __name__=="__main__":
    test_rates()
    test_modes()
    test_flux()
    print("PASS")
