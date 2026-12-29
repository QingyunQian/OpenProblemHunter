"""H coupled-channel convergence check for PC-10430. Atomic units."""
from math import factorial,sqrt,pi,cos,sin
import numpy as np
from scipy.special import eval_genlaguerre,lpmv,roots_laguerre,roots_legendre
from scipy.integrate import solve_ivp,quad

R0=480.
v=.08
def R(t):return R0-v*t

def matrices(n,lmax=3):
    r,w=roots_laguerre(50)
    u,a=roots_legendre(36)
    a*=.5
    rad=[]; dr=[]; polar=[]; idx=[]
    # Condon-Shortley phase removed. Cos(phi) for the real m=1 harmonic.
    for l in range(lmax+1):
        for m in range(min(l,1)+1):
            for j in range(n):
                idx.append((l,m))
                polar.append((-1)**m*lpmv(m,l,u)*sqrt((2*l+1)*(1+m)*factorial(l-m)/factorial(l+m)))
                y=r**l*sqrt(factorial(j)/factorial(j+2*l+2))
                b=y*eval_genlaguerre(j,2*l+2,r)
                rad.append(b)
                dr.append((l/r-.5)*b-(y*eval_genlaguerre(j-1,2*l+3,r) if j else 0.))
    rad,dr,H=map(np.asarray,(rad,dr,polar))
    L,M=np.array(idx).T
    same=M[:,None]==M
    phi=same/(1+M[:,None])
    phiz=(~same)*.5
    def mult(p,f=1.,cross=False):
        return ((rad*(w*r**p))@rad.T)*((H*(a*f))@H.T)*(phiz if cross else phi)
    overlap=mult(2)
    kinetic=.5*(dr*(w*r**2))@dr.T
    centrifugal=.5*L*(L+1)*((rad*w)@rad.T)
    H0=(kinetic+centrifugal)*(same&(L[:,None]==L))-mult(1)
    X=mult(3,u)
    Q=mult(4,.5*(1-3*u**2))
    O=mult(5,.5*(5*u**3-3*u))
    Z=mult(3,np.sqrt(1-u**2),True)
    XZ=mult(4,u*np.sqrt(1-u**2),True)
    force=mult(0,np.sqrt(1-u**2),True)
    # Full m=0,1 portion of the n=2 manifold, phase chosen so X_sp=+3.
    B=np.array([(rad@(w*r**2*f))*((L==l)&(M==m)) for l,m,f in (
        (0,0,(r-2)/sqrt(8)),(1,0,r/sqrt(24)),(1,1,r/sqrt(24)))]).T
    assert np.linalg.norm(overlap-np.eye(len(H0)))<1.e-9
    assert np.max(abs((H0+.125*np.eye(len(H0)))@B))<1.e-9
    assert abs((B.T@X@B)[0,1]-3)<1.e-9
    assert abs((B.T@Z@B)[0,2]-3)<1.e-9
    assert np.linalg.norm(B.T@force@B)<1.e-10
    # All higher *interior* multipoles that can be coupled in this basis.
    from scipy.special import eval_legendre,eval_gegenbauer
    factors=[]
    for t in range(4,2*lmax+2):
        W=(-1)**(t+1)*mult(t+2,eval_legendre(t,u))
        D=(-1)**(t+1)*mult(t+1,np.sqrt(1-u**2)*eval_gegenbauer(t-2,1.5,u),True)
        factors.append((t,W,D))
    return H0,X,Q,O,Z,XZ,force,B,factors

def init(H,B):
    # Least-rotation dressing of the 2s,2px,2pz manifold.
    e,U=np.linalg.eigh(H)
    U=U[:,abs(e+.125)<.025]
    assert U.shape[1]==3
    l,s,r=np.linalg.svd(U.T@B)
    assert s.min()>.999
    return U@l@r

def trial(n,step,lmax=3,order=3,save=False,circular=False):
    H0,X,Q,O,Z,XZ,G,B,factors=matrices(n,lmax)
    def h(r):return H0+X/r**2+Q/r**3+(O/r**4 if order>=3 else 0.)+sum(a/r**(l+1) for l,a,_ in factors if order>=l)
    def f(r):return -Z/r**3+(3*XZ/r**4 if order>=3 else 0.)+sum(a/r**(l+1) for l,_,a in factors if order>=l)
    y=init(h(R0),B)@np.array([0.,1.,1.j] if circular else [1.,0.,1.])/sqrt(2.)
    # Exact momentum operator on the retained functions. z times a trial
    # polynomial has at most two extra radial powers. m=2 is orthogonal
    # to the test space and H0 cannot couple different m.
    He,_,_,_,Ze,*_=matrices(n+2,lmax+1)
    subset=np.array([i*(n+2)+j for i in range(2*lmax+1) for j in range(n)])
    momentum=1j*(He@Ze-Ze@He)[np.ix_(subset,subset)]
    def avg(A):return (y.conj()@A@y).real
    print('n, lmax, dimension, dt, order, circular',n,lmax,len(y),step,order,circular)
    print('time, R, dipole length, atom force, proton force, cumulative atom and proton impulses')
    def row(t):print(t,R(t),*[format(g,'.9g') for g in (avg(Z),avg(f(R(t))),avg(G),J[0],J[1])])
    J=np.zeros(2)
    p0=avg(momentum)
    row(0.)
    history=[]
    peak=0.
    for i in range(round(4000/step)):
        r=R((i+.5)*step)
        e,V=np.linalg.eigh(h(r))
        a=V.T@y
        # Exact interval density matrix for the midpoint Hamiltonian.
        phase=np.exp(-.5j*step*e)
        b=phase*a
        rho=(b[:,None]*b.conj()).real*np.sinc((e[:,None]-e)*step/(2*pi))
        W=V@rho@V.T
        d=-(f(r)*W).sum()
        force_g=(G*W).sum()
        J+=step*np.array([-d,force_g])
        peak=max(peak,abs(force_g))
        if save: history.append(d)
        y=V@(phase*b)
        t=step*(i+1)
        if t in (2000.,3000.,4000.): row(t)
    assert abs(np.linalg.norm(y)-1)<2.e-9
    print("initial and final electron momenta and impulse budget residual",p0,avg(momentum),J[0]-J[1]-avg(momentum)+p0)
    print('peak absolute interval-average proton force',peak)
    return np.r_[J,avg(G),avg(Z)],np.array(history)

def fine(factor,circular):
    # n=2 dressed-band sensitivity check, including spin and a 2p loss term.
    def pair(i,j,k):
        G=np.zeros((4,4))
        G[i,j]=G[j,i]=k
        return G
    def spin(x):return np.kron(x,np.eye(2))
    X,Z=spin(pair(0,1,3)),spin(pair(0,3,3))
    Q=spin(np.diag([0,-12,6,6]))
    XZ=spin(pair(1,3,18))
    LS=np.zeros((8,8),complex)
    for i,S in enumerate([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]):
        L=np.zeros((4,4),complex)
        a,b=(i+1)%3+1,(i+2)%3+1
        L[a,b],L[b,a]=-1j,1j
        LS+=.5*np.kron(L,S)
    P=spin(np.diag([0,1,1,1]))
    term=((82258.9544-82258.9191)*(np.eye(8)-P)
          +(82259.2850-82258.9191)*(2./3)*(P+LS))/219474.63137
    decay=6.2648e8*2.41888433e-17
    def ham(t):return X/R(t)**2+Q/R(t)**3+factor*(term-.5j*decay*P)
    def der(t,y):
        p=y[:8]
        f=np.vdot(p,(-Z/R(t)**3+XZ/R(t)**4)@p)
        return np.r_[-1j*ham(t)@p,f]
    def dd(t,p):return 2*np.vdot(p,Z@(-1j*ham(t)@p)).real
    y0=np.zeros(9,complex)
    y0[2 if circular else 0]=1/sqrt(2.)
    y0[6]=(1.j if circular else 1.)/sqrt(2.)
    sol=solve_ivp(der,[0,4000],y0,method="DOP853",rtol=1.e-11,atol=1.e-14)
    assert sol.success
    y=sol.y[:,-1]
    I=y[-1].real
    print('fine switch, loss, atom impulse, slow proton impulse estimate',factor,
          1-np.vdot(y[:8],y[:8]).real,I,I-dd(4000,y[:8])+dd(0,y0[:8]))

def analytic():
    print("time, leading F, impulse, proton impulse estimate, atom displacement")
    for t in [0,2000,3000,4000]:
        theta=3/v*(1/R(t)-1/R0)
        F=-3*cos(theta)/R(t)**3
        I=-(sin(theta)/R0+v*(theta*sin(theta)+cos(theta)-1)/3)
        H=I+9*sin(theta)/R(t)**2
        def force(x):return -3*cos(3/v*(1/R(x)-1/R0))/R(x)**3
        assert abs(I-quad(force,0,t)[0])<1e-14
        Y=quad(lambda x:(t-x)*force(x),0,t)[0]/1837.15
        print(t,F,I,H,Y)
    print("incoming deflection, gap bound on relative static dipole change, upper p loss",
          I/(1837.15*v),6/(5/72*R(4000)**2),6.2648e8*4000*2.41888433e-17)

def dynamics(E):
    # Step = 1 au. Molecular linear response parameters from molecule.py.
    z=-np.cumsum(np.cumsum(E)-.5*E)/1837.15
    print("exit displacement and deflection, H atom",z[-1],-sum(E)/(1837.15*v))
    for charge,freq in [(0.717822619,679.247682),(0.708667636,696.170605),(0.,679.247682)]:
        mass=1/5.65271116236e-5
        w=freq/219474.63137
        stiff=mass*w*w
        zpf=1/sqrt(2*mass*w)
        print("carbon height charge, wavenumber, stiffness, zero-point rms, restoring force at .01 bohr",
              charge,freq,stiff,zpf,stiff*.01)
        h=p=peak=0.
        if charge:
            drive=charge*E
        else:
            print("using spatially varying molecular response instead of constant charge")
            radius=R(np.arange(len(E))+.5)
            charge_array=np.interp(1/radius,1/np.array([480.,320.,240.,160.]),
                                    [.72784812,.73284593,.73787862,.74805008])
            drive=charge_array*E
        for i,g in enumerate(drive):
            he=g/stiff
            h,p=he+(h-he)*cos(w)+p/(mass*w)*sin(w), p*cos(w)-mass*w*(h-he)*sin(w)
            peak=max(peak,abs(h))
            if i+1 in (2000,3000,4000):
                print("time, carbon height, momentum, drive and restoring forces",i+1,h,p,g,-stiff*h)
        print("peak height, peak over rms, peak drive and free displacement bound",
              peak,peak/zpf,max(abs(drive)),sum(abs(drive))/(mass*w))
        assert peak/zpf<.001

def main():
    analytic()
    for circ in [False,True]:
        print('PREPARATION',('circular' if circ else 'polar'))
        fine(0,circ)
        fine(1,circ)
        trial(3,2.,2,3,circular=circ)
        trial(5,2.,3,3,circular=circ)
        trial(7,1.,3,2,circular=circ)
        trial(7,1.,3,3,circular=circ)
        a,_=trial(7,1.,3,7,circular=circ)
        b,_=trial(7,.5,3,7,circular=circ)
        c,E=trial(8,1.,4,9,save=True,circular=circ)
        d,_=trial(12,1.,4,9,circular=circ)
        print("72 to 108 absolute fractional impulse changes",abs(d[:2]/c[:2]-1))
        assert max(abs(d[:2]/c[:2]-1))<.01
        print('time refinement, space refinement. atom and proton relative impulse errors',abs(b[:2]/a[:2]-1),abs(c[:2]/a[:2]-1))
        assert min(c[:2])>0 if circ else max(c[:2])<0
        assert max(abs(c[:2]/a[:2]-1))<.02
        dynamics(E)
    print('PASS')
if __name__=="__main__":main()
