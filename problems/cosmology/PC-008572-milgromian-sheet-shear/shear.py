"""Born prediction via the spin-2 projection of the Fourier-transformed light cone.
Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 shear.py.
"""
import numpy as np
from scipy.special import roots_legendre,eval_jacobi
from scipy.interpolate import CubicSpline
H=70000/3.085677581491367e22
C=1.5*H**2
k=100*C/1.2e-10
K=2*k*299792458/H*(1-1/np.sqrt(1.05))
A=C/(k*299792458)**2
s=(np.sqrt(481)-1)/4
print("k chi_s, A0",K,A)

def evolve(M,Ht,N,j):
    th=np.arange(M)*2*np.pi/M
    d=-(.8*np.sin(th)+.0125*np.sin(8*th))*2**(-s)
    v=s*d
    def force(t,d):
        return d*np.minimum(20,5*np.exp(t)/np.sqrt(np.maximum(1.e-30,abs(d))))
    def ac(t,d,v):return 1.5*force(t,d)-v/2
    def step(t,h,d,v):
        k1=ac(t,d,v)
        u=v+h*k1/2
        k2=ac(t+h/2,d+h*v/2,u)
        w=v+h*k2/2
        k3=ac(t+h/2,d+h*u/2,w)
        z=v+h*k3
        k4=ac(t+h,d+h*w,z)
        return d+h*(v+2*u+2*w+z)/6,v+h*(k1+2*k2+2*k3+k4)/6
    ts=np.log(2*(1-np.linspace(1,0,j+1)*(1-1/np.sqrt(1.05)))**2)
    t=0.
    B=[]; rough=[]
    for end in ts:
        count=max(1,int(np.ceil((end-t)*Ht)))
        h=(end-t)/count
        for _ in range(count):
            d,v=step(t,h,d,v)
            t+=h
        x=np.r_[th+d,2*np.pi]
        F=np.r_[force(t,d),0.]/(.5*np.exp(t))
        rough.append(np.sum(np.diff(F)**2/np.diff(x))/(4*np.pi))
        fine=CubicSpline(x,F,bc_type='periodic')(th)
        B.append(-(np.fft.rfft(fine)/M).imag[1:N+1]/np.arange(1,N+1))
    return np.array(B)[::-1],np.array(rough)[::-1]

def run(N,L,M,Ht,j):
    B,rough=evolve(M,Ht,N,j)
    n=np.arange(1,N+1,dtype=float)
    G=int(K*N+220)
    u,gw=roots_legendre(G)
    u,gw=u[G//2:],gw[G//2:]
    if G%2:gw[0]/=2
    om=K*np.outer(u,n)
    # Cardinal hats on the line of sight, transform by a geometric polynomial.
    Z=np.exp(1j*om/j)
    S=np.zeros_like(Z)
    t=np.arange(j+1)/j
    for i in range(j-1,0,-1):S=(S+t[i]*(1-t[i])*B[i])*Z
    Y=(K*n)**2*(1-u[:,None]**2)*np.sinc(om/(2*np.pi*j))**2*S/j
    full=2*A*A*(gw@(abs(Y)**2)).sum()
    # Real and imaginary parts have even and odd parity.
    P=np.empty((L+1,len(u)))
    P[:2]=0
    P[2]=3*(1-u*u)
    for l in range(3,L+1):
        P[l]=((2*l-1)*u*P[l-1]-(l+1)*P[l-2])/(l-2)
    l=np.arange(2,L+1,dtype=float)
    R=P[2:]*gw/np.sqrt((l-1)*l*(l+1)*(l+2))[:,None]
    J=np.empty((len(l),N))
    for b,V in enumerate([Y.real,Y.imag]):
        J[b::2]=R[b::2]@V
    Cl=8*np.pi*A*A*(J**2).sum(axis=1)
    V=(2*l+1)*Cl/(4*np.pi)
    c=2*np.pi*A*A*K**3/(N+1)
    coarse=c*200*1.05**2*.9**2/(.1*30)
    tail=np.maximum(rough-(B**2*n**4).sum(axis=1),0)
    # Trapezoidal estimate of the sharper Parseval bound.
    sharp=c*(tail*t**2*(1-t)**2).sum()/j
    print("N L M Ht j G",N,L,M,Ht,j,G)
    print("variance, ell tail, n coarse, n estimated bound",full,full-V.sum(),coarse,sharp)
    for ell in (2,10,30,100,300,600):
        print('Cl',ell,'%.9g'%Cl[ell-2])
    for angle in (0,.2,1.,5.,20.):
        z=np.cos(np.deg2rad(angle))
        print("deg xi+ xi-",angle,*["%.9g"%(V@(((1+sign*z)/2)**2*eval_jacobi(l.astype(int)-2,2-2*sign,2+2*sign,z))) for sign in (1,-1)])
    print("variance by cutoff",[(cut,float(V[:cut-1].sum())) for cut in [300,600,L]])
for args in [(48,1000,8192,450,64),(96,2000,16384,900,128),(128,3000,32768,1500,256)]:
    run(*args)
