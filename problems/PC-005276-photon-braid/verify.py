from band import *
from numpy.polynomial.legendre import Legendre
from scipy.sparse.linalg import expm_multiply
from scipy.sparse import block_diag
# N=6. Lobatto grid, poles represented once. Equator is oversampled.
N=6
d=2*N
delta=1200.
def grid():
    n=d+3
    poly=Legendre.basis(n-1)
    rings=[];gen=[]
    for x in np.r_[-1.,poly.deriv().roots(),1.]:
        if abs(x)<1.e-10:x=0.
        w=1/(n*(n-1)*poly(x)**2)
        m=1 if abs(x)==1 else (3*d+1 if x==0 else 2*d+1)
        p=np.arange(m)*2*np.pi/m
        rings.extend((x,phi,w/m,m)for phi in p)
        r=np.array([0 if x>0 else d])if m==1 else (np.arange(-d,2*d+1)if x==0 else np.arange(-d,d+1))
        F=np.exp(1j*np.outer(p,r))/sqrt(m)
        gen.append((F*(r-N))@F.conj().T)
    x,p,w,m=np.array(rings).T
    G=block_diag(gen).toarray()
    V=np.array([spin(N,q) for q in x])*np.exp(1j*np.outer(p,np.arange(d+1)))*np.sqrt((d+1)*w[:,None])
    assert np.linalg.norm(V.conj().T@V-np.eye(d+1))<1e-11
    assert np.linalg.norm(G@V-V*(np.arange(d+1)-N))<1e-11
    return x,p,w,m,G,V
x,p,w,m,G,V=grid()
def control(phi,north):
    a=np.exp(1j*np.outer(p-phi,np.arange(-d,d+1))).sum(1).real
    return ((x==(1 if north else -1))+(x==0)*a/m)/((d+1)*w)
def many(A):
    a=ann(N,N)
    y=0
    for j in range(d+1):
        t=sum(A[j,k].real*a[k] for k in range(d+1))
        y+=a[j].T@t
    assert np.linalg.norm(A.imag)<1e-10
    return y
def matfunc(R,f):
    e,U=np.linalg.eigh(R)
    return (U*f(e))@U.conj().T
def density(A,z):
    v=np.stack([a@z for a in ann(N,N)])
    return np.einsum('ij,ij->i',A@(v@v.T),A.conj()).real
def analyze(north):
    E=control(0.,north)
    B=1-E/delta
    U=(2*d+1)/((d+1)**2*w)
    P=V@V.conj().T
    H,l=setup(N,0.,1.,north)
    ev,Y=lowest(H)
    g=Y[:,0];gap=ev[1]
    assert np.linalg.norm(H@g)<1e-10
    M=B[:,None]*V
    R=M.conj().T@M
    A=M@matfunc(R,lambda r:r**(-.5))
    logR=.5*matfunc(R,np.log)
    y=expm_multiply(many(logR.real),g)
    y/=np.linalg.norm(y)
    a=ann(N,N)
    v=np.stack([b@y for b in a])
    dm=v@v.T
    assert abs(np.trace(dm)-N)<1e-10
    J=np.trace(dm@(A.conj().T@G@A)).real
    h=delta*(np.eye(len(V))-P)+np.diag(E/B)
    assert abs(np.trace(dm@(A.conj().T@h@A)))<1e-9
    occ=density(A,y)
    from transport import scan
    scan(x,p,w,m,d,N,delta,V,R,dm,matfunc,control,north)
    assert abs(occ.sum()-6)<1e-10
    print('north',north,'sites',len(x),'dimension',len(y),'gap',round(gap,9),'Berry/2pi bare and dressed',round(g*g@l,10),round(J,10))
    print('min pin occupations',occ[(x==(1 if north else -1))|((x==0)&(p==0))].round(10))
    for ang in [.72,.78,.85,.92,1.]:
        deficits=[]
        for q in [x*(1 if north else -1),np.sqrt(1-x*x)*np.cos(p)]:
            mask=q>np.cos(ang)
            deficits.append((w[mask]*(N+1)-occ[mask]).sum())
        print('cap, deficits',ang,np.round(deficits,6))
    # Fourier shift and nullity on the kernel at off-grid points
    Pin0=V.conj().T@(E[:,None]*V)
    for t in [0.,.017,.083,.658,2.11]:
        Et=control(t,north)
        Bt=1-Et/delta
        p1=spin(N,0.)*np.exp(-1j*t*np.arange(d+1))
        p2=spin(N,1. if north else -1.)
        pin=np.outer(p1,p1.conj())+np.outer(p2,p2)
        assert np.linalg.norm(V.conj().T@(Et[:,None]*V)-pin)<1e-11
        Ut=matfunc(G,lambda r:np.exp(-1j*t*r))
        assert np.linalg.norm(Ut@M-Bt[:,None]*V*np.exp(-1j*t*(np.arange(d+1)-N)))<1e-10
        ht=delta*(np.eye(len(V))-P)+np.diag(Et/Bt)
        assert np.linalg.eigvalsh(ht)[0]>-1e-9
        assert abs(np.trace(dm@(A.conj().T@Ut.conj().T@ht@Ut@A)))<1.e-9
    if north:
        emax=max((2*d+1)/((d+1)*w[x==0][0]*m[x==0][0]),1/((d+1)*w[x==1][0]))
        b0=1-emax/delta;b1=1+emax/delta
        c1=min((1-2/delta)/2,b0/(1+4/delta))
        c=min(c1*b0**(2*N-2),b0**(2*N))
        Wmax=U.max()*N*(N-1)/2
        gaplower=c*min(delta/2,.26/(1+2*Wmax/delta))/b1**(2*N)
        print('Emax Umax bmin c Wmax gaplower',emax,U.max(),b0,c,Wmax,gaplower)
        print('rotation bound',N*1.5*d)
    return J
if __name__=='__main__':
    a=analyze(True)
    b=analyze(False)
    print('relative/pi modulo two',round(2*(a-b)%2,10))
