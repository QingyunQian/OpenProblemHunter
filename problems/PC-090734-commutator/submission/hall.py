"""Exact scalar certificate, finite two-site algebra and independent small-system tests.
Python 3.11+, NumPy and SciPy. Run with one BLAS thread. Keep assertions enabled."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, exp, log, sqrt, factorial, prod
import numpy as np
from scipy.special import eval_legendre

if not __debug__:
    raise RuntimeError('Assertions are required')

def scalar():
    L=F(287682,10**6)
    assert 2*sum(F(1,(2*k+1)*7**(2*k+1)) for k in range(5))>L
    assert F(1732051,10**6)**2>3 and F(707106,10**6)**2<F(1,2)
    alpha=F(3,2)
    delta=F(537,500)
    assert alpha-F(3,16)-F(3,2)*(F(1732051,2*10**6)-F(707106,10**6))>=delta
    assert alpha-F(3,16)-F(3,2)*(F(1732051,2*10**6)+F(707107,10**6))+delta>0
    assert F(707107,10**6)**2>F(1,2)
    x=F(21694,10000)
    c=F(439,1000)
    w,dw,h,dh=F(1),F(0),F(0),F(0)
    for j in range(1,5):
        t=x*x-F((2*j-1)**2,2000)
        assert t>0
        f=L/(2*j*j)
        dw,w=f*(dw*t+2*x*w),w*f*t
        h+=F(9,16)*w
        dh+=F(9,16)*dw
    f=1-c*x*(alpha-h)
    df=c*(h-alpha+x*dh)
    assert df>0 and f-x*df>F(14,100000)
    assert delta*c==F(235743,500000)
    print('slope %.10g intercept %.10g constant %s'%(float(df),float(f-x*df),delta*c))

def operators(d,N):
    basis=[sum(1<<q for q in b) for b in combinations(range(2*d),N)]
    idx={b:t for t,b in enumerate(basis)}
    E=np.zeros((d,d,len(basis),len(basis)))
    for j,b in enumerate(basis):
        for k in range(2*d):
            if not (b>>k)&1:continue
            hole=b^(1<<k)
            for i in range(k%2,2*d,2):
                if (hole>>i)&1:continue
                signs=(hole&((1<<i)-1)).bit_count()+(b&((1<<k)-1)).bit_count()
                E[i//2,k//2,idx[hole|(1<<i)],j]+=(-1)**signs
    return E

def local():
    for N in range(5):
        E=operators(2,N)
        I=np.eye(E.shape[-1])
        A=E[0,0]-I
        B=.75*E[0,0]+.25*E[1,1]+sqrt(3)/4*(E[0,1]+E[1,0])-I
        Ju=(A+B-(N-2)*I)/sqrt(3)
        C=A@B-B@A
        diff=1.5*(A@A+B@B)+3/sqrt(2)*Ju-1.074*(2-N)*I-C.T@C
        assert np.linalg.eigvalsh(diff)[0]>-1e-12
    print('two orbitals, all 16 Fock states checked')

def test(n,expected):
    d=n+1
    R=sqrt(n/2)
    E=operators(d,n)
    I=np.eye(d)
    Id=np.eye(E.shape[-1])
    jp=np.diag([sqrt((k+1)*(n-k)) for k in range(n)],1)
    z=np.diag([n/2-k for k in range(d)])
    J=[(jp+jp.T)/2,(jp-jp.T)/(2j),z]
    adj=[np.kron(t,I)-np.kron(I,t.T) for t in J]
    eig,U=np.linalg.eigh(sum(t@t for t in adj).real)
    a=.75
    r2=a**(-1/n)-1
    y=np.array([sqrt(comb(n,j)*r2**j*a) for j in range(d)])
    P=I[:,[0]]@I[[0],:]
    Q=np.outer(y,y)
    comm=P@Q-Q@P
    W=[]
    for l in range(1,d):
        modes=U[:,np.abs(eig-l*(l+1))<1e-8].T
        assert len(modes)==2*l+1
        p=np.linalg.norm(modes@P.ravel())**2
        h=a*a*(eval_legendre(l,1+2*r2)-1)
        assert abs(np.linalg.norm(modes@comm.ravel())**2-2*h*p)<1e-10
        dc=modes@E.reshape(d*d,-1)
        dc=dc.reshape(-1,len(Id))
        W.append(p*(dc.T@dc)/(2*l+1))
    wt=sum(W)
    v=wt+Id/(d*d)
    assert np.linalg.eigvalsh(v)[0]>1/d-1e-9
    grad=sum(l*(l+1)*w for l,w in enumerate(W,1))
    harmonic=sum(a*a*(eval_legendre(l,1+2*r2)-1)*w for l,w in enumerate(W,1))
    assert np.linalg.eigvalsh(5*exp(1)*n*v-grad)[0]>-1e-9
    assert np.linalg.eigvalsh(1.5*v-(1.074/d)*Id-harmonic)[0]>-1e-9
    gap=Id/R+d*d/R*sum(w/(2*l+1) for l,w in enumerate(W,1))
    energy,U=np.linalg.eigh(gap)
    q=U[:,0]
    assert abs(energy[0]-expected)<5.1e-7
    # Independently test the hedgehog by its one-body projector and Wick covariance.
    sx=np.array([[0,1],[1,0]])
    sy=np.array([[0,-1j],[1j,0]])
    sz=np.diag([1,-1])
    proj=(n/2*np.eye(2*d)-sum(np.kron(j,s) for j,s in zip(J,[sx,sy,sz])))/d
    assert abs(np.trace(proj)-n)<1e-10 and np.linalg.norm(proj@proj-proj)<1e-10
    for t in [.13,.5,.85,1.]:
        b=np.array([sqrt(comb(n,j)*t**(n-j)*(1-t)**j) for j in range(d)])
        cov=np.trace(proj@np.kron(P,np.eye(2))@(np.eye(2*d)-proj)@np.kron(np.outer(b,b),np.eye(2)))
        assert abs(cov-(n/d*t**n-(n/d)**2*t**(n-1)))<1e-11
    hh=(1+n*4**n/(2*(2*n+1)*comb(2*n,n)))/R
    assert hh>=energy[0]-1e-10
    print(n,len(Id),'%.9f %.9f %.6f'%(energy[0],hh,(q@grad@q)/(n*(q@v@q))))

def hh_exact():
    for n in range(1,101):
        def scaled_v(l):
            return F(2*comb(2*n-2*l,n-l)*comb(2*n+2*l+2,n+l+1),comb(2*n+2,n+1)**2)
        s=sum((2*l+1)*(-1)**(n-l)*(n*(n+2)-l*(l+1))*scaled_v(l) for l in range(n+1))
        assert s/(n+1)**2==F(n*4**n,2*(2*n+1)*comb(2*n,n))
    print('finite hedgehog identity vs pseudopotentials, n=1..100')

scalar()
local()
hh_exact()
print('n dimension gap hedgehog ground_gradient/(n v)')
for n,e in enumerate([1.4,1.306395,1.189609,1.155405],2):
    test(n,e)
