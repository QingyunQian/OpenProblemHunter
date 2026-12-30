"""Counting and finite-block sanity checks only. No QCD diagonalization."""
from math import log2, pi, ceil, sqrt, comb, prod, isqrt
from fractions import Fraction
import numpy as np

# dim(R) is a degree-eight polynomial, by summing the squared Weyl dimension twice.
def Dsmall(R):
    return sum(((p+1)*(q+1)*(p+q+2)//2)**2
               for p in range(R+1) for q in range(R+1-p))
coeff=[]
a=[Dsmall(i) for i in range(9)]
while a:
    coeff.append(a[0])
    a=[x-y for x,y in zip(a[1:],a)]
def D(R):
    return sum(c*comb(R,i) for i,c in enumerate(coeff))
assert all(D(r)==Dsmall(r) for r in range(22))
print('link dimensions for R=0,1,2,3,4:',*(D(r) for r in range(5)))
# Conservative integer ceiling. The flavor registers allow all occupations.
def bound(L,a,R):
    V=round(L/a)**3
    n=24*V+3*V*(D(R)-1).bit_length()
    b=ceil(log2(16*pi*n/.003))
    assert 2**(b-1) < 16*Fraction(333,106)*n*1000/3
    assert 2**b > 16*Fraction(355,113)*n*1000/3
    return n,b
for L,a in [(40,.2),(80,.2),(80,.1),(80,.05)]:
    V=round(L/a)**3
    # dimensionless Hamiltonian aH.  g^2>=1, g^2<=2 and |am|<=1.
    B=258*V
    # Sensitivity only. No assumed lower bound for the actual reference.
    gap=Fraction(str(a))/792
    print('L=%.0f fm a=%.2f fm: n(R=2)=%d'%(L,a,bound(L,a,2)[0]))
    for k in (8,64,512,4096):
        beta=Fraction(1,2**k)
        target=8*(2*B+3000*B*(1+B/gap)/beta)
        R=1+isqrt((target.numerator-1)//target.denominator)
        assert (R-1)**2 < target <= R**2
        Dminus=Fraction(R**2,8)-2*B
        err=Fraction(3,2)*B/Dminus*(1+B/gap)+beta/3000
        assert err<beta and err*(1+2/beta)<Fraction(4,1000)
        print('  sensitivity k=%d bits(R)=%d n=%d bits(angle)=%d'%
              (k,R.bit_length(),*bound(L,a,R)))
print('A Z flavor-register bits at V=64')
for A,Z in [(2,1),(4,2),(16,8),(40,18)]:
    N=12*64
    print(A,Z,(comb(N,N//2+A+Z)*comb(N,N//2+2*A-Z)-1).bit_length())

# Check projection estimate on a nontrivial coupled block.
rng=np.random.default_rng(12104)
worst=0.
for trial in range(128):
    C=rng.normal(size=(5,4))
    C/=np.linalg.norm(C,2)
    A=np.diag([0.,.6,1.,1.3])
    D0=np.diag(50.+np.arange(5))
    H=np.block([[A,C.T],[C,D0]])
    psi=np.linalg.eigh(H)[1][:,0]
    rho=np.hypot(1.,1/.6)/50
    worst=max(worst,np.linalg.norm(psi[1:])/rho)
assert worst<1
print('Largest ratio of actual sine to bound %.7f'%worst)
# Realize the binary preparation tree in vector form with rounded angles.
for n in (4,8,10):
    b=ceil(log2(16*pi*n/.003))
    step=2*pi/2**b
    rnd=lambda x: step*np.round(x/step)
    z=rng.normal(size=2**n)+1j*rng.normal(size=2**n)
    z/=np.linalg.norm(z)
    y=np.array([1.])
    for k in range(n):
        w=np.linalg.norm(z.reshape(2**k,2,-1),axis=2)
        theta=rnd(2*np.arctan2(w[:,1],w[:,0]))
        y=np.stack([y*np.cos(theta/2),y*np.sin(theta/2)],axis=1).ravel()
    y=y*np.exp(1j*rnd(np.angle(z)))
    print('rounded state n=%d norm error %.3g'%(n,np.linalg.norm(y-z)))
    assert np.linalg.norm(y-z)<.003
# Independent arbitrary eigensolver phases must disappear before synthesis.
def ref(w,x):
    a=np.vdot(w,x)
    return x*(a.conjugate()/abs(a))
for i in range(256):
    x=rng.normal(size=8)+1j*rng.normal(size=8)
    x/=np.linalg.norm(x)
    w=np.eye(8)[0]
    y=x*np.exp(1j*rng.uniform(-pi,pi))
    assert np.linalg.norm(ref(w,x)-ref(w,y))<1.e-13
    v=x+1.e-5*(rng.normal(size=8)+1j*rng.normal(size=8))
    v/=np.linalg.norm(v)
    e=np.linalg.norm(x-v)
    assert e < abs(x[0])
    assert np.linalg.norm(ref(w,y)-ref(w,v))<=e*(1+2/abs(x[0]))
print("Fixed reference invariance and perturbation estimates: 256")
