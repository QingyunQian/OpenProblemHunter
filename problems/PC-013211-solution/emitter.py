"""Modular-vector and uniform-gap checks for gap.md. Python 3 with NumPy."""
import itertools
import math
import numpy as np

def ground(n,g):
    h=2*np.eye(n+1)
    h[0,0]=0
    for i in range(n):
        h[i,i+1]=h[i+1,i]=-g if i==0 else -.25
    w,u=np.linalg.eigh(h)
    a=u[:,0]*np.sign(u[0,0])
    assert -g<=w[0]<=0 and np.all(a>0)
    assert np.linalg.norm(a[1:])<=g
    assert a[n]>=a[0]*g*4*12.**(-n)
    return a[0],np.linalg.norm(a[1:n]),a[n]

def finite_gap(n,d,g):
    # Full root + wire, allowing every multi-marker configuration.
    # Root basis 0 (U) or i (V_i); remaining orthogonal root sectors decouple.
    states=list(itertools.product(range(d+1),repeat=n+1))
    ix={x:i for i,x in enumerate(states)}
    H=np.diag([float(sum(bool(x) for x in s)) for s in states])
    for j,x in enumerate(states):
        if x[0]==x[1]==0:
            for c in range(1,d+1):
                k=ix[(c,c)+x[2:]]
                H[j,k]=H[k,j]=-g/math.sqrt(d)
        for i in range(1,n):
            if x[i] and not x[i+1]:
                k=ix[x[:i]+(0,x[i])+x[i+2:]]
                H[j,k]=H[k,j]=-.25
    eig=np.linalg.eigvalsh(H)
    a0,_,_=ground(n,g)
    w=np.zeros(len(ix))
    # Recover the Jacobi ground amplitudes independently by a resolvent solve.
    R=(2-eig[0])*np.eye(n)-.25*(np.eye(n,k=1)+np.eye(n,k=-1))
    a=np.linalg.solve(R,g*a0*np.eye(n)[0])
    w[0]=a0
    for c in range(1,d+1):
        for i in range(1,n+1):
            k=ix[(c,)+(0,)*(i-1)+(c,)+(0,)*(n-i)]
            w[k]=a[i-1]/math.sqrt(d)
    assert abs(np.linalg.norm(w)-1)<1.e-11
    assert np.linalg.norm(H@w-eig[0]*w)<1.e-11
    assert eig[1]-eig[0] >= .5-2*g-1.e-12

def mod(psi,axes):
    # K_R psi via the singular values across a cut, with s log(s)=0 at zero.
    rot=axes+tuple(i for i in range(4) if i not in axes)
    a=psi.transpose(rot)
    A=a.reshape(a.shape[0]*a.shape[1],-1)
    u,x,v=np.linalg.svd(A,full_matrices=False)
    y=-2*x*np.log(np.maximum(x,1.e-300))
    return ((u*y)@v).reshape(a.shape).transpose(np.argsort(rot))

def comm(a,b):
    return -2*np.vdot(a,b).imag

def contrast(psi,m,which):
    # State axes A,B,C,D. B includes the marker in a compressed orthonormal basis.
    # Remaining third root string and pair in order (AB|C or BC|A).
    rot=(0,1,2,3) if which==0 else (1,2,0,3)
    a=psi.transpose(rot)
    rows=np.arange(2**m)
    K=np.zeros_like(a)
    E=np.zeros_like(a)
    P=np.zeros_like(a)
    for mask in rows:
        bits=[i for i in range(m) if not mask>>i&1]
        pk=(1/3)**(m-len(bits))*(2/3)**len(bits)
        K[:,:,mask,:]=-np.log(pk)*a[:,:,mask,:]
        if not bits:
            continue
        ids=rows[(rows&mask)==0]
        partners=(2**m-1)^mask^ids
        left=ids*(m+1) if which==1 else ids
        right=partners*(m+1) if which==0 else partners
        basis=np.stack([1-2*((ids>>i)&1) for i in bits]).T/np.sqrt(len(ids))
        vals=basis.T@a[left,right,mask,:]
        P[left,right,mask,:]=basis@vals
        E[left,right,mask,:]=basis@(vals-vals.mean(axis=0))
    return tuple(b.transpose(np.argsort(rot)) for b in (K,E,P))

def test_J(m,n,g):
    a0,aB,aD=ground(n,g)
    p=aD*aD
    d=2**m
    h=m+1
    psi=np.zeros((d,d*h,d,h),complex)
    omega=np.exp(2j*np.pi/3)
    for loc in itertools.product(range(3),repeat=m):
        a,b,c=[sum(1<<i for i,z in enumerate(loc) if z==j) for j in range(3)]
        psi[a,b*h,c,0]=a0
        for i,z in enumerate(loc):
            v=omega**z/np.sqrt(m)
            psi[a,b*h+i+1,c,0]=v*aB
            psi[a,b*h,c,i+1]=v*aD
    psi/=np.sqrt(3**m)
    assert abs(np.linalg.norm(psi)-1)<1.e-11
    k=[mod(psi,(0,1)),mod(psi,(1,2))]
    L=np.log(4*m/(3*p))
    mats=[contrast(psi,m,q) for q in range(2)]
    R=[k[q]-mats[q][0] for q in range(2)]
    assert abs(comm(*k)-comm(*R))<3.e-12
    for q,(_,e,pr) in enumerate(mats):
        assert np.linalg.norm(pr-e)**2<=p/m+1.e-15
        assert np.linalg.norm(R[q]-L*e)**2<=4*p*np.log(p)**2
        assert abs(np.vdot(e,R[q])-L*np.vdot(e,e))<1.e-12
    assert abs(comm(mats[0][2],mats[1][2])/p-math.sqrt(3)/4)<1.e-10
    return comm(*k)

def test_sigma(n,g):
    a0,aB,aD=ground(n,g)
    psi=np.zeros((2,6,2,3),complex)
    psi[1,3,0,0]=a0
    for species in (1,2):
        for A in (1,0):
            b=1-A
            C=2-species
            phase=1j if species==2 and b==1 else 1
            psi[A,3*b+species,C,0]=aB*phase/2
            psi[A,3*b,C,species]=aD*phase/2
    assert abs(np.linalg.norm(psi)-1)<1.e-12
    Q=np.arange(6)[None,:,None,None]//3+(np.arange(6)[None,:,None,None]%3==2)+np.arange(2)[None,None,:,None]
    v=.5*comm(mod(psi,(0,1)),Q**2*psi)
    exact=-np.log((2+np.sqrt(2))/(2-np.sqrt(2)))/(4*np.sqrt(2))
    assert abs(v/(aD*aD)-exact)<1.e-7
    return v/(aD*aD)

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run with assertions enabled.")
    for n in range(2,5):
        for d in (1,2,3):
            finite_gap(n,d,.1)
    print("Full Hamiltonian checks: 9")
    for n in (2,3,4):
        v=[test_J(m,n,.1) for m in range(1,5)]
        print("length",n,"J, m=1..4:",*(format(z,'.6e') for z in v))
    for n in (2,3,4):
        v=test_sigma(n,.1)
        print("length",n,"Sigma/p:",format(v,'.7f'))
