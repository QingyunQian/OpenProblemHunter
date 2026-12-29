"""Finite-grid one-scan test. NumPy only. No Born-linearized data."""
import numpy as np

n, m = 32, 5
N=n*n
rng=np.random.default_rng(12090)
xx,yy=np.indices((n,n))
site=np.array([15*n+15,15*n+16,16*n+15,16*n+16])
R=m*len(site)
w=(np.fft.fftfreq(n)[:,None]**2+np.fft.fftfreq(n)[None,:]**2).ravel()
# lambda=0.0025 nm, pixel=0.1 nm, slice spacing=24 nm.
step=np.exp(-6j*np.pi*w)
p=rng.choice(N,256,replace=False)
probe=np.exp(2j*np.pi*rng.random(N))/np.sqrt(N)
def fft(a):
    return np.fft.fft2(a.reshape(n,n,-1),axes=(0,1),norm="ortho").reshape(N,-1)
def ifft(a):
    return np.fft.ifft2(a.reshape(n,n,-1),axes=(0,1),norm="ortho").reshape(N,-1)
Fprobe=probe[:,None]*np.exp(-2j*np.pi/n*(
    np.outer(xx.ravel(),xx.ravel())+np.outer(yy.ravel(),yy.ravel())))
a=step[p,None]**(m-1)*Fprobe[p]
Z=np.vstack([ifft((step[:,None]**j)*Fprobe)[site] for j in range(m)]).T
H=np.hstack([step[p,None]**(m-1-j)*Fprobe[p][:,site]/
            (probe[p,None]*np.sqrt(N)) for j in range(m)])
Q=np.einsum('ia,ib->iab',Z,Z.conj()).reshape(N,-1)
# Orthonormal basis of the real quadratic nuisance span.
u,s,_=np.linalg.svd(np.hstack([Q.real,Q.imag]),full_matrices=False)
U=u[:,s>s[0]*1e-12]
L=[]
small=[]
for ap in a:
    A=Z*ap[:,None].conj()
    D=2*np.hstack([A.real,-A.imag])
    D=D-U@(U.T@D)
    small.append(np.linalg.svd(D,compute_uv=False)[-1])
    B=np.linalg.pinv(D)
    L.append(B[:R]+1j*B[R:])
L=np.array(L)
alpha=min(small)
beta=np.linalg.svd(H,compute_uv=False)[-1]
print("Quadratic rank",U.shape[1],"alpha=%.7g beta=%.7g gain bound=%.7g"%(alpha,beta,1/(alpha*beta)))
assert alpha>.001 and beta>.03
def data(phases):
    # Direct independent split-step forward calculation.
    x=ifft(Fprobe)
    for j in range(m):
        x[site]*=np.exp(1j*phases[j,:,None])
        if j<m-1:
            x=ifft(step[:,None]*fft(x))
    return abs(fft(x)[p])**2
def solve(intensity):
    g=(intensity-abs(a)**2).T
    g=g-U@(U.T@g)
    C=np.einsum('pki,ip->pk',L,g)
    return (1+np.diag(np.linalg.pinv(H)@C)).reshape(m,-1)
def angle(z,x):
    return np.angle(z*np.exp(-1j*x))
stack=np.array([[1.9,1.9,-1.6,-1.6]]*2+[[-2.1,-2.1,2.4,2.4]]*3)
defect=stack.copy()
defect[2,1]=.45
for name,x in [("interface",stack),("buried defect",defect)]:
    I=data(x)
    err=np.max(abs(angle(solve(I),x)))
    assert err<1e-9
    pert=rng.normal(size=I.shape)
    pert*=1e-4*np.linalg.norm(I)/np.linalg.norm(pert)
    e=angle(solve(I+pert),x)
    bound=np.linalg.norm(pert)/(alpha*beta)
    assert bound<1 and np.max(abs(e))<=np.arcsin(bound)
    print("%s exact phase max <1e-9, noisy rms=%.6g max=%.6g bound=%.6g rad"%(
        name,np.linalg.norm(e)/np.sqrt(R),np.max(abs(e)),np.arcsin(bound)))
    if name=="buried defect":
        leakage=abs(e[[0,1,3,4]]).max()/2.55
        print("Off-depth maximum error / defect phase contrast = %.6g"%leakage)
