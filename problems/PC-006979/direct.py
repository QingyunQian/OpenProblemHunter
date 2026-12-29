"""Position-phase dipole and first-phonon derivative. Same parameters as verify.py."""
import numpy as np
a,d=.6,.4
p1=(1+d*d)**(-1.5)
p2=-3*d*(1+d*d)**(-2.5)
q=2*np.pi*np.array([3,2,5])/17
def symbols(k):
    u=4*np.sin(k/2)**2
    return u[...,2],u.sum(-1)
def f(k):
    z,l=symbols(k)
    return l/(l+a*p1*z)
z,l=symbols(q)
fp=a*p1*2*np.sin(q)*(z-l*np.array([0.,0.,1.]))/(l+a*p1*z)**2
def response(Q):
    z,l=symbols(Q)
    D=l+a*p1*z
    H=-a*p2*f(q)*(1-np.exp(-1j*Q[...,2]))/np.where(D==0,1.,D)
    total=.12+.04*np.cos(Q[...,0])+H*f(Q-q)
    dip=H*f(q)
    finite=-H*(np.sin(Q)@fp)
    return total,np.stack([dip,dip+finite])
def table(N):
    r=np.fft.fftfreq(N)*N
    Q=np.stack(np.meshgrid(r,r,r,indexing='ij'),-1)*2*np.pi/N
    full,sub=response(Q)
    return np.fft.fftn(full-sub,axes=(1,2,3))/N**3,r

def direct(M,v,h):
    # Characters m*Q+j*q. Real-space group Z_M x Z_17, mixed source at (1,0).
    Q=2*np.pi*np.array(v)/M
    m,j=np.indices((M,17))
    z,l=symbols(m[...,None]*Q+j[...,None]*q)
    assert np.sum(l<1.e-12)==1
    l[0,0]=1.
    T=-a*z/l
    u1=np.exp(2j*np.pi*j/17)
    u2=np.exp(2j*np.pi*m/M)/u1
    def solve(u):
        E=np.zeros_like(u)
        for _ in range(120):
            y=d+u+E
            P=y/np.sqrt(1+y*y)-d/np.sqrt(1+d*d)
            p=np.fft.fft2(P)
            nextE=np.fft.ifft2(T*p)
            if np.max(abs(nextE-E))<2e-15:break
            E=nextE
        else:raise ValueError("SCF")
        return -a*(1-np.exp(-1j*Q[2]))*p[1,0]/l[1,0]/(17*M)
    return .12+.04*np.cos(Q[0])+sum(i*j*solve(h*(i*u1+j*u2)) for i in (-1,1) for j in (-1,1))/(4*h*h)
N=13
r=np.rint(np.fft.fftfreq(N)*N).astype(int)
X=np.stack(np.meshgrid(r,r,r,indexing='ij'),-1)
coarse=np.empty(X.shape[:-1],complex)
for idx in np.ndindex(coarse.shape):
    v0=X[idx]
    # Zero macroscopic head is the convention at the origin.
    coarse[idx]=direct(N,v0,.001) if any(v0) else .16
ref,subs=response(2*np.pi*X/N)
res=np.max(abs(coarse-ref))
print("direct coarse vs analytical max",res,flush=True)
assert res<2e-6
F=np.fft.fftn(coarse-subs,axes=(1,2,3))/N**3
print("direction M Re(direct) Im(direct) step_change dip_error corrected_error direct_vs_closed")
for v in [(0,0,1),(1,0,1),(1,1,1),(1,0,0)]:
    for M in (65,257,1025):
        Q=2*np.pi*np.array(v)/M
        b,c=direct(M,v,.002),direct(M,v,.001)
        fd=(4*c-b)/3
        full,sub=response(Q)
        y=np.einsum("aijk,i,j,k->a",F,*np.exp(1j*Q[:,None]*r))
        err=abs(y+sub-fd)
        print(v,M,*("%.10g"%x for x in (fd.real,fd.imag,abs(c-b),*err,abs(full-fd))),flush=True)
        assert abs(fd-full)<1.e-6
        if M==1025 and v[2]:assert err[1]<1.e-4 and err[0]>3.e-3
