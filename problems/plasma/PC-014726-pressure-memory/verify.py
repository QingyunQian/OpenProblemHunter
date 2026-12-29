"""Small 2D3V Vlasov-Hermite-Maxwell check, normalized units.
The pressure-memory replay and the full midpoint solution use the same
semidiscrete dynamics. This is an identity test, not a converged PIC scan.
"""
import numpy as np
from itertools import product

N, p, h = 12, 4, .008
A = sorted([a for a in product(range(p+1),repeat=3) if sum(a)<=p],key=sum)
M = len(A)
unit = np.eye(3,dtype=int)
iv = [A.index(tuple(d)) for d in unit]
ix = A.index((1,0,1))
iy = A.index((0,1,1))
# Build moment matrices. The Hermite generating function is exp(t.v-s2*t.t/2).
def matrices(s2):
    V, D = np.zeros((2,3,M,M))
    for l,alpha in enumerate(A):
        for i,d in enumerate(unit):
            if sum(alpha)<p:
                V[i,l,A.index(tuple(alpha+d))]=1
            if alpha[i]:
                D[i,l,A.index(tuple(alpha-d))]=alpha[i]
                V[i,l,A.index(tuple(alpha-d))]=alpha[i]*s2
    R=np.array([D[(i+1)%3]@V[(i+2)%3]-D[(i+2)%3]@V[(i+1)%3] for i in range(3)])
    return V, np.concatenate((D,R))

vm = [matrices(.07),matrices(.018)]
freq=np.fft.fftfreq(N,1/N)
mask=(abs(freq[:,None])<=1)&(abs(freq[None,:])<=1)
e=np.arange(N)*2*np.pi/N
X,Y=np.meshgrid(e,e,indexing="ij")
def low(z):
    return np.fft.ifft2(np.fft.fft2(z)*mask).real

def P(z):
    out=np.zeros_like(z)
    for off in (0,M):
        out[off:off+4]=low(z[off:off+4])
    out[-6:]=low(z[-6:])
    return out

def run(L):
    def dx(a,i):
        return (np.roll(a,-1,i-2)-np.roll(a,1,i-2))*(N/(2*L))
    def curl(a):
        return np.array([dx(a[2],1),-dx(a[2],0),dx(a[1],0)-dx(a[0],1)])
    def rhs(z):
        g=np.zeros_like(z)
        g[-6:-3]=curl(z[-3:])
        g[-3:]=-curl(z[-6:-3])
        for j,(V,F) in enumerate(vm):
            off=j*M
            f=z[off:off+M]
            q,m=((-1,1),(1,4))[j]
            d=sum(-V[i]@dx(f,i).reshape(M,-1) for i in range(2))
            d+=(q/m)*sum((F[i]@f.reshape(M,-1))*z[-6+i].ravel() for i in range(6))
            g[off:off+M]=d.reshape(f.shape)
            g[-6:-3]-=q*f[iv]
        return g
    z=np.zeros((2*M+6,N,N))
    z[0]=z[M]=1+.18/np.cosh(2.2*np.sin(Y))**2
    psi=(.05*np.log(np.cosh(2*np.cos(Y)))+.006*np.cos(X)*np.cos(Y))*L
    z[-3],z[-2]=dx(psi,1),-dx(psi,0)
    z[iv[2]]=-.8*curl(z[-3:])[2]
    z[M+iv[2]]=.2*curl(z[-3:])[2]
    z[-4]=.009*np.cos(X)*np.cos(Y)
    # Keep only P histories at explicit stages. Evaluate missing terms
    # by prefix contractions on demand. No reference trajectory is supplied.
    y0=P(z)
    q0=z-y0
    history=[]
    def contract():
        r=q0
        for stage,b,kind in history:
            v=rhs(stage+r)
            if kind==0:
                base=r
            r=base+b*(v-P(v))
        return r
    y=y0
    err=0.
    for it in range(12):
        for b,kind in [(h/2,0),(h,1)]:
            r=contract()
            if kind==0:
                Ybase=y
            v=rhs(y+r)
            history.append((y,b,kind))
            y=Ybase+b*P(v)
        z+=h*rhs(z+(h/2)*rhs(z))
        err=max(err,np.max(abs(y-P(z))))
    zrec=y+contract()
    err=max(err,np.max(abs(zrec-z)))
    assert err<3e-12
    def rate(a):
        return a[-4,0,0]-a[-4,N//2,0]
    print("L=%2d  Ez contrast %.9g  memory %.9g  xz/yz moments %.8g  max error < 3e-12" %
          (L, rate(z),rate(zrec),np.max(np.abs(zrec[[ix,iy]]))))
for size in (12,24,48):
    run(size)
