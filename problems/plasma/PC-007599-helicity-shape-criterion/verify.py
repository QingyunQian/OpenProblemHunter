"""Short-time parity-symmetric Galerkin checks. One CPU thread."""
import numpy as np
from scipy.fft import fftn, ifftn

# 2pi-periodic, coefficients normalized to physical Fourier-series units.
def run(N):
    ks=np.rint(np.fft.fftfreq(N)*N).astype(int)
    K=np.array(np.meshgrid(ks,ks,ks,indexing="ij"))
    k2=np.sum(K*K,axis=0)
    keep=(3*np.max(abs(K),axis=0)<N)&(k2>0)
    km=np.sqrt(k2)
    inv=keep/np.maximum(km,1)
    def dot(a,b): return np.sum(a*b,axis=0)
    def prod(a,b): return np.vdot(a,b).real
    def proj(a): return (a-K*(inv**2*dot(K,a)))*keep
    def cr(a,b): return np.cross(a,b,axis=0)
    def curl(a): return 1j*cr(K,a)
    def f(a): return fftn(a,axes=(-3,-2,-1),norm="forward",workers=1)
    def x(a): return ifftn(a,axes=(-3,-2,-1),norm="forward",workers=1).real
    # Identical band-limited seed at both resolutions. Even B, odd A and u.
    rng=np.random.default_rng(7599)
    raw=rng.normal(size=(3,19,19,19))
    def series(q): return raw[:,q[0]%19,q[1]%19,q[2]%19]
    B=proj((series(K)+series(-K))*km*np.exp(-k2/16.)*(km<=8))
    B=B/np.sqrt(prod(B,B))
    def moment(b,m): return prod(b,b*inv**m)
    def obs(b):
        m0,m1,m2=[moment(b,m) for m in range(3)]
        xi=m1/m0
        assert abs(prod(curl(b)*inv**2,b))<1.e-11
        # Sum of low nonzero h modes, a band statistic, not I_H.
        h=f(dot(x(curl(b)*inv**2),x(b)))
        return np.array([m0,xi,m2,m0*xi**2,m0**2*xi**5,
                         np.sum(abs(h[(k2>0)&(k2<=4)])**2)])
    o=obs(B)
    # Fourier Frechet gradients of log M_m for m=0,1,2.
    g=[2*proj(f(cr(x(B),x(curl(B)*inv**m))))/moment(B,m) for m in range(3)]
    G=np.array([[prod(a,b) for b in g] for a in g])
    print("N",N,"eigenvalues",np.round(np.linalg.eigvalsh(G),7))
    assert np.linalg.eigvalsh(G)[0]>.001
    D=5.e-4
    loss=np.array([-2*D*prod(B,k2*B*inv**m)/moment(B,m) for m in range(3)])
    def rhs(u,b):
        v=x(u)
        y=x(b)
        return (proj(f(cr(v,x(curl(u)))-cr(y,x(curl(b)))))-D*k2*u,
                curl(f(cr(v,y)))*keep-D*k2*b)
    def step(u,b,h):
        a,c=rhs(u,b)
        d,e=rhs(u+h*a/2,b+h*c/2)
        l,m=rhs(u+h*d/2,b+h*e/2)
        p,q=rhs(u+h*l,b+h*m)
        return u+(h/6)*(a+2*d+2*l+p),b+(h/6)*(c+2*e+2*m+q)
    for alpha in (.4,.5,.65):
        target=.15*np.array([-1.,-1.+alpha,.25])
        u=sum(c*v for c,v in zip(np.linalg.solve(G,target-loss),g))
        b=B.copy()
        du,db=rhs(u,b)
        slopes=np.array([2*prod(db,b*inv**m)/moment(b,m) for m in range(3)])
        assert np.max(abs(slopes-target))<1.e-11 and prod(u,u)<.25
        assert abs(prod(u,du)+prod(b,db)+D*(prod(u,k2*u)+prod(b,k2*b)))<1.e-10
        print("alpha, kinetic/magnetic, log slopes",alpha,round(prod(u,u),5),
              np.round(slopes,6))
        if N==48 and alpha==.5: continue
        print("xi, S",round(o[1],7),round(o[1]/D,3))
        print("t, ratios B2 xi A2 B2xi2 B4xi5 low-h")
        total=prod(u,u)+prod(b,b)
        for i in range(1,81):
            u,b=step(u,b,.00125)
            if i in [2,8,20,80]:
                data=obs(b)/o
                assert data[0]<1 and data[1]>1 and prod(u,u)+prod(b,b)<total
                du,db=rhs(u,b)
                r0=2*prod(db,b)/moment(b,0)
                r1=2*prod(db,b*inv)/moment(b,1)
                print(i*.00125,*np.round(data,7),'instantaneous',-r0/(r1-r0),flush=True)
for n in [32,48]:
    run(n)
print("PASS")
