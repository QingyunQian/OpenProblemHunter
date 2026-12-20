if not __debug__:
    raise SystemExit("Enable assertions")
from math import comb,factorial as fac,sqrt,prod,log10,pi,sin
from cmath import exp
from itertools import product

def resource(N,theta):
    f=[exp(-.5j*theta*k*(k-1))for k in range(N+1)]
    # Roots of the monic polynomial with elementary symmetric functions f[k].
    r=[1.6*exp(2j*pi*(k+.29)/N)for k in range(N)]
    for it in range(90):
        def step(x,k):
            return sum((-1)**i*v*x**(N-i)for i,v in enumerate(f))/prod(x-y for j,y in enumerate(r)if j!=k)
        u=[x-step(x,k)for k,x in enumerate(r)]
        if max(abs(x-y)for x,y in zip(r,u))<2.e-14:
            r=u
            break
        r=u
    h=sum(abs(z)**2 for z in r)
    lam=.5*(N+h+sqrt((N-h)**2+4*abs(sum(r))**2))
    assert N-1.e-10<=lam<=5*N+1.e-10
    v=[1]
    for z in r:
        a=[x/sqrt(lam)for x in v]
        v=[x+y*z for x,y in zip(a+[0],[0]+a)]
    v=[x*sqrt(fac(N-k)*fac(k))for k,x in enumerate(v)]
    prep=sum(abs(x)**2 for x in v)
    amp=[x*sqrt(comb(N,k)/2**N)for k,x in enumerate(v)]
    assert max(abs(x/amp[0]-y)for x,y in zip(amp,f))<5.e-12
    prob=2*abs(amp[0])**2
    assert abs(prob-2*fac(N)/(2*lam)**N)<1.e-12
    assert prob<=prep<=1+1.e-10
    return [x/amp[0]for x in amp],prob,prob/prep

def evolve(H,s,t):
    def mv(x):return [sum(a*b for a,b in zip(row,x))for row in H]
    for _ in range(8):
        v=s[:]
        for k in range(1,29):
            v=[(-1j*t/(8*k))*y for y in mv(v)]
            s=[a+b for a,b in zip(s,v)]
    return s

def run(N,J,U,t,reps,initial):
    M=len(U)
    bs=[b for b in product(range(N+1),repeat=M)if sum(b)==N]
    F=lambda b:prod(fac(k)for k in b)
    H=[[0.]*len(bs) for b in bs]
    for j,b in enumerate(bs):
        H[j][j]=sum(x*n*(n-1)/2 for x,n in zip(U,b))
        for p,q in product(range(M),repeat=2):
            if not b[q]:continue
            a=list(b)
            a[q]-=1
            a[p]+=1
            H[bs.index(tuple(a))][j]+=J[p][q]*sqrt(a[p]*b[q])
    start=[int(b==initial) for b in bs]
    exact=evolve(H,start,t)
    dt=t/reps
    I=[[int(i==j) for i in range(M)]for j in range(M)]
    cols=[evolve(J,s,dt*.5)for s in I]
    # Walk creation operators through the optical mesh.
    mesh=[]
    for b in bs:
        poly={(0,)*M:1}
        for k,n in enumerate(b):
            for _ in range(n):
                out={}
                for a,c in poly.items():
                    for p,z in enumerate(cols[k]):
                        h=list(a)
                        h[p]+=1
                        h=tuple(h)
                        out[h]=out.get(h,0)+c*z
                poly=out
        mesh.append([poly[a]*sqrt(F(a)/F(b))for a in bs])
    def apply(v):return [sum(z*x for z,x in zip(row,v))for row in zip(*mesh)]
    gates=[resource(N,x*dt) for x in U]
    phase=[prod(g[0][n] for g,n in zip(gates,b))for b in bs]
    state=start
    for _ in range(reps):
        state=apply([x*y for x,y in zip(phase,apply(state))])
    def stats(v):
        p=[abs(z)**2 for z in v]
        assert abs(sum(p)-1)<1.e-10
        avg=lambda f:sum(a*f(b) for a,b in zip(p,bs))
        return p,avg(lambda b:b[0]*b[1])-avg(lambda b:b[0])*avg(lambda b:b[1])
    p,c=stats(state)
    q,z=stats(exact)
    err=sum(abs(a-b) for a,b in zip(p,q))/2
    if M==2:assert abs(z+16/(U[0]**2+16)*sin(t*sqrt(U[0]**2+16)/2)**2)<2.e-13
    logp=lambda i:reps*sum(log10(g[i]) for g in gates)
    print(N,M,reps,*['%.7f'%x for x in (z,c,err)],'%.3f %.3f'%(logp(1),logp(2)))
    return err

for N in range(2,9):resource(N,1.25)
for N,J,U,t,a in [(2,[[0,-1],[-1,0]],[8,8],pi/4,(1,1)),
                    (2,[[.3,-1,0],[-1,0,-.6],[0,-.6,-.4]],[7,5,9],.63,(1,1,0)),
                    (3,[[.3,-1,0],[-1,0,-.6],[0,-.6,-.4]],[7,5,9],.63,(1,1,1))]:
    es=[run(N,J,U,t,r,a)for r in (1,4,16)]
    assert es[-1]<.01 and es[-1]<es[1]/5

def fast(U,t,echo=False):
    from math import asin,atan2,cos
    h=sqrt(U**2+16)
    x=t*h/2
    b=asin(U*sin(x)/h)
    a=.5*atan2(4*sin(x)/h,cos(x))
    f,p,online=resource(2,4*b)
    # First site photon count is 0,1,2. Strip one global phase.
    g=[f[n]*exp(2j*b*(n-1)) for n in range(3)]
    assert abs(g[0]-g[2])+abs(g[1]-1)<2.e-13
    R=[[cos(a),1j*sin(a)],[1j*sin(a),cos(a)]]
    D=[g[2],g[1]]
    for j in range(2):
        col=[sum(R[k][l]*D[l]*R[l][j]for l in range(2))*exp(1j*b)for k in range(2)]
        exact=evolve([[U/2,-2],[-2,-U/2]],[int(i==j)for i in range(2)],t)
        assert max(abs(u-v)for u,v in zip(col,exact))<1.e-12
    if echo:print('compiled %.8f %.8f %.8f %.8f %.8f'%(a,b,abs(col[1])**2,p,online))
for U in (-10,-1,0,2,8,17):
    for t in (0.,.12,pi/4,1.1):
        fast(U,t,U==8 and t==pi/4)
