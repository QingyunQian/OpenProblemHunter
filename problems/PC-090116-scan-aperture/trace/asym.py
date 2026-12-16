from beam import *
def asym(n,pts,q=2):
    i,j=grid(n)
    gx,gw=leggauss(q)
    gx=(gx+1)/2
    out=np.zeros((len(pts),len(i)*2),complex)
    for f in np.unique(pts[:,0]):
        ix=np.where(pts[:,0]==f)[0]
        z=2*np.pi*f*0.9/(345*.133)
        d=np.sinc(z/(1152*np.pi))
        sx,sy=pts[ix,1]*.15,pts[ix,2]/60
        u=(np.arange(n)[None,:]+gx[:,None])/n
        for a in range(q):
            for b in range(q):
                r2=u[a,i]**2+u[b,j]**2
                e=z*gw[a]*gw[b]/(2*np.pi*n*n*d)*H(z,r2)*np.exp(1j*z*r2)
                cy=np.cos(z*sy[:,None]*u[b,j])
                cx=np.exp(1j*z*sx[:,None]*u[a,i])
                out[ix]+=np.hstack([cy*e*cx,cy*e*cx.conj()])
    return out
n=int(sys.argv[1])
pts=points(6,17,1)
pts[:,1]=pts[:,1]*2-1
K=asym(n,pts)
m=n*n//2
rng=np.random.default_rng(75401)
tm=time.monotonic()
for t in range(66):
    ph=rng.uniform(0,6.28)+rng.uniform(-.075,-.002)*(pts[:,0]-400)+rng.uniform(-4,5)*pts[:,1]**2+rng.uniform(-5,5)*pts[:,1]+rng.uniform(-2,2)*(pts[:,0]-400)*pts[:,1]/40
    if t>=48:ph=rng.uniform(0,6.28,len(pts))
    v=top((np.exp(1j*ph)@K).real,m)
    v,p,val=solve_smooth(K,m,v,loops=24,tau=.24)
    a=K@v
    print(t,'trial',round(min(abs(a))**2,6),round(min(abs(K@top(val,m)))**2,6),sum(abs(v[:len(v)//2]-v[len(v)//2:])),round(time.monotonic()-tm,2),flush=True)
    np.savez('as%d_%d.npz'%(n,t),v=v,p=p,val=val)
