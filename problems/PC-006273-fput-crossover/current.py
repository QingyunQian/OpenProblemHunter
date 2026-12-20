from fput import *
from multiprocessing import Pool
# Measure exact work on upper-half harmonic energy plus its equal-leg
# share of quartic energy. Resolve it by multiplicity and phase harmonic.
def one(a):
    n,g,seed,end,stepout=a
    eta=(1+3*g)**.25
    delt=.02/(1+g)**.25
    dt=delt*stepout
    v,w=setup(n,g,seed)
    def resolve(z):
        # On bonds r=Dq has cosine coefficients w_k Q_k.
        q,p=modes(z).transpose(1,0,2)
        def bonds(u):
            u=np.pad(u,((0,0),(1,0)))
            upper=u.copy()
            upper[:,:n//2+1]=0
            h=idct(upper,type=2,norm='ortho')
            return h,idct(u,type=2,norm='ortho')-h
        h,l=bonds(w*q)
        dh,dl=bonds(w*p)
        assert np.max(abs(h+l-np.diff(z[:,0,:])))<5e-11
        assert np.max(abs(dh+dl-np.diff(z[:,1,:])))<5e-11
        # net upper share
        e=.5*((w*q)**2+p*p)[:,n//2:].sum(1)+.25*(h*(h+l)**3).sum(1)
        b,a=bonds(p/eta)
        db,da=bonds(-eta*w*w*q)
        def polynomial(r,s,u,v):
            # r low, s high. v is the high derivative.
            J=.75*(s*u-r*v)
            return np.stack([(J*r*r).sum(1),(2*J*r*s).sum(1),(J*s*s).sum(1)],axis=1)
        j=polynomial(l,h,dl,dh)
        k=polynomial(a,b,da,db)
        mid=.25*(polynomial(l+a,h+b,dl+da,dh+db)+polynomial(l-a,h-b,dl-da,dh-db))
        zero=(j+k+mid)*.25
        two=(j-k)*.5
        four=(j+k-mid)*.25
        return e,np.stack([zero,two,four],axis=2)
    e0,f0=resolve(v[None])
    acc=.5*f0[0]
    out=[]
    prev=0
    for portion in [.25,.5,1.]:
        last=round(portion*end/dt)
        for i in range(prev,last,128):
            k=min(128,last-i)
            z=np.empty((k,2,n+2))
            step(n,v.ctypes.data,delt,stepout,k,z.ctypes.data)
            e,f=resolve(z)
            acc+=f.sum(0)
        prev=last
        res=(acc-.5*f[-1])*dt/(n*g)
        actual=(e[-1]-e0[0])/(n*g)
        out.append(np.r_[last*dt,res.ravel(),actual,abs(res.sum()-actual)])
    return out
if __name__=='__main__':
    with Pool(8) as pool:
        for n,g,replicas,stride in [(440,g,12,4) for g in [.25,1.,4.,16.]]+[(440,g,4,2)for g in [1.,4.]]+[(1330,g,6,4)for g in [1.,4.]]:
            a=np.load('series/N440-G%g-h1.npz'%g)
            end=a['t'][a['y'].mean(0)>=.9][0]
            b=np.array(pool.map(one,[(n,g,50001+i,n and end,stride)for i in range(replicas)]))
            np.save('series/flux-N%d-G%g-d%d.npy'%(n,g,stride),b)
            print(n,g,replicas,stride,'worst closure',b[:,:,-1].max(),'mean\n',b.mean(0).round(6),flush=True)
