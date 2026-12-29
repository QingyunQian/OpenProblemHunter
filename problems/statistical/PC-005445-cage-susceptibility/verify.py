"""Independent planted systems. Block jackknife and cluster bootstrap."""
import numpy as np
import sys
from scipy.integrate import quad
from scipy.special import betainc,gamma
import subprocess,tempfile,io
rng=np.random.default_rng(3391)
def ratio(d,x):
    return d*(x[...,1]/x[...,0]**2-1)
def estimate(d,y):
    m=np.column_stack([y.mean(axis=1),(y*y).mean(axis=1)])
    b=len(m)
    av=m.mean(0)
    full=ratio(d,av)
    loo=ratio(d,(b*av-m)/(b-1))
    jack=b*full-(b-1)*loo.mean()
    bs=ratio(d,m[rng.integers(b,size=(1999,b))].mean(1))
    lo,hi=np.quantile(bs,[.025,.975])
    assert lo<hi and abs(ratio(d,av)-d*y.var()/y.mean()**2)<1e-10
    return [av[0],full,jack,lo,hi]
def fmt(a):
    return ' '.join('%.5f'%x for x in a)
with tempfile.TemporaryDirectory() as tmp:
    f=tmp+'/mc'
    subprocess.run(['g++','-O3','-march=native','-std=c++17','mk.cpp','-o',f],check=True)
    print('dim N samples density; t acceptance mean ratio jack lo hi top1%-share-in-second; survivor selection')
    for d,n,b,p in [(d,n,b,5.10) for n,b in ((192,20),(384,16)) for d in (4,3,5)]+[(4,768,12,5.10)]:
        if "--simulate" in sys.argv:
            a=np.loadtxt(io.BytesIO(subprocess.check_output([f,str(d),str(n),str(b),str(p)]))).reshape(b,6,1+n)

        else:
            a=np.load(f"Y{d}_{n}.npy")
        assert a.shape==(b,6,n+1) and (a>=0).all()
        print(d,n,b,p,flush=True)
        vol=np.pi**(d/2)/gamma(1+d/2)
        L=(vol*(1+(n-1)/(d*p)))**(1/d)
        assert L>2 and abs(vol*(n-1)/d/(L**d-vol)-p)<1e-11
        def loss(x):
            return betainc(.5,(d+1)/2,x*x/4) - (1-betainc(.5,(d+1)/2,min(1.,(L-x)**2/4)))
        predicted=quad(lambda r:(1-d*p*loss(.7*r/d)/(n-1))**(n-1),0,1)[0]
        acc=a[:,-1,0]
        print('contact and nominal density, acceptance expected observed SE',p,n*vol/(d*L**d),predicted,acc.mean(),acc.std(ddof=1)/np.sqrt(b))
        assert abs(acc.mean()-predicted)<.004

        for t,z in zip([160,320,640,1280,2560,5120],a.transpose(1,0,2)):
            y=z[:,1:]; a1=estimate(d,y)
            top=(y>=np.quantile(y,.99))
            print(t,fmt([z[:,0].mean()]+a1+[(y[top]**2).sum()/(y*y).sum()]))
            if t in (2560,5120):
                print('cap quantile, excluded, ratio; full across halves')
                for q in (.99,.95):
                    cutoff=np.quantile(y,q)
                    u=y[y<=cutoff]
                    print(q,fmt([cutoff,1-u.size/y.size,d*u.var()/u.mean()**2]))
                print('split',fmt([d*u.var()/u.mean()**2 for u in np.array_split(y,2)]))
        for R in (1.,2.,np.inf):
            idx=np.amax(a[:,:,1:],axis=1)<R
            for j in (4,5):
                v=a[:,j,1:]
                m=np.column_stack([idx.mean(1),(idx*v).mean(1),(idx*v*v).mean(1)])
                def stat(x):
                    return d*(x[...,0]*x[...,2]/x[...,1]**2-1)
                point=stat(m.mean(0))
                loo=stat((m.sum(0)-m)/(b-1))
                jack=b*point-(b-1)*loo.mean()
                bs=stat(m[rng.integers(b,size=(1999,b))].mean(1))
                print('R t keep mean ratio jack CI',R,160*2**j,fmt([idx.mean(),v[idx].mean(),point,jack,*np.quantile(bs,[.025,.975])]))
        # Within-box paired growth, with exactly the same selected sample.
        for R in [1.,2.,np.inf]:
            keep=np.max(a[:,:,1:],axis=1)<R
            def measures(j):
                Y=a[:,j,1:]
                stats=np.column_stack([keep.mean(1),(keep*Y).mean(1),(keep*Y**2).mean(1)])
                m=np.vstack([stats.mean(0),(stats.sum(0)-stats)/(b-1)])
                return np.column_stack([m[:,1]/m[:,0],d*(m[:,0]*m[:,2]/m[:,1]**2-1)])
            diff=measures(5)/measures(4)-1
            print('paired growth R, mean and ratio, SE',R,fmt(diff[0]),fmt(np.sqrt(b-1)*diff[1:].std(0)))
        print('adjacent log-slopes',fmt(np.diff(np.log(a[:,:,1:].mean((0,2))))/np.log(2)),flush=True)
