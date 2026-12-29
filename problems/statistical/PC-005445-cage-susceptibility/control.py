'''Known, nonescaping Gaussian cage and finite-size diagnostics.'''
import numpy as np
from scipy.special import gammainc
from pathlib import Path
rng=np.random.default_rng(545200)
for d in (3,4,5):
    ref=.42
    stats=[]
    for i in range(30):
        x=rng.standard_normal((20000,7,d))*np.sqrt(ref/(2*d))
        y=((x[:,1:]-x[:,:1])**2).sum(2)
        def ratio(v):return d*v.var()/v.mean()**2
        stats.append([ratio(y[y.max(1)<r,-1]) for r in (1.,2.,np.inf)])
    av=np.mean(stats,0);se=np.std(stats,0,ddof=1)/np.sqrt(len(stats))
    print('Gaussian d, R1 R2 unselected and SE',d,av,se)
    assert abs(av[2]-2)<.03 and av[0]<1.9
    # The corresponding ratio if only the final displacement is capped.
    for r in (1.,2.):
        z=r*d/(2*ref)
        P=[gammainc(d/2+i,z) for i in range(3)]
        print('one checkpoint analytic ratio',r,d*((1+2/d)*P[0]*P[2]/P[1]**2-1))
    prev=None
    for n in (192,384,768):
        f=Path(f'Y{d}_{n}.npy')
        if not f.exists():continue
        a=np.load(f)[:,:,1:]
        b=len(a)
        y=a[:,-1]
        obs=[]
        for r in (1.,2.,np.inf):
            I=a.max(1)<r
            z=np.c_[I.mean(1),(I*y).mean(1),(I*y*y).mean(1)]
            mu=np.vstack([z.mean(0),(z.sum(0)-z)/(b-1)])
            obs.extend([mu[:,1]/mu[:,0],d*(mu[:,0]*mu[:,2]/mu[:,1]**2-1)])
        stats=np.array(obs)
        u=stats[:,0]
        se=np.sqrt(b-1)*stats[:,1:].std(axis=1)
        if prev is not None:
            print('last lag change by doubling N, R1 R2 inf, mean ratio',d,n)
            print(u-prev[0],'SE',np.hypot(se,prev[1]))
        prev=(u,se)
