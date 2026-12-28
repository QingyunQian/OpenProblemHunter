"""Independent planted systems. Block jackknife and cluster bootstrap."""
import numpy as np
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
    subprocess.run(['g++','-O3','-std=c++17','mk.cpp','-o',f],check=True)
    print('dim N samples density; t acceptance mean ratio jack lo hi top1%-share-in-second; survivor selection')
    for d,n,b,p in [(3,96,56,5.10),(4,96,56,5.10),(3,144,36,5.10),(4,144,36,5.10),(5,176,32,5.10)]:
        a=np.loadtxt(io.BytesIO(subprocess.check_output([f,str(d),str(n),str(b),str(p)]))).reshape(b,6,1+n)
        print(d,n,b,p)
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
        print('adjacent log-slopes',fmt(np.diff(np.log(a[:,:,1:].mean((0,2))))/np.log(2)),flush=True)
