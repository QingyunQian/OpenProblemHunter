from fput import setup,modes,step,ind
import numpy as np
from multiprocessing import Pool
from pathlib import Path
def one(args):
    n,g,count,rep,ref=args
    seed=39100+int(g*1000)*47+rep+n*100000
    v,w=setup(n,g,seed)
    dt=.48/(1+g)**.25
    sub=24*ref
    m=count*3
    e=np.empty((m+1,n))
    err=0
    for i in range(0,m+1,96):
        k=min(m+1-i,96)
        z=np.empty((k,2,n+2))
        if i==0:z[0]=v
        step(n,v.ctypes.data,dt/sub,sub,k-(i==0),z[int(i==0):].ctypes.data)
        r=np.diff(z[:,0])**2
        err=max(err,np.max(np.abs(((z[:,1]**2).sum(-1)+(r+.5*r*r).sum(-1))/(2*g*n)-1)))
        q,p=modes(z).transpose(1,0,2)
        e[i:i+k]=((q*w)**2+p*p)/2
    b=np.cumsum(e,axis=0)-.5*e
    ix=np.arange(1,count+1)
    y=ind(b[3*ix]-b[2*ix])
    assert np.isfinite(y).all()
    return y,err
cases=[(.15,5800),(.25,3100),(.4,2200),(.65,1700),(1.,1600),(1.6,1450),(2.5,1400),(4.,1300),(8.,1300),(16.,1300),(64.,1300)]
def path(n,g,ref):
    return 'series/N%d-G%g-h%d.npz'%(n,g,ref)
if __name__=='__main__':
    Path('series').mkdir(exist_ok=True)
    with Pool(10) as pool:
        for n,reps,ref in [(440,24,1),(1330,16,1),(2400,12,1),(440,20,2)]:
            for g,count in cases:
                if ref==2 and g not in [.25,1,4,16]:continue
                f=path(n,g,ref)
                if Path(f).exists():continue
                a,b=zip(*pool.map(one,[(n,g,count,i,ref) for i in range(reps)],chunksize=1))
                t=np.arange(1,count+1)*1.44/(1+g)**.25
                y=np.array(a)
                np.savez_compressed(f,t=t,y=y,err=b)
                print(f,t[y.mean(0)>=.9][:1],y.mean(0)[-40:].mean(),max(b),flush=True)
