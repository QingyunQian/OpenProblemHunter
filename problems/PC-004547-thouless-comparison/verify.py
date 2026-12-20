import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from pathlib import Path
from scipy.ndimage import uniform_filter1d
taus=np.geomspace(.001,.55,145)
goe=2*taus-taus*np.log1p(2*taus)
edges=np.geomspace(.8,512,29)
mid=np.r_[.4,np.sqrt(edges[:-1]*edges[1:])]
def first(x,y,target):
    i=np.nonzero(y<=target)[0]
    if not len(i):return np.nan
    i=i[0]
    if i==0:return x[0]
    return x[i-1]+(target-y[i-1])/(y[i]-y[i-1])*(x[i]-x[i-1])
def analyze(a,tol=.18):
    delta=a['delta']
    rel=uniform_filter1d((a['power']-abs(a['z'])**2)/goe,9)
    ramp=(taus<=.4)
    bad=np.nonzero(ramp&(abs(rel-1)>tol))[0]
    i=(bad[-1]+1)if len(bad)else 0
    sff=delta/taus[i] if taus[i]<=.2 else np.nan
    h=a['hist']
    var=h[1:,:-1]/np.maximum(h[0,:-1],1.e-12)
    v=var/var[:,:1]
    valid=h[0,:-1]>1
    eth=[first(mid[valid],row[valid],.5) for row in v]
    times=np.arange(1025)*np.pi/16
    tr=a['tr'][::2]
    frozen=a['frozen'][::2]/tr[:,0]
    # A static diagonal projection above threshold invalidates the relaxation fit.
    rates=[1/first(times,y/y[0],np.exp(-1)) if a0<np.exp(-1) else np.nan for y,a0 in zip(tr,frozen)]
    return np.r_[sff,np.array(eth)*delta,rates,frozen],a['loop'][:,:,0]/a['loop'][:,:,1]
def report(f):
    data=dict(np.load(f))
    def avg(w):return {k:(w@v.reshape(20,-1)).reshape(v.shape[1:])for k,v in data.items()}
    a=avg(np.ones(20)/20)
    t,c=analyze(a)
    rng=np.random.default_rng(9067)
    r,h=zip(*(analyze(avg(w))for w in rng.multinomial(20,np.ones(20)/20,size=250)/20))
    x=np.array(r)
    h=np.array(h)
    print(f.stem,'delta %.6g gap %.4f'%(a['delta'],a['ratio']),'sff-12/25%',np.round([analyze(a,z)[0][0]for z in [.12,.25]],5))
    print(' point',t.round(5))
    print(' valid',np.mean(np.isfinite(x),axis=0).round(2))
    for p in [10,90]:
        print(' p%d'%p,np.array([np.percentile(y[np.isfinite(y)],p)if np.any(np.isfinite(y))else np.nan for y in x.T]).round(5))
    print(' widths/delta',(t[1:4]/a['delta']).round(1))
    for i in range(3):
        print(' signed',i,c[:,i].round(4),'se',h[:,:,i].std(0).round(4))
if __name__=='__main__':
    for f in sorted(Path('blocks').glob('*.npz')):report(f)
