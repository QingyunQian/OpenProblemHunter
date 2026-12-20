import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from pathlib import Path
import numpy as np
def envelope(tr,frozen):
    # generalized eigenvalues of centered 2 x 2 relaxation matrix,
    # keeping both the spin and the energy density wave.
    a,b,c=tr[:,0]
    assert a*c-b*b>0
    def maximum(X):
        u,v,w=X
        p=(a*w+c*u-2*b*v)/(2*(a*c-b*b))
        return p+np.sqrt(np.maximum(0.,p*p-(u*w-v*v)/(a*c-b*b)))
    r=maximum(tr);f=maximum(frozen)
    ts=np.arange(len(r))*np.pi/16.
    def first(y):
        j=np.nonzero(y<=np.exp(-1))[0]
        return ts[j[0]] if len(j) and f<np.exp(-1) else np.nan
    z=np.stack([first(r-.00025*ts),first(r),first(r+.00025*ts)])
    return np.r_[1/z[::-1],f]
def show(f):
    d=dict(np.load(f))
    t=d['tr'];s=d['frozen']
    result=envelope(t.mean(0),s.mean(0))
    r=np.random.default_rng(42)
    z=[]
    for _ in range(250):
        j=r.integers(0,len(s),len(s))
        z.append(envelope(t[j].mean(0),s[j].mean(0)))
    u=np.array(z)[:,1];u=u[np.isfinite(u)]
    c=t.mean(0)
    cross=c[1]/np.sqrt(c[0,0]*c[2,0])
    print(f.stem,'rate bounds, frozen',result.round(5),'valid %.3f'%(len(u)/250),'interval',np.round(np.quantile(u,[.10,.9]),5)if len(u) else '-','max cross %.4f'%np.max(np.abs(cross)))
if __name__=='__main__':
    for f in sorted(Path('blocks').glob('*.npz')):show(f)
