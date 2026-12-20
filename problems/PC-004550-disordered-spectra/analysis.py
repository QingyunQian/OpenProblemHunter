"""Recompute from raw spectra, or read the losslessly packed per-sample summaries."""
from pathlib import Path
import numpy as np
from chains import stats
import sys
TARGET=.46
names=['R1','R2','R4','R8','R16','R1sq','p10','p25','p50','p75','p90','C1','C8','V8','R8inner','R8log','R1inner']
def features(E):
    R=stats(E)
    n=E.shape[1]
    b=n//4
    y=E[:,b:n-b]
    gap=np.diff(y,axis=1)
    r=np.minimum(gap[:,1:],gap[:,:-1])/np.maximum(gap[:,1:],gap[:,:-1])
    extra=[R[:,0]**2]+[(r<=x).mean(1) for x in [.1,.25,.5,.75,.9]]
    # Centered, nonoverlapping windows of 48 gaps, no polynomial unfolding.
    k=gap.shape[1]//48
    j=(gap.shape[1]-48*k)//2
    g=gap[:,j:j+48*k].reshape(len(gap),k,48)
    a=g/g.mean(2,keepdims=True)-1
    extra+=[(a[:,:,:-h]*a[:,:,h:]).mean((1,2)) for h in [1,8]]
    S=np.cumsum(np.pad(a,((0,0),(0,0),(1,0))),axis=2)
    extra+=[((S[:,:,8:]-S[:,:,:-8])**2).mean((1,2))]
    inner=stats(y)
    extra+=[inner[:,3],np.log(R[:,3]),inner[:,0]]
    return np.column_stack([R,*extra])
def bracket(A,B):
    d=A[:,0]-B[:,0]
    assert d.min()>0
    p=(TARGET-B[:,0])/d
    V=p[:,None]*A+(1-p[:,None])*B
    V[:,5]=(V[:,5]-V[:,0]**2)**.5
    inner=(TARGET-B[:,-1])/(A[:,-1]-B[:,-1])
    V[:,14]=inner*A[:,14]+(1-inner)*B[:,14]
    return np.column_stack([V,p,inner])
def resample(Z,B,rng):
    return np.vstack([Z.mean(0),*(Z[rng.integers(len(Z),size=(min(32,B-i),len(Z)))].mean(1) for i in range(0,B,32))])
def interval(x):
    return '/'.join('%.6f'%v for v in [x[0],*np.quantile(x[1:],[.025,.975])])
def work(L,m,B=3000):
    keys=sorted(k for k in data if k.startswith(m+'_'+str(L)+'_'))
    assert len(keys)==2
    A,Z=[data[k] for k in keys]
    # central calibration mixtures, bootstrap complete disorder samples
    rng=np.random.default_rng(71044+ord(m)*L)
    est=bracket(resample(A,B,rng),resample(Z,B,rng))
    print(keys,A.shape,'r',A[:,0].mean(),Z[:,0].mean(),'p',interval(est[:,-2]),'out',np.mean((est[:,-2]<0)|(est[:,-2]>1)))
    print('matched',' '.join(f'{n}={v:.7g}'for n,v in zip(names,est[0])))
    print('inner p',interval(est[:,-1]))
    return est
if __name__=='__main__':
    if '--raw' in sys.argv:
        data={}
        for f in sorted(Path('raw').glob('*.npz')):
            E=np.load(f)['E']
            data[f.stem]=features(E)
        if len(data)==18:np.savez_compressed('observations.npz',**data)
    else:data=dict(np.load('observations.npz'))
    for L in [10,12,14]:
        if sum('_'+str(L)+'_' in k for k in data)<6:continue
        est={m:work(L,m) for m in 'HFQ'}
        for a,b in [('H','F'),('H','Q'),('F','Q')]:
            D=est[a]-est[b]
            print(L,a+'-'+b,' '.join(names[j]+'='+interval(D[:,j]) for j in [3,4,5,6,7,8,9,10,11,12,13,14]))
            print('R8_99',np.quantile(D[1:,3],[.005,.995]),'max CDF bound',np.max(abs(D[0,6:11]))+np.quantile(np.max(abs(D[1:,6:11]-D[0,6:11]),axis=1),.95))
