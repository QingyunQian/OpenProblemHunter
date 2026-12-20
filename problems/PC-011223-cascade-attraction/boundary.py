"""Clock multiplier response. Base and validation batches have distinct seed lists."""
import numpy as np
from pathlib import Path
rng=np.random.default_rng(231222)
def get(n,e,d):
    folder='data' if d==10 or (n,e)==(20,15) else 'sinks'
    files=sorted(Path(folder).glob(f'N{n}-e{e}-D{d}-h14-*.txt'))
    assert len(files)==12
    a=np.array([np.loadtxt(f) for f in files])
    z=a[:,:,5]
    y=np.vstack([z.mean(0),z[rng.integers(12,size=(4000,12))].mean(1)])
    return np.diff(np.log(y),axis=1)
for n,e in [(20,15),(17,15),(20,5)]:
    base=get(n,e,10)
    for d in [7,15]:
        a=get(n,e,d)-base
        for i in range(a.shape[1]):
            j=i+6
            if j<n-9:continue
            predict=-.5*np.log(d/10)*(-.5)**(n-j-1)
            print(n,e,d,'j',j,'distance',n-j,'pred obs low high',*np.round([predict,a[0,i],*np.quantile(a[1:,i],[.025,.975])],7))
# algebra test on independent nonconstant transfer factors
for N in (17,20):
    ell=.25
    g=rng.normal(size=N)
    D=.7
    L=np.zeros(N)
    for i in range(N):
        L[i]=ell/3-(-.5)**(N-1-i)*(np.log(D)+g[-1])/3-sum((-.5)**k*g[k+i]/2 for k in range(N-i-1))
    assert np.max(np.abs(2*L[:-1]+L[1:]+g[:-1]-ell))<1e-12
    assert abs(3*L[-1]+np.log(D)+g[-1]-ell)<1e-12
print('flux recurrence verified')
