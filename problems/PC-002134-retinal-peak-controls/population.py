"""Run with Python 3, numpy, scipy, h5py and OPENBLAS_NUM_THREADS=1."""
import sys, hashlib, urllib.request
from pathlib import Path
import numpy as np
import h5py
from scipy.optimize import minimize
from scipy.special import logsumexp
IDS=(117,118,12,127,208,21,222,271,286,291,308,31)
BASE="https://raw.githubusercontent.com/retinal-information-processing-lab/encoding_surprise/6e3dac158be782f00ee1c81a7b657115e444e9d3/data/original_exp/spike_times/"
path=Path(sys.argv[1])
M=[]
H=hashlib.sha256()
for j in IDS:
    file=path/f"{j}.h5"
    if not file.exists():
        urllib.request.urlretrieve(BASE+f"cell_{j}.h5",file)
    H.update(file.read_bytes())
    with h5py.File(file) as f:
        S=f["stimulus"][:]
        if M:
            assert np.array_equal(S,stim)
        stim=S
        ts=stim[1]
        sp=f["spikes"][:].ravel()
        M.append(np.histogram(sp,bins=ts)[0]>0)
print("input digest",H.hexdigest())
X=np.array(M).T.astype(float)
# valid intervals 7,...,29998. Retain histories of up to 8 frames
z=np.arange(7,len(X))
X=X[z]
print("shape",*X.shape,"counts",*X.sum(0).astype(int))
def strata(h):
    key=(z//1500)*(1<<h)
    for l in range(h):
        key+=stim[0,z-l].astype(int)<<l
    p=np.argsort(key,kind='stable')
    return np.split(p,np.flatnonzero(np.diff(key[p]))+1)
def score(x,groups):
    t=v=0.
    for g in groups:
        a=len(g)
        if a<2:continue
        u=x[g]
        y=u-u.mean(0)
        s=(y*y).sum(0)
        t+=(y.sum(1)@y.sum(1)-s.sum())/2
        v+=(s.sum()**2-s@s)/(2*(a-1))
    return t/len(x),t/np.sqrt(v)
def shuffle(x,g,rng):
    out=x.copy()
    for a in g:
        for i in range(x.shape[1]):
            out[a,i]=x[rng.permutation(a),i]
    return out
def analysis(x,report):
    k=x.shape[1]
    b=1<<np.arange(k)
    ids=(x@b).astype(int)
    states=((np.arange(2**k)[:,None]&b)>0).astype(float)
    i,j=np.triu_indices(k,1)
    F=np.column_stack((states,states[:,i]*states[:,j]))
    def fit(ix):
        target=np.bincount(ids[ix],minlength=len(F))@F/len(ix)
        def fun(a):
            u=F@a
            l=logsumexp(u)
            return l-target@a+5e-5*(a@a),np.exp(u-l)@F-target+1e-4*a
        res=minimize(fun,np.zeros(F.shape[1]),method="L-BFGS-B",jac=True,
                     options=dict(gtol=1e-9,ftol=1e-14,maxiter=3000))
        assert np.max(np.abs(res.jac))<1e-6
        return F@res.x
    u=fit(np.arange(len(x)))
    def heat(t):
        w=t*u
        p=np.exp(w-logsumexp(w))
        return (p@((w-p@w)**2))/k
    grid=np.arange(1,401)/100.
    h=np.array([heat(t) for t in grid])
    a=np.flatnonzero(z<15000)
    a2=np.flatnonzero(z<4500)
    def cv(ix):
        q=fit(ix)
        w=(X[len(a):,:k]@b).astype(int)
        return (q[w].mean()-logsumexp(q))/np.log(2)
    out=(grid[h.argmax()],h.max(),heat(1.),cv(a),cv(a2))
    if report:print(k,report,' '.join(f'{r:.5f}' for r in out))
    return out
for k in (4,8,12):
    x=X[:,:k]
    for h in (0,2,4,6,8):
        t,zscore=score(x,strata(h))
        print(k,h,'%.6f %.3f'%(t,zscore))
    g=strata(6)
    analysis(x,'data')
    for j in range(3):
        analysis(shuffle(x,g,np.random.default_rng(2134+j)),'null'+str(j))
