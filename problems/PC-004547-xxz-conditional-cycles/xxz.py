"""Run with one BLAS thread. numpy 2.4, scipy 1.17"""
import numpy as np, scipy.linalg as la, math
from itertools import combinations
import sys
L=int(sys.argv[1])
basis=[sum(1<<i for i in c) for c in combinations(range(L),L//2)]
D=len(basis)
ix={x:i for i,x in enumerate(basis)}
spin=np.array([[((s>>j)&1)-.5 for j in range(L)] for s in basis])
H0=np.zeros((D,D))
for i,s in enumerate(basis):
    for j in range(L-1):
        if spin[i,j]!=spin[i,j+1]:H0[i,ix[s^(3<<j)]]=.5
diag=(spin[:,:-1]*spin[:,1:]).sum(1)
slow=spin@np.cos(np.pi*(np.arange(L)+.5)/L)
local=spin[:,0]
ops=[slow,local]
mid=np.arange(D//4,3*D//4)
tau=np.geomspace(.002,.6,240)
tm=np.geomspace(.2,700,120)
# grid for time correlation via direct summation of a fine linear histogram
wgrid=(np.arange(24000)+.5)*.001
ct=np.cos(tm[:,None]*wgrid[None,:])
def sample(W,rng):
    H=H0.copy()
    H.flat[::D+1]=diag+spin@rng.uniform(-W,W,L)
    E,U=la.eigh(H,driver='evd',check_finite=False,overwrite_a=True)
    centers=E[mid]
    gaps=np.diff(centers)
    delta=gaps.mean()
    ratio=np.mean(np.minimum(gaps[:-1],gaps[1:])/np.maximum(gaps[:-1],gaps[1:]))
    # Raw central spectrum. Smooth Gaussian taper and connected subtraction.
    x=(E-np.median(E))/delta
    weight=np.exp(-.5*(x/(D/12))**2)
    sff=np.exp((-2j*np.pi)*tau[:,None]*x[None,:])@weight/np.linalg.norm(weight)
    out=dict(delta=delta,ratio=ratio,sff=sff,tau=tau,tm=tm)
    diff=np.abs(centers[:,None]-E)
    assert diff.max()<24
    idx=(diff.ravel()*1000).astype(int)
    y=np.abs(centers[:,None]-centers)
    label=np.floor(y/delta).astype(int)
    np.fill_diagonal(label,100000)
    for a,op in enumerate(ops):
        A=U[:,mid].T@(op[:,None]*U)
        P=A**2
        wd=np.bincount(idx,weights=P.ravel(),minlength=24000)
        diagP=sum(P[np.arange(len(mid)),mid])
        wd[0]-=diagP
        out['p'+str(a)]=diagP/P.sum()
        out['C'+str(a)]=(ct@wd+diagP)/P.sum()
        num=np.bincount(label.ravel(),weights=P[:,mid].ravel())[:150]
        den=np.bincount(label.ravel())[:150]
        out['e'+str(a)]=num
        out['n'+str(a)]=den
        # Sign-randomization test in contiguous spectral blocks.
        cs=[]
        for k in [4,8,16,32,64]:
            if k>len(mid):cs.append(np.nan);continue
            X=np.array([A[z:z+k,mid[z:z+k]]for z in range(0,len(mid)-k+1,k)])
            ii=np.arange(k)
            X[:,ii,ii]=0
            row=(X*X).sum(axis=2)
            repeated=2*(row*row).sum()-(X**4).sum()
            cs.append(((X@X)**2).sum()/repeated-1.)
        out['z'+str(a)]=cs
    return out
for W in [.7,1.4,2.4,3.4]:
    seed=4547000+100*L+round(10*W)
    rng=np.random.default_rng(seed)
    files=[sample(W,rng)for _ in range({8:256,10:160,12:100}[L])]
    file='L%dW%d.npz'%(L,round(W*10))
    np.savez_compressed(file,**{k:np.array([d[k]for d in files])for k in files[0]})
    print(file,np.mean([d['ratio']for d in files]),flush=True)
