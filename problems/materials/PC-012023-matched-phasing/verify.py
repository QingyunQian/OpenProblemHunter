"""Grid maximum likelihood phasing, Python 3 + NumPy. Use a single BLAS thread."""
import itertools as it
import numpy as np
rng=np.random.default_rng(1202307)
L=5
g=np.array(list(it.product(range(L),repeat=3)),dtype=np.int16)
def num(x):
    return (x%L)@np.array([25,5,1],np.int16)
def unor(x):
    return np.minimum(num(x),num(-x))
ids=np.unique(unor(g))
lookup=np.searchsorted(ids,unor(g))
abc=np.array(list(it.combinations(range(1,125),3)),dtype=np.int16)
all4=np.column_stack([np.zeros(len(abc),np.int16),abc])
target=np.array([[0,0,0],[0,1,1],[1,0,1],[1,1,0]],dtype=np.int16)
def pat(a):
    return np.sort(np.stack([lookup[num(a[:,i]-a[:,j])] for i,j in it.combinations(range(4),2)],axis=1),axis=1)
p=pat(g[all4])
t=pat(target[None])[0]
hit=np.all(p==t,axis=1)
equiv={tuple(sorted(num(s*(target-x)))) for s in [-1,1] for x in target}
assert set(map(tuple,all4[hit]))==equiv
p=np.unique(p[~hit],axis=0)
print("anchored, equivalent, competitor patterns",len(abc),len(equiv),len(p))
C=2*np.cos(2*np.pi*((g[ids]@g[ids].T)%L)/L)
truth=4+C[t].sum(0)
direct=abs(np.exp(2j*np.pi*(target@g[ids].T)/L).sum(0))**2
assert np.max(abs(direct-truth))<1e-11
diff=4+C[p].sum(1)-truth
assert np.min(np.linalg.norm(diff,axis=1))>1
sq=diff**2
# Fold only for scoring, noise and masking are on the full set of reflections.
trials=240
levels=np.array([.5,1.,2.,4.])
for R in [3,5,8]:
    h=np.array([u for u in it.product(range(-R,R+1),repeat=3)
                if (0,0,0)<u and sum(k*k for k in u)<=R*R])
    d=np.sum(h*h,axis=1)
    code=lookup[num(h)]
    y=truth[code]
    print("R, resolution A, reflections",R,7.8/R,len(y))
    for c in [.2,.5,.8]:
        # True double cone. Split ties at the rim by integer index.
        pos=np.lexsort((np.arange(len(h)),np.round(h[:,2]**2/d,12)))
        M=int(np.floor(c*len(h)+.5))
        cone=np.zeros(len(h),bool)
        cone[pos[:M]]=True
        assert max(d[cone])==R*R
        counts={k:int(cone[d==k].sum()) for k in np.unique(d)}
        mask=np.zeros((2,trials,len(h)),bool)
        mask[0]=cone
        for k,keep in counts.items():
            ii=np.flatnonzero(d==k)
            keys=rng.random((trials,len(ii)))
            mask[1][:,ii]=np.argsort(np.argsort(keys,axis=1),axis=1)<keep
        assert np.all(mask.sum(2)==sum(counts.values()))
        assert all(np.all(mask[:,:,d==k].sum(2)==v) for k,v in counts.items())
        # Matched full-lattice standardized noises, including for all SNRs.
        e=rng.normal(size=(1,trials,len(h)))
        scale=np.sqrt((mask*y**2).sum(2)/sum(counts.values()))
        count=np.array([np.bincount(code,weights=m,minlength=len(ids)) for m in mask.reshape(-1,len(h))])
        eps=np.array([np.bincount(code,weights=m,minlength=len(ids))
                      for m in (e*mask*scale[:,:,None]).reshape(-1,len(h))])
        # Loss(competitor)-loss(target), after division by the positive noise scale.
        gap=np.full((len(levels),2*trials),np.inf)
        for j in range(0,len(p),2048):
            a=sq[j:j+2048]@count.T
            b=2*diff[j:j+2048]@eps.T
            for k,s in enumerate(levels):
                gap[k]=np.minimum(gap[k],(a*s-b).min(axis=0))
        assert not np.any((np.abs(gap)>1e-8)&(np.abs(gap)<1e-6))
        win=(gap>1e-8).reshape(len(levels),2,trials)
        assert (np.diff(win.astype(int),axis=0)>=0).all()
        dif=win[:,0].astype(int)-win[:,1].astype(int)
        print("kept",sum(counts.values()),"of",len(h),"cone / spread / paired SE (pp) by increasing SNR")
        print(' | '.join('%d %d %.2f'%(u,v,se) for (u,v),se in
                         zip(win.sum(2),100*dif.std(1,ddof=1)/np.sqrt(trials))),flush=True)
