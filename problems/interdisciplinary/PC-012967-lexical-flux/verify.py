import numpy as np
rng=np.random.default_rng(12967)
N=100000
K=100
runs=96
S=[]
for it in range(runs):
    # b=2, g=1, label IDs in original rank order.
    a=np.sort(1/rng.random(N)-1)[::-1]
    first=np.exp(rng.exponential(size=N)/2)
    remaining=1-(1+a)*(first-1)
    stay=remaining<=0
    c=a+1
    idx=np.flatnonzero(~stay)
    while len(idx):
        c[idx]=remaining[idx]
        remaining[idx]-=np.expm1(rng.exponential(size=len(idx))/2)
        idx=idx[remaining[idx]>0]
    order=np.argsort(-c)
    ids=np.where(stay,np.arange(N),-1)[order]
    assert (np.diff(ids[ids>=0])>0).all()
    l=K
    while l<N:
        m=min(N-l,max(2,(l+1)//10))
        rng.shuffle(ids[l:l+m])
        l+=m
    loss=K-((ids[:K]<K)&(ids[:K]>=0)).sum()
    assert loss==(1-stay[:K]).sum()
    cut=[99,999,9999]
    r=(1+a[cut])/(1+a[cut[-1]])
    r2=(1+c[order[cut]])/(1+c[order[cut[-1]]])
    S.append([loss,stay.mean(),*r,*r2])
s=np.array(S)
print('mean head exits and bound',s[:,0].mean(),K*(K+1)/(N+1))
print('survival probability (exact 1/2)',s[:,1].mean())
print('median rank ratios before/after',np.median(s[:,2:],axis=0))
assert abs(s[:,1].mean()-.5)<.002
assert np.allclose(np.median(s[:,2:],axis=0),[100,10,1]*2,rtol=.06)
