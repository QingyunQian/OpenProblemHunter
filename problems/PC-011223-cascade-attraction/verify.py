import numpy as np
from pathlib import Path
from itertools import product
from collections import defaultdict
import re
groups=defaultdict(list)
for f in sorted(Path("data").glob("*.txt")):
    key=f.stem.rsplit('-',1)[0]
    a=np.loadtxt(f)
    assert np.isfinite(a).all() and a.shape[1]==80
    assert np.max(abs(a[:,16:].sum(1)-1))<1.e-10
    groups[key].append(a)
assert len(groups)==8 and all(len(v)==12 for v in groups.values())
Q=np.array(list(product([.5,1.5],repeat=8)))
def average(rows):
    w=rows[:,5]
    m=(w@rows[:,16:]/w.sum()).reshape(8,8)
    c=w@rows[:,7:16]/w.sum()
    return m,c
def memory(m):
    p=m.sum(0)
    futures=Q@m
    futures/=futures.sum(1,keepdims=True)
    r=futures-p
    scores=np.sum(abs(r),1)/2
    i=scores.argmax()
    return scores[i],i,r[i]>0
def evaluate(rows):
    m,c=average(rows)
    p=m.sum(0)
    r,i,ev=memory(m)
    left,right=np.array_split(rows,2)
    _,i,ev=memory(average(left)[0])
    b,_=average(right)
    conditional=Q[i]@b
    valid=conditional[ev].sum()/conditional.sum()-b[:,ev].sum()
    return np.r_[r,valid,p,c]
def measure(a,j):
    rows=a[:,j-6,:]
    y=evaluate(rows)
    jack=np.stack([evaluate(np.delete(rows,i,axis=0)) for i in range(12)])
    err=np.sqrt(11/12*((jack-jack.mean(0))**2).sum(0))
    return y,err
def compare(a,j,b,k):
    def contrast(x,y):
        z=evaluate(x)-evaluate(y)
        return np.r_[abs(z[2:10]).sum()/2,max(abs(z[10:])),z[0],z[14]]
    x=a[:,j-6,:]
    y=b[:,k-6,:]
    vals=contrast(x,y)
    rng=np.random.default_rng(22123+j+k)
    # Typical discrepancies of the two empirical laws across two independent halves.
    noise=[]
    for i in range(200):
        pi=rng.permutation(len(x))
        noise.append(contrast(x[pi[:6]],x[pi[6:]])[:2])
    print('compare',j,k,'TV grid memoryDiff cdf0Diff',*np.round(vals,6),'split6median',*np.round(np.median(noise,0),6))
ref=np.array(groups['N20-e15-D10-h14'])
for key in sorted(groups):
    a=np.array(groups[key])
    print(key,'max step',round(a[:,:,3].max(),6),'imbalance',round(a[:,0,4].mean(),6),'negative',round(a[:,:,6].max(),7))
    n=a.shape[1]+8
    for j in [6,7,8,9,10,11,12,13,14,15,16,17]:
        if j>n-3:continue
        y,e=measure(a,j)
        print(j,'TV tilt, jackSE, held tilt, CDF0, SE, P000',*np.round([y[0],e[0],y[1],y[14],e[14],y[2]],6))
    for j in (8,10,12,14,16):
        if j<=n-3:compare(a,j,ref,j)
print('within N20, e15, unit relative sink, h14')
for j in range(7,18):
    compare(ref,6,ref,j)
print('interior contrasts')
for j in [10,11,12,13,14,15,16,17]:compare(ref,9,ref,j)
# Independent finite-window check of the fixed product laws, density tilt,
# and exact finite clock telescoping. Sample under a fixed product law.
x=np.array([.7,.9])
a=x.mean()
mu=np.array([.5,.5])
past=x*mu/a
grid=list(product(range(2),repeat=6))
f=lambda s: .5+(s[0]==s[1])
p=lambda s: past[s[0]]*past[s[1]]*np.prod(mu[list(s[2:])])
for nshift in [1,2,3]:
    num=np.zeros(2)
    den=0.
    for s0 in grid:
        w=p(s0)*f(s0)*np.prod(x[list(s0[2:2+nshift])])
        num[s0[2+nshift]]+=w
        den+=w
    assert np.allclose(num/den,mu)
    assert abs(den-a**nshift*(past@past+.5))<1.e-12
print('tilt and clock checks passed')
