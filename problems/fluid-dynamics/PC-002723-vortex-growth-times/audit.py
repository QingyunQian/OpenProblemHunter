"""Test one-clock scaling and check crystal order on finite squares.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np,sys,hashlib
from pathlib import Path
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('curves.npz')
print('sha256',hashlib.sha256(path.read_bytes()).hexdigest())
D=np.load(path)
drives=np.array([.76,.79,.82,.85])
def series(group,e,n):
    data=np.stack([D[group+format(e,'.2f')[1:]+'-'+str(k)] for k in range(101,101+n)])
    assert np.isfinite(data).all() and data.shape==(n,1601,10)
    assert np.max(abs(data[:,:,0]-np.arange(1601)/4))<1e-6
    assert np.max(abs(data[:,0,2]-.0001))<1e-8
    return data
T=np.arange(1601)/4
def cross(y,q):
    k=np.flatnonzero(y>=q)
    if not len(k):return np.nan
    i=k[0]
    if not i:return 0.
    return T[i-1]+.25*(q-y[i-1])/(y[i]-y[i-1])
def sustained(y,cond,length=80):
    where=np.flatnonzero(np.convolve((y>=cond).astype(int),np.ones(length,int),'valid')>=length)
    return T[where[0]] if len(where) else np.nan
def curves(a):
    e=a[:,:,1].mean(0)
    return e/e[-200:].mean()
def clocks(y):
    return np.array([cross(y,.4),cross(y,.6),cross(y,.9),sustained(y,.4),sustained(y,.9)])

sets=[series('m',e,10) for e in drives[:3]]
starts=np.array([[sustained((a[:,9]>=.60)&(a[:,7]>=10)&(a[:,8]>=.95),1) for a in A] for A in sets])
def rms(Y,s):
    t=T[T<=228]
    ratio=s/s.mean()
    if 228*max(ratio)>400:return np.nan
    y=np.stack([np.interp(t*r,T,q) for r,q in zip(ratio,Y)])
    return np.mean(y.var(0))**.5
Y=[curves(A) for A in sets]
print('common',rms(Y,np.ones(3)))
for q in (.4,.6,.8,.9):
    v=np.array([cross(y,q) for y in Y])
    print(q,v,rms(Y,v))
x=np.log(drives[:3])
w=(x-x.mean())/sum((x-x.mean())**2)
med=np.median(starts,axis=1)
print('starts',starts,'median',med,'slope',w@np.log(med),'rms',rms(Y,med))
rng=np.random.default_rng(2723)
for paired in (True,False):
    out=[]
    for _ in range(2000):
        ii=np.broadcast_to(rng.integers(10,size=(1 if paired else 3,10)),(3,10))
        e=np.median(np.take_along_axis(starts,ii,axis=1),axis=1)
        y=[curves(a[i]) for a,i in zip(sets,ii)]
        a=rms(y,e)
        out.append([w@np.log(e),a-rms(y,np.ones(3))])
    print('paired',paired,'finite counts',np.isfinite(out).sum(0),'10/50/90',np.nanquantile(out,[.1,.5,.9],axis=0))
