# SPDX-License-Identifier: Apache-2.0
"""Lower bounds from finite averages. See classical_limit.md."""
from pathlib import Path
import math
import subprocess
import io
import numpy as np
import reduce_data as r

Ns=[42,54,70,90,98,126]
Js=[17,19,21,22,24]
def load(k,w,jmax,M):
    rows=[]
    for i in (0,1):
        path=Path('limits/%d-%d-%d-%d.dat'%(k,w,jmax,i))
        head=path.open().readline().split()
        seed=8725860000000000+k*1000000000+w*100000+jmax*100+i
        assert head[0]=='#' and list(map(int,head[1:]))==[k,w,M//2,jmax,seed]
        a=np.loadtxt(path,ndmin=2)
        assert len(a)==M//2 and np.isfinite(a).all()
        rows.append(a)
    return np.vstack(rows)

def unpack(d,jmax):
    M=len(d)
    assert d.shape==(M,4+7*sum(j<=jmax for j in Js))
    component,valid,exponent,shift=d[:,:4].T
    assert np.isin(component,[42,126]).all() and np.isin(valid,[0,1]).all()
    assert (exponent>=0).all()
    assert ((shift>=0)&(shift<2**jmax)&(shift==shift.astype(int))).all()
    old=np.zeros((M,7))
    for i,j in enumerate(Js):
        if j>jmax:return
        t=2**j
        v=d[:,4+7*i:11+7*i].copy()
        v[:,1:]*=t
        assert (v>=old-1e-9).all() and (v<=t).all()
        assert np.equal(v[:,0],v[:,0].astype(int)).all()
        assert np.all(v[valid==0]==0) and np.all(np.diff(v[:,1:],axis=1)<=2e-10)
        yield j,v[:,0]/t,v[:,1:]/t
        old=v

def weights(d,n):
    # Exact upper bound 2 for each importance weight.
    z=n-42
    assert n**168*z**z*(84-z)**(84-z)<=42**168*9**z*84**84
    u=d[:,2]
    w=2*(n/42)**2*np.exp(-(n-42)*u)/(1+9*np.exp(-84*u))
    assert w.min()>=0 and w.max()<=2+1e-14
    return w*d[:,1]

def gain(a,b,c,s):
    # [L(a,b) - L(0,b)] / a. L is concave. Avoid cancellation at small a.
    assert a.min()>0 and b.min()>=0 and b.max()<=1
    t2=s*s
    d=t2*np.maximum(0,1-b/c)
    q=np.minimum(c,(2*s*np.sqrt(a*b)-t2+d)/a)
    g=np.where(a*c*c<=t2*b,c,q)
    assert g.min()>=-2e-12 and g.max()<=c
    return g.clip(0,c)

def tables(k,w,upper,external=None):
    M=8192 if w==48 else 4096
    jmax=24 if w==48 else 22
    if external is None:
        d=load(k,w,jmax,M)
        uniform=load(k,w,15,16*M)
    else:d,uniform=external
    assert uniform.shape==(16*len(d),1)
    f=uniform[:,0]/2**15
    assert f.min()>=0 and f.max()<=1 and (uniform==uniform.astype(int)).all()
    out=[]
    for j,b,x in unpack(d,jmax):
        c,s=(.16,.64) if j<=21 else (.19,.68)
        u=np.maximum(0,1-f/c)
        cost=s*s*u.mean()
        hi=s*s*r.binary(u.mean(),len(u),1024)[1]
        for col,n in enumerate(Ns):
            ratio=weights(d,n)
            factor=math.exp(64*math.pi*n*2.**(-w)) if w else 1.
            a=4*n*n*factor*((1+1e-7)*x[:,col]+math.exp(-54))
            val=ratio*gain(a,b,c,s)
            assert val.min()>=0 and val.max()<=2*c+1e-13
            lo=2*c*r.binary(val.mean()/(2*c),len(d),1024)[0]
            se=math.hypot(val.std(ddof=1)/len(d)**.5,s*s*u.std(ddof=1)/len(u)**.5)
            out.append(dict(K=k,N=n,bits=w,log2T=j,packet=len(d),uniform=len(u),
                  c=c,s=s,gain=val.mean(),cost=cost,point=val.mean()-cost,SE=se,
                  gain_lo=lo,cost_hi=hi,lower=lo-hi,Qupper=upper[n,k],margin=lo-hi-upper[n,k]))
    return out

def all_limits():
    upper={(int(v[0]),int(v[1])):int(v[8])/1e10 for v in np.loadtxt('cert2.dat',dtype=object,skiprows=1)}
    out=[row for k in r.Ks for w in [48,35,0] for row in tables(k,w,upper)]
    assert len(out)==156 and 2*len(out)<=1024
    return out

def show(rows):
    print("Long-time comparison | K N Qupper L48(24) L48(22) L35(22) Lfloat(22)")
    for k in r.Ks:
        for n in Ns:
            subset={(a['bits'],a['log2T']):a for a in rows if a['K']==k and a['N']==n}
            v=subset[48,24]
            print(k,n,'%.7f'%v['Qupper'],*['%.6f'%subset[h]['lower'] for h in [(48,24),(48,22),(35,22),(0,22)]])
    print('Minimum margin at 48 bits (24) %.7f'%min(x['margin'] for x in rows if x['log2T']==24))

def test():
    def grab(w,m,j):
        return np.loadtxt(io.StringIO(subprocess.check_output(['./mean','290',str(w),str(m),str(j),'529234'],text=True)),ndmin=2)
    for w in [0,35,48]:
        d=grab(w,2,22)
        u=grab(w,32,15)
        t=tables(290,w,{(n,290):0 for n in Ns},(d,u)) if w!=48 else list(unpack(d,22))
        assert len(t)==(4 if w==48 else 24)
    rng=np.random.default_rng(15837)
    for c,s in ((.16,.64),(.19,.68)):
        a=np.exp(rng.uniform(-15,10,(1000,57)))
        b=rng.uniform(0,1,a.shape)
        b[b<.06]=0
        cost=s*s*np.maximum(0,1-b/c)
        y=a*gain(a,b,c,s)-cost
        assert (y<=a*b+1e-10).all()
        assert (y.mean(axis=1)<=a.mean(axis=1)*b.mean(axis=1)+1e-10).all()
        assert (gain(a*1.35,b,c,s)<=gain(a,b,c,s)+1e-12).all()
    print("Cell permutations, reverse iteration and lower-bound kernel passed.")
if __name__=='__main__':
    a=all_limits()
    show(a)
    r.save('limits',a)
