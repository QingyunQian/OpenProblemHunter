# SPDX-License-Identifier: Apache-2.0
"""Monotone e-value inversion for the return experiment."""
import math
import numpy as np
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import memory as m

def endpoint(Y):
    # Find b on a grid of step 1e-5 with product(1+b-Y_i) >= 4000.
    z=np.array(Y,dtype=float)/m.SCALE
    lo,hi=0,100000
    while hi>lo+1:
        j=(lo+hi)//2
        if np.log1p(j/100000-z).sum()>=math.log(4000):hi=j
        else:lo=j
    # Only need a verified upper endpoint. Test it with integer arithmetic.
    def tree(a):
        if len(a)<32:return math.prod(a)
        mid=len(a)//2
        return tree(a[:mid])*tree(a[mid:])
    s=m.SCALE
    assert s%100000==0
    assert tree([s+hi*(s//100000)-q for q in Y])>=4000*s**len(Y)
    return hi

def verify(full=False):
    data=(m.base/'draws.bin').read_bytes()
    assert len(data)==m.M*m.WIDTH
    bits=[data[i*m.WIDTH:(i+1)*m.WIDTH] for i in range(m.M)]
    lags=[m.lag(v) for v in bits]
    assert max(lags)<m.T and min(lags)>=0
    cert=np.loadtxt(m.base/'cert2.dat',dtype=object,skiprows=1)
    bounds={(int(a[0]),int(a[1])):int(a[9]) for a in cert}
    out=[]
    for n in (42,126):
        for k in (280,290):
            t=np.loadtxt(m.base/('return%d-%d.dat'%(n,k)),dtype=np.int64)
            assert t.shape==(m.M,2) and np.array_equal(t[:,0],lags)
            y=list(map(int,t[:,1]))
            assert min(y)>=0 and max(y)<=m.SCALE
            sample=range(m.M) if full else [0,1,2,int(np.argmax(lags)),m.M-1]
            for i in sample:
                assert m.score(bits[i],n,k)<=y[i]
            h=endpoint(y)
            # q = ceil(1e8*sqrt(4*b)) / 1e8, adding one unit at exact endpoints too
            upper=(math.isqrt(4*h*10**11)+1+200000)**2
            lower=bounds[n,k]**2
            out.append(dict(N=n,K=k,mean_upper_score=sum(y)/m.M/m.SCALE,
                 full_upper=y.count(m.SCALE),b=h/100000,classical_upper=upper/10**16,
                 quantum_lower=lower/10**20,strict=int(upper*10000<lower)))
    return out

def show(rows):
    print("Memory comparison | N K observed mean upper b classicalUpper quantumLower separated")
    for a in rows:
        print(a['N'],a['K'],*['%.7f'%a[j] for j in ('mean_upper_score','b','classical_upper','quantum_lower')],a['strict'])

if __name__=='__main__':
    show(verify('--full' in sys.argv))
