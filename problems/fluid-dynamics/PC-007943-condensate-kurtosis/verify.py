"""Recreate increment statistics and paired trajectory bootstraps.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
from math import comb
from hashlib import sha256
import sys
import numpy as np
from extract import D,labels,powers,cases

def stats(m,sign=-1,ind=False):
    # Raw moments of Y + sign*X, with optional independence of X,Y
    def M(i,j):
        return m[...,powers.index((i,j))]
    def raw(k):
        return sum(comb(k,i)*sign**i*(M(i,0)*M(0,k-i) if ind else M(i,k-i))
                   for i in range(k+1))
    z=raw(1)
    v=raw(2)-z*z
    c=raw(4)-4*z*raw(3)+6*z*z*raw(2)-3*z**4-3*v*v
    return v,c/(v*v)

def effect(K):
    # K has axes (...,separation,component)
    d=K[...,:3,:].mean(-2)-K[...,3:,:].mean(-2)
    return np.stack((d[...,0],d[...,1],d[...,1]-d[...,0]),axis=-1)

def short(x):
    return ' '.join('%.3f'%r for r in x)
def index(k):
    return labels.index(k)

def report(n,m):
    sample=m.mean(axis=0)
    print(n,len(m),'fields')
    f=stats(sample[:,index('full')])
    split=stats(sample[:,index('split')],1)
    assert np.allclose(f,split,atol=2e-12,rtol=0)
    for nm in ('full','sol','pot','vortex','free','perm','ind'):
        t=sample[:,index('vortex' if nm=='ind' else nm)]
        V,K=stats(t,ind=(nm=='ind'))
        print('%7s R %.3f L '%(nm,(V[:,1]/V[:,0]).mean())+short(K[:,0])+
              ' T '+short(K[:,1])+'   dL dT H '+short(effect(K)))
        if nm in ('full','sol','vortex'):
            print('   variance L '+short(V[:,0])+' T '+short(V[:,1]))
    # Moment contribution of the endpoint correlation at fixed denominator
    u=sample[:,index('vortex')]
    V,K=stats(u)
    W,J=stats(u,ind=True)
    print('   marginal fourth cumulants / true variance^2')
    print('   L '+short((J*(W/V)**2)[:,0])+' T '+short((J*(W/V)**2)[:,1]))
    print('   joint remainder / true variance^2')
    print('   L '+short((K-J*(W/V)**2)[:,0])+' T '+short((K-J*(W/V)**2)[:,1]))

def shapes(name,y):
    scale=y[:,0].mean()
    print('shape %-13s mean L %.3f | short T, long T, H / mean L: '%(name,scale)
          +short([y[:3,1].mean()/scale,y[3:,1].mean()/scale,effect(y)[2]/scale]))

def independent(path):
    # Solve the isolated-vortex geometry at the tracer points, with no grid interpolation.
    import csv
    data={}
    with (path/'winding.csv').open() as f:
        for case,seed,x,y,s in list(csv.reader(f))[1:]:
            if case in ('ramp','smooth') and int(seed)<12:
                data.setdefault((case,int(seed)),[]).append((complex(float(x),float(y)),int(s)))
    assert len(data)==24
    pairs=[]
    for (case,seed),records in data.items():
        rng=np.random.default_rng(51721+seed)
        p,q=zip(*records)
        p=np.asarray(p)[:,None]
        img=21.8**2/p.conj()
        q=np.array(q)[:,None]
        row=[]
        for d in D:
            e=np.exp(1j*rng.uniform(0,2*np.pi,10500))
            m=rng.uniform(-19,19,len(e))+1j*rng.uniform(-19,19,len(e))
            ok=(abs(m+.5*d*e)<=19)&(abs(m-.5*d*e)<=19)
            m=m[ok]
            e=e[ok]
            a=(m-p)*e.conj()
            b=(m-img)*e.conj()
            def local(z):
                return z/np.maximum(abs(z)**2,9.)
            direct=.7307j*q*(local(a+.5*d)-local(a-.5*d))
            correction=-.7307j*q*(local(b+.5*d)-local(b-.5*d))
            total=(direct+correction).sum(0)
            bridge=abs(a.real)<.5*d
            def summarize(z,w):
                w2=w*w
                return [w.mean(),w2.mean(),(w*w2).mean(),(w2*w2).mean(),
                        (z**4).sum()/len(w),(z[bridge]**4).sum()/len(w)]
            row.append([summarize(direct.real,total.real),summarize(direct.imag,total.imag)])
        pairs.append(row)
    a,b,c,d,v,g=np.array(pairs).mean(0).transpose(2,0,1)
    K=(d-4*a*c+6*a*a*b-3*a**4)/(b-a*a)**2-3.
    print('direct winding K L '+short(K[:,0])+' T '+short(K[:,1]))
    print('individual bridge shares L '+short((g/v)[:,0])+' T '+short((g/v)[:,1]))
    print('individual bridge fourth weights x 1000 L '+short(1000*g[:,0])+' T '+short(1000*g[:,1]))
    return K

def run(path):
    inp=path/'moments.npz'
    print('moments.npz',sha256(inp.read_bytes()).hexdigest())
    print('separations',short(D))
    raw=np.load(inp)
    for n,(_,_,num) in cases.items():
        m=raw[n]
        assert m.shape==(num,6,7,2,15) and np.all(np.isfinite(m))
        assert np.allclose(m[...,0],1.)
        report(n,m)
    # Equal variant weighting within each seed. Treat common seeds as blocks.
    paired=.5*(raw['ramp'][:12]+raw['smooth'])
    report('paired soft',paired)
    ids=np.random.default_rng(853).integers(0,12,(4000,12))
    for nm in ('vortex','sol','full','free','perm','ind'):
        m=paired[:,:,index('vortex' if nm=='ind' else nm)]
        _,K=stats(m[ids].mean(1),ind=(nm=='ind'))
        ci=np.quantile(effect(K),[.025,.975],axis=0)
        print('bootstrap %-7s dL dT H 2.5%% '%nm+short(ci[0])+' 97.5% '+short(ci[1]))
    # Keep ramp and smooth paired. The overlapping subsets are diagnostics.
    from itertools import combinations
    subsets=np.array(list(combinations(range(12),6)))
    m=paired[:,:,index('vortex')]
    assert len(subsets)==924
    for name,ix in [('six-seed subsets',subsets),('bootstrap',ids)]:
        averaged=m[ix].mean(1)
        h=effect(stats(averaged)[1])[...,2]
        hi=effect(stats(averaged,ind=True)[1])[...,2]
        for label,z in [('H',h),('H minus independent',h-hi)]:
            print(name,label,'nonpositive',np.count_nonzero(z<=0),'of',len(z),
                  'min p025 median p975 max',short(np.quantile(z,[0,.025,.5,.975,1.])))
    direct=independent(path)
    base=paired.mean(0)
    V,K=stats(base[:,index('vortex')])
    assert np.max(abs(direct-K))<.13
    # Visual readings, axes in Figs. 3c (large-amplitude series) and 4c,
    # Zhao et al., arXiv:2408.04715v2, to about 0.1 and 0.03.
    obs=np.array([[3.4,3.8,2.4,2.8,2.5,3.4],[4.2,5.3,4.8,1.3,2.1,2.2]]).T
    ref=np.array([[.72,.74,.76,.78,.78,.78],[.84,.74,.65,.53,.40,.30]]).T
    shapes('Figure 3c',obs)
    shapes('Figure 4c',ref)
    shapes('winding',K)
    shapes('direct',direct)
    shapes('solenoidal',stats(base[:,index('sol')])[1])
    shapes('independent',stats(base[:,index('vortex')],ind=True)[1])
    print('PASS. Joint moments reproduce both full-field variances and kurtoses.')

def compression_sweep(path):
    """Use all mixed moments of the paired soft-drive ensemble."""
    raw=np.load(path/'moments.npz')
    pair=(raw['ramp'][:12]+raw['smooth'])/2
    m=pair.mean(0)[:,index('split')]
    def scaled(alpha):
        f=np.array([alpha**j for i,j in powers])
        v,k=stats(m*f,sign=1)
        return v,k
    for a in [0.,.05,.1,.15,.2,.25,.30,.4,.5,.75,1.]:
        v,k=scaled(a)
        print('potential scale',a,'variance ratio %.4f'%np.mean(v[:,1]/v[:,0]),
              'L min/max %.4f %.4f'%(k[:,0].min(),k[:,0].max()),
              'T min/max %.4f %.4f'%(k[:,1].min(),k[:,1].max()),
              'dL dT H',short(effect(k)))
    from numpy.polynomial import Polynomial as P
    for h in range(len(D)):
        z=m[h,0]
        a,b,c,d=[P([comb(k,j)*z[powers.index((k-j,j))] for j in range(k+1)]) for k in (1,2,3,4)]
        v=b-a*a
        w=d-4*a*c+6*a*a*b-3*a**4-3*v*v
        roots=lambda p:[r.real for r in p.roots() if abs(r.imag)<1.e-8 and 0<=r.real<=1.]
        assert not roots(v) and v(0)>0
        for t in [0.,.1,.5,1.]:
            assert abs(scaled(t)[1][h,0]-w(t)/v(t)**2)<1.e-10
        print("L sign changes at %.5f"%D[h],roots(w))

if __name__=='__main__':
    compression_sweep(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent)
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent)
