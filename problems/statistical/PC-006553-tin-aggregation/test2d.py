'''Count-pooled diameters, orientation and bond controls, scale comparisons.'''
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.optimize import brentq
rng=np.random.default_rng(526553)
for L in (64,128,256):
    a=np.arange(L*L).reshape(L,L)
    source=np.tile(a.ravel(),3)
    target=np.concatenate([np.roll(a,d,axis=(0,1)).ravel() for d in [(1,0),(0,1),(1,-1)]])
    for orient in [0,1]:
        vals=[]
        for _ in range(48):
            if orient:
                s=rng.integers(0,2,L*L)
                active=s[source]==s[target]
            else: active=rng.random(3*L*L)<.5
            G=coo_matrix((np.ones(active.sum()),(source[active],target[active])),shape=(L*L,L*L))
            m,idx=connected_components(G,directed=False)
            sizes=np.bincount(idx)
            assert sizes.sum()==L*L and m==len(sizes)
            y=np.log(sizes)/2.
            vals.append([m,sizes.max()/L**2,y.sum(),y@y,(sizes>4).sum(),(sizes>16).sum()])
        vals=np.array(vals)
        def stats(V):
            m,g,h,w,t,u=V.mean(0)
            return np.array([m,g,np.sqrt(w/m-(h/m)**2),t/m,u/m])
        loo=np.array([stats(np.delete(vals,i,axis=0)) for i in range(len(vals))])
        print(L,'orientation' if orient else 'independent bonds','number,largest grain fraction,sd(log X),area>4,area>16')
        print(stats(vals),'SE',np.sqrt(len(vals)-1)*loo.std(0))
r=np.arange(1,200)
pm=.5**r
print('one-cycle row log sd and tails',np.sqrt(pm@np.log(r)**2-(pm@np.log(r))**2)/2,.5**4,.5**16)
# Align medians using the reported electroplated whisker diameter scale.
scale=1.27
ratios=np.array([1.5,2.,2.5])
print('median multiples',ratios)
print('row continuum log sd, survival',np.pi/np.sqrt(24),2**(-ratios**2))
for sd in [.38,np.sqrt(.38)]:
    print('lognormal log sd, survival',sd,ndtr(-np.log(ratios)/sd))
for alpha in [.10,.15]:
    median=np.log(scale/.05)
    def I(b,y=0.,p=0):
        return quad(lambda t:t**p*np.exp(-(t-b)**2/(4*alpha*t)),y,np.inf,epsabs=1e-11)[0]
    b=brentq(lambda b:I(b,median)/I(b)-.5,0.,median)
    norm=I(b)
    var=I(b,p=2)/norm-(I(b,p=1)/norm)**2
    print('modified alpha b log sd survival',alpha,b,np.sqrt(var),[I(b,median+np.log(r))/norm for r in ratios])
