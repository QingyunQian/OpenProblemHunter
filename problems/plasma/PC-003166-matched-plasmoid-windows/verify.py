"""PC-3166. Width likelihood bounds from reported summaries, with matched population tests."""
from math import log,exp,expm1
import numpy as np
from scipy.optimize import minimize_scalar,brentq
from scipy.stats import binom
from numpy.polynomial.legendre import leggauss

# Instruments. Width in Mm, (n, minimum, maximum).
windows=[(36,2.,10.),(24,30.,150.),(17,320.,750.)]

def group(n,a,b,mean,median,tol,blocks):
    # Auxiliary interval boxes are sorted by rank, including the median pair.
    lo=np.concatenate([np.full(k,x,float) for k,x,y in blocks])
    hi=np.concatenate([np.full(k,y,float) for k,x,y in blocks])
    assert len(lo)==len(hi)==n
    hi[:(n+1)//2]=np.minimum(hi[:(n+1)//2],median+tol)
    lo[n//2:]=np.maximum(lo[n//2:],median-tol)
    assert np.all(lo<=hi) and np.all(np.diff(hi)>=0) and np.all(np.diff(lo)>=0)
    t0=max((mean-tol)*n,lo.sum())
    t1=min((mean+tol)*n,hi.sum())
    if t0>t1:return None
    # Extreme log sums with these relaxed constraints at opposite total endpoints.
    low=lo.copy()
    for i in reversed(range(n)):
        low[i]+=max(0.,min(hi[i]-low[i],t0-low.sum()))
    high=np.clip(brentq(lambda v:np.clip(v,lo,hi).sum()-t1,a,b),lo,hi)
    assert abs(low.sum()-t0)+abs(high.sum()-t1)<1e-7
    return np.array([t0,t1,np.log(low).sum(),np.log(high).sum()])

def solar(tol=1):
    up=group(16,4,8,5.65,5.28,.005*tol,[(10,4,6),(6,6,8)])
    # Allow any split of the remaining six downward events between both outer bins.
    down=[group(20,2,10,5.92,5.65,.005*tol,[(i,2,4),(14,4,6),(6-i,6,10)]) for i in range(7)]
    down=np.array([v for v in down if v is not None])
    aia=up+np.array([down[:,0].min(),down[:,1].max(),down[:,2].min(),down[:,3].max()])
    kc=group(24,30,150,64,54,.5*tol,[(24,30,150)])
    la=group(17,320,750,510,456,.5*tol,[(17,320,750)])
    return np.array([aia,kc,la])

def lp(a,b,p):
    z=1-p
    if z==0:return log(log(b/a))
    return z*log(a)+log(expm1(z*log(b/a))/z)

def le(a,b,q):
    if q==0:return log(b-a)
    return -a*q+log(-expm1(-q*(b-a))/q)

def maximize(fn):
    # Search on a sufficiently broad interval, check that the slope is negative at its end.
    cap=100.
    assert fn(cap)<fn(.999*cap)
    r=minimize_scalar(lambda t:-fn(t),bounds=(0,cap),method='bounded',options={'xatol':1.e-12})
    assert r.success
    if -r.fun<=fn(0):return 0.,fn(0.)
    return r.x,-r.fun

def fits(box,window):
    t0,t1,l0,l1=box
    A=lambda p: sum(n*lp(a,b,p) for n,a,b in window)
    E=lambda q: sum(n*le(a,b,q) for n,a,b in window)
    p0,best=maximize(lambda p:-l0*p-A(p))
    p1,worst=maximize(lambda p:-l1*p-A(p))
    q0,ebest=maximize(lambda q:-t0*q-E(q))
    q1,eworst=maximize(lambda q:-t1*q-E(q))
    return np.array([p1,p0,q1,q0,worst-ebest,best-eworst])

def tests():
    print('p lower upper, lambda lower upper per Mm, logL(power)-logL(exp) outer bounds')
    for tol in (0,1):
        v=solar(tol)
        print('rounding on',tol)
        for j,name in enumerate(('AIA','KCor','C2')):
            print(name,*np.round(fits(v[j],[windows[j]]),5))
        print('incorrectly pooled',*np.round(fits(v.sum(0),[(77,2,750)]),5))
        print('conditional, common dimensional parameters',*np.round(fits(v.sum(0),windows),5))
        print('conditional, separate parameters',*np.round(np.sum([fits(v[j],[windows[j]])[4:] for j in range(3)],0),5))
        # Normalize to [1,5] before imposing common shape on AIA and KCor.
        v=v[:2].copy()
        for j,(n,a,b) in enumerate(windows[:2]):
            v[j,:2]/=a
            v[j,2:]-=n*log(a)
        print('matched AIA and KCor',*np.round(fits(v.sum(0),[(60,1.,5.)]),5))
    p=1.12
    mass=sum(exp(lp(a,b,p)-lp(2.,750.,p)) for n,a,b in windows)
    print('gap mass, iid probability no points in fixed gaps',1-mass,mass**77)
    print('AIA iid central-count tail upper bound under any decreasing law',binom.sf(23,36,.5))
    for f in [lp,le]:
        prob=lambda t:exp(f(4,6,t)-f(2,10,t))
        slope,best=maximize(prob)
        print('max center mass and tail for family',slope,best,binom.sf(23,36,best))

def mechanism():
    n,w=leggauss(240)
    x=3+2*n
    def trial(di,wc,alpha=1.5,selection=lambda x:np.ones_like(x)):
        U=2*w*(x+di)**(-alpha)*np.exp(-(x-1)/wc)*selection(x)
        U/=U.sum()
        T=U@x
        L=U@np.log(x)
        return fits([T,T,L,L],[(1,1.,5.)])[[0,2,4]]
    print('ion turnover, escape cutoff, power exponent, exp rate, expected log score difference per event')
    for di,wc in ((.01,100.),(.1,10.),(1.,10.),(10.,10.),(.1,1.),(10.,1.)):
        print(di,wc,*np.round(trial(di,wc),7))
    print('same latent law, extra exponential rejection')
    print(*np.round(trial(.01,100.,selection=lambda x:np.exp(-2*(x-1))),7))
    print('exact thinning transform feasible')
    a=1.12
    q=.65
    r=x**a*np.exp(-q*x)
    m=np.clip(a/q,1.,5.)
    e=r/(m**a*np.exp(-q*m))
    assert np.all((e>0)&(e<=1))
    assert np.ptp(x**(-a)*e/np.exp(-q*x))<1.e-12
    print('retention extrema over quadrature',e.min(),e.max())


def witnesses():
    def arr(*parts):return np.concatenate([np.full(n,x,float) for n,x in parts])
    up=arr((1,4),(6,5),(2,5.28),(1,5.8),(5,6.408),(1,8))
    down=arr((1,2.5),(6,5.3),(2,5.5),(2,5.65),(4,5.85),(3,6.8),(1,8.5),(1,9.5))
    assert sum((up>=4)&(up<6))==10 and sum((down>=4)&(down<6))==14
    a=np.r_[up,down]
    k1=arr((1,30),(12,54),(10,70.8),(1,150))
    k2=arr((11,30),(7,54),(1,78),(5,150))
    z1=arr((1,320),(8,456),(7,(8670-320-8*456-750)/7),(1,750))
    z2=arr((8,320),(2,456),(1,698),(6,750))
    def box(x): return np.repeat([x.sum(),np.log(x).sum()],2)
    for k,z in ((k1,z1),(k2,z2)):
        for x,b,c in [(up,5.65,5.28),(down,5.92,5.65),(k,64,54),(z,510,456)]:
            assert abs(x.mean()-b)+abs(float(np.median(x))-c)<1.e-8
        bw=box(np.r_[a,k,z])
        mw=box(np.r_[a/2,k/30])
        print('synthetic compatible samples: unconditioned, matched, per-instrument scores')
        print(*np.round([fits(bw,[(77,2,750)])[4],fits(mw,[(60,1,5)])[4],
                         *[fits(box(x),[wd])[4] for x,wd in zip((a,k,z),windows)]],5))


def magnetosphere():
    # Figure 15c. Counts in 500 km bins for radius proxy, starting at 3000 km.
    from scipy.special import exprel
    import sys
    raw=np.array([53,60,40,45,39,38,26,32,26,22,23,21,18,14,12,14,10,7,
                  9,6,5,3,2,4,5,3,3,4,1,1,2,2,1])
    if len(sys.argv)>1:
        from jcount import read
        assert np.array_equal(read(sys.argv[1]),raw)
    for j in (6,7):
        c=raw[j-6:5*j-6]
        x=np.arange(j,5*j+1,dtype=float)/j
        def mass(p):
            z=1-np.asarray(p)[...,None]
            def m(a,b):
                w=np.log(b/a)
                return z*np.log(a)+np.log(w*exprel(z*w))
            return m(x[:-1],x[1:])-m(1.,5.)
        def me(q):
            return np.array([le(a,b,q)-le(1.,5.,q) for a,b in zip(x[:-1],x[1:])])
        p,Lp=maximize(lambda p:float(mass(p)@c))
        q,Le=maximize(lambda q:float(me(q)@c))
        print('FTE window thousand km, N, p, normalized rate, grouped logLR',
              j/2,5*j/2,c.sum(),*np.round([p,q,Lp-Le],7))
        # Pointwise count uncertainty of one event in every bin.
        # Fix the reference exponential Q. Upper-bound logL_P - maximized logL_E.
        grid=np.linspace(0,15,30001)
        d=mass(grid)-me(q)
        upper=np.max(d@c+np.sum(abs(d),axis=1))
        lip=np.log(5.)*sum(c+1)
        tail=sum(c+1)/14-np.log(x[:-1])@(c-1)
        print('adversarial score upper, derivative upper beyond p=15',
              upper+lip*(grid[1]-grid[0])/2,tail)
        assert tail<0

if __name__=='__main__':
    tests()
    magnetosphere()
    witnesses()
    mechanism()
