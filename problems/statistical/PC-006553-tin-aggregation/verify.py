import numpy as np
rng=np.random.default_rng(6553)
N=8193
B=16000
for varying in (False,True):
    b=np.full(B,N-1)
    U=np.ones(B)
    w=np.zeros(B)
    for i in range(1,10):
        c=rng.choice([.4,.6],B) if varying else .5
        U*=c
        old=b
        b=rng.binomial(b,c)
        n=b+1
        mu=(N-1)*(.5**i)
        v=mu+(N-1)*(N-2)*((.26 if varying else .25)**i)-mu**2
        assert abs(n.mean()-mu-1)<6*np.sqrt(v/B)
        assert abs(n.var()/v-1)<.12
        w=np.log(old+1)-np.log(n)
        if i in (2,4,6,8,9):
            k_an=(1+(N-1)*(.5**(i-1)))/(1+mu)
            k_sim=(old+1).mean()/n.mean()
            print(int(varying),i,'k analytic and sim, beta analytic and sim, var log count, var log step',k_an,k_sim,mu/np.sqrt(v),((old-b).mean()/b.std()),np.log(n).var(),w.var())
# Full rows simulated from original boundaries, pool left-started runs.
from scipy.special import ndtri
for i in (2,4,6,8):
    p=.5**i
    hist=[]
    for _ in range(96):
        keep=np.ones(N-1,bool)
        for _ in range(i):keep &= rng.random(N-1)<.5
        hist.extend(np.diff(np.r_[0,np.where(keep)[0]+1,N]))
    l=np.array(hist)
    assert min(l)>0 and sum(l)==N*96
    def surv(m): return ((N-m-1)*p+1)*(1-p)**m/(1+(N-1)*p) if m<N else 0
    pm=np.array([surv(m-1)-surv(m) for m in range(1,N+1)])
    assert abs(pm.sum()-1)<1e-10
    x=.5*np.log(np.arange(1,N+1))
    a=x@pm
    s=np.sqrt((x-a)**2@pm)
    from math import erfc,sqrt,log
    print(i,'exact log sd, observed',s,np.log(l).std()/2)
    for m in (int(2/p),int(4/p),int(6/p)):
        tail=surv(m)
        obs=(l>m).mean()
        print('area threshold',m,'exact, measured, matched lognormal',tail,obs,.5*erfc((.5*log(m)-a)/(sqrt(2)*s)))
        assert abs(tail-obs)<.015
