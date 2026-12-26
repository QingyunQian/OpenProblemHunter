# SPDX-License-Identifier: Apache-2.0
"""Randium clock test. The first part needs no saved data."""
import math
from pathlib import Path
import itertools
import numpy as np
from scipy.special import ndtr, log_ndtr
from scipy.integrate import quad

B = .75

def accepted(mu,sigma):
    return ndtr(-mu/sigma)+np.exp(-B*mu+(B*sigma)**2/2+log_ndtr(mu/sigma-B*sigma))

def check_geometry():
    N=9
    site=list(itertools.product(range(N), repeat=2))
    edge={tuple(sorted((a,((a[0]+i)%N,(a[1]+j)%N))))
          for a in site for i,j in ((1,0),(0,1))}
    def exchange(state,x,y):
        p=state.copy()
        p[x],p[y]=p[y],p[x]
        return p
    def interactions(state):
        return {tuple(sorted((state[i],state[j]))) for i,j in edge}
    xy=((3,3),(4,3))
    s=exchange(dict(zip(site,site)),*xy)
    assert len(edge-interactions(s))==6
    counts=[]
    for u,v in sorted(edge):
        if (u,v)==xy or not set(xy).intersection((u,v)):
            continue
        t=exchange(s,u,v)
        assert len(interactions(s)-interactions(t))==6
        counts.append(len(edge-interactions(t)))
    assert sorted(counts)==[8]*4+[9]*2

def exact(x):
    s=math.sqrt(12.)
    a=accepted(6*x,s)
    def avg(d):
        # Conditional on D1. d=0 is an exact reversal.
        r=(d-12)/12
        def integrand(z):
            u=6*x+s*z
            v=(d-6)*x+r*s*z
            factor=(math.exp(-B*max(-u,0)) if d==0 else
                    accepted(v,s*math.sqrt(1-r*r)))
            return math.exp(-.5*z*z-B*max(u,0))*factor/math.sqrt(2*math.pi)
        p=-6*x/s
        return sum(quad(integrand,l,h,epsabs=1.e-13,epsrel=1.e-12)[0]
                   for l,h in [(-np.inf,p),(p,np.inf)])
    c=2*avg(0)+avg(9)+2*avg(8)
    assert c>0 and c<=5 and a>0
    return 2*a, c

def physical(curve,p,stride=1):
    # Piecewise linear inverse of the empirical equilibrium mean.
    qs=np.minimum.accumulate(curve[::stride])
    mask=np.r_[True,np.diff(qs)<0]
    t=np.arange(len(qs))*stride/16
    assert p.min()>=qs[-1] and p.max()<=1.
    return np.interp(p,qs[mask][::-1],t[mask][::-1])

def defects(ref,table,stride=1):
    a,b,c=physical(ref,table,stride).T
    return (c-a-b)/(a+b)

def experiments(L):
    data={i:[] for i in [75,35,65,85,115]}
    for line in Path('C%d.txt'%L).read_text().splitlines():
        w=np.fromstring(line,dtype=int,sep=' ')
        ell,beta,index=map(int,w[:3])
        assert ell==L and index==len(data[beta]) and len(w)==(516 if beta==75 else 30)
        assert np.min(w[3:])>=0 and max(w[3:])<=L*L
        data[beta].append(w[3:]/float(L*L))
    assert all(len(rows)==600 for rows in data.values())
    eq=np.array(data[75])
    assert np.all(eq[:,0]==1.)
    gen=np.random.default_rng(88700+L)
    # Resample whole trajectories. A single equilibrium resample is
    # used for every jump in the same bootstrap replicate.
    def boot():
        return gen.multinomial(600,np.full(600,1/600),size=500)/600
    refs=boot()@eq
    ref=eq.mean(axis=0)
    print('L',L,'eq(.5,2,6,12,32)',ref[[8,32,96,192,512]].round(5))
    for x in (35,65,85,115):
        v=np.array(data[x])
        q=v.mean(axis=0).reshape(9,3)
        d=defects(ref,q)
        dd=defects(ref,q,2)
        samples=np.array([defects(y,z.reshape(9,3)) for y,z in zip(refs,boot()@v)])
        err=np.std(samples,axis=0,ddof=1)
        print('beta_i %.2f max grid change %.4f'%(x/100,np.max(np.abs(d-dd))))
        for j,(t,h) in enumerate(itertools.product((0,1,4),(.5,2,6))):
            print('%d %3.1f %.5f %.5f %.5f %+.5f %.5f'%(t,h,*q[j],d[j],err[j]))

if __name__=='__main__':
    check_geometry()
    A,C=exact(B)
    assert abs(A-4*ndtr(-math.sqrt(3)*B))<1.e-12
    print('Initial beta, A, H, H/A^2, H-H_eq(A/A_eq)^2')
    for x in (.35,.65,.75,.85,1.15):
        a,c=exact(x)
        print('%.2f %.8f %.8f %.8f %+.8f'%(x,a,c,c/a**2,c-C*(a/A)**2))
    print('s, h, Q01, Q12, Q02, relative nonadditivity, bootstrap se')
    for L in [12,24]:
        experiments(L)
