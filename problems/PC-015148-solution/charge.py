# SPDX-License-Identifier: Apache-2.0
"""Check charge curvature, the mode form factor and the cavity units."""
from functools import lru_cache
from itertools import combinations
from collections import defaultdict
from math import factorial,fsum,sqrt,cos,exp,pi
import numpy as np

def fourth(M,R,s,w):
    # Landau energy scale E=1. Fix the electron number in each copy.
    # Fermions are ordered by level, then by copy.
    def bit(n,j):
        return 1<<((R+n)*M+j)
    levels=range(-R,R+1)
    @lru_cache(None)
    def energy(z):
        return fsum(sqrt(n) for j in range(M) for n in range(1,R+1)
                    for flag in (z&bit(n,j),not (z&bit(-n,j))) if flag)
    def hops(z,h):
        for n in levels:
            for m in levels:
                if abs(m)-abs(n)!=h:continue
                u=n if h==1 else m
                value=1. if u==0 else (1. if u>0 else -1.)/sqrt(2.)
                for j in range(M):
                    a,b=bit(n,j),bit(m,j)
                    if not (z&a) or z&b:continue
                    x=z^a
                    parity=((x&(a-1)).bit_count()+(x&(b-1)).bit_count())%2
                    yield x|b,(-1 if parity else 1)*value
    def step(v):
        out=defaultdict(float)
        for (z,p),value in v.items():
            for delta in (-1,1):
                if p+delta<0:continue
                for y,d in hops(z,delta*s):
                    out[y,p+delta]+=sqrt(max(p,p+delta))*d*value
        return out
    def coefficient(chosen):
        f=(1<<(M*R))-1+sum(bit(0,j) for j in chosen)
        g=(f,0)
        first=step({g:1.})
        inv={a:v/(energy(a[0])+a[1]*w) for a,v in first.items()}
        second=-fsum(first[a]*inv[a] for a in first)
        twice=step(inv)
        assert abs(twice.pop(g,0.)+second)<1e-12
        linked=-fsum(v*v/(energy(z)+p*w) for (z,p),v in twice.items() if v)
        folded=-second*fsum(t*t for t in inv.values())
        return second,linked+folded
    vec=[]
    for k in range(M+1):
        v=[coefficient(c) for c in combinations(range(M),k)]
        assert np.max(np.ptp(v,axis=0))<1e-11
        vec.append(v[0])
    z=np.diff(vec,n=2,axis=0)
    assert max(abs(z[:,0]))<1e-12
    pred=(w-1.)/(1+w)**3
    err=max(abs(z[:,1]-pred))
    assert err<2e-11
    return err

def form(z,sign,r,w=1.):
    return exp(-z)*fsum((sign*z)**j/factorial(j)/(w+sqrt(j+1)) for j in range(r))

def profile():
    # Direct Hermite wavefunction overlaps by Gauss--Hermite quadrature
    x,wt=np.polynomial.hermite.hermgauss(160)
    w=.42
    worst=0.
    for z in (.0001,.12,1.5,3.7):
        for u in (.2,1.):
            r=48
            a=form(z,1,r,w)
            b=form(z,-1,r,w)
            assert 0<b<=exp(-z)/(1+w)
            vals=[]
            poly=np.polynomial.hermite.hermvander(x,r-1)
            norm=np.array([sqrt(2**j*factorial(j)) for j in range(r)])
            for phase in np.linspace(0,2*pi,65):
                f=1+u*np.cos(phase+sqrt(2*z)*x)
                amps=(wt*f)@poly/norm/sqrt(pi)
                val=np.sum(amps**2/(w+np.sqrt(np.arange(1,r+1))))
                ref=(1+2*u*exp(-z/2)*cos(phase))/(1+w)+u*u*(a+b*cos(2*phase))/2
                worst=max(worst,abs(val-ref))
                vals.append(val)
            worst=max(worst,abs(np.ptp(vals)-4*u*exp(-z/2)/(1+w)))
    assert worst<1e-11
    return worst

def practical():
    e,h,B=1.602176634e-19,6.62607015e-34,.2
    vf,freq=1.e6,.42e12
    l=sqrt(h/(2*pi*e*B))
    E=sqrt(2)*vf*h/(2*pi*l*e)*1000
    w=h*freq/e*1000
    S=5000*h/(e*B)
    g0=1.35e-4/sqrt(S)*vf/(2*pi*freq)*1000
    print('PCC illustration | area um^2, E_vac V/m, g meV, collective meV')
    print('%.5f %.6f %.9f %.6f'%(S*1.e12,1.35e-4/sqrt(S),g0,100*g0))
    for g in [.001,g0]:
        a=2/(w+E)-.5/(w+(sqrt(2)-1)*E)-10000/(w+E)
        b=-1/(w+E)+.5/(w+(sqrt(2)+1)*E)+10000/(E-w)
        print('g, mu+, bright A+, bright B+, charge curvature, orbital width (u=0.2, Ql=1) in meV')
        print('%.9f %.7g %.7g %.7g %.7g %.7g'%(g,-g*g/(E+w),g*g*a,g*g*b,
                g**4*(w-E)/(E*(w+E)**3),4*.2*exp(-.25)*g*g/(E+w)))

def run():
    errs=[fourth(M,R,s,w) for M,R in [(2,1),(3,3),(4,2),(4,4)] for s in (-1,1)
          for w in (.11,.43,1.,1.55,4.)]
    print('Fourth-order spectra:',len(errs),'sets, both helicities, all charges and copy subsets, errors < 2e-11')
    profile()
    print('520 Hermite overlap and 8 bandwidth checks pass at tolerance 1e-11')
    practical()

if __name__=='__main__':run()
