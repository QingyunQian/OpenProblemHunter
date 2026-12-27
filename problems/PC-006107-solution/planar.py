# SPDX-License-Identifier: Apache-2.0
"""Free-particle model. Test geometry on labelled, shuffled continuum configurations."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre
from numpy.linalg import eigvalsh,svd
from math import exp,log
a,b,w,v,r,R,kappa,K,E=32.,8.,1.,1.,4.,8.,1.,.25,.075
rng=np.random.default_rng(606107)

def reduce(x,A):
    return (x+A/2)%A-A/2
def pair_energy(pts,M):
    i,j=np.triu_indices(len(pts),1)
    x,y=abs((pts[i]-pts[j]).T)
    x=abs(reduce(x,M*a))
    if (abs(reduce(y,b))>v).any():return np.inf
    t=abs(reduce(x,a))
    same=y<=v
    if ((t[same]>w)|(x[same]<=w)).any():return np.inf
    near=abs(y-b)<=v
    if (near&(t>r)&(t<R)).any():return np.inf
    u=same&(abs(x-a)<=w)
    m=near&(x<=r)
    return K*y[u]@y[u]+kappa*x[m]@x[m]-E*m.sum()

def test(trials=800):
    yes=no=0
    for it in range(trials):
        M=int(rng.integers(4,12))
        N=int(rng.integers(2,8))
        u=rng.uniform(0,v,(N,M))
        z=rng.uniform(0,w,(N,M))
        z-=z.min(1,keepdims=True)
        mx=z.max(1)
        d=rng.uniform(-a/2,a/2,N-1)
        if it%2==0:
            is_on=rng.integers(0,2,N-1)
            d=np.where(is_on,rng.uniform(-r+w,r-w,N-1),
                       rng.choice([-1,1],N-1)*rng.uniform(R+w,a/2,N-1))
        s=np.r_[0.,d.cumsum()]+rng.uniform(0,a)
        X=(s[:,None]+a*np.arange(M)+z)%(M*a)
        Y=np.arange(N)[:,None]*b+u
        P=np.stack([X,Y],axis=2).reshape(-1,2)
        e=pair_energy(rng.permutation(P),M)
        act=(-r+mx[:-1]<=d)&(d<=r-mx[1:])
        free=(d>=R+mx[:-1])|(d<=-R-mx[1:])
        assert np.isfinite(e)==(act|free).all()
        if not np.isfinite(e):
            no+=1
            continue
        yes+=1
        pred=K*np.sum((u-np.roll(u,1,axis=1))**2)
        pred+=np.sum(-E+kappa*(d[:,None]+np.diff(z,axis=0))[act]**2)
        assert abs(pred-e)<1.e-9
        ss=np.mod(Y.ravel(),b)
        assert np.ptp(ss)<v
        # Test the local shear invariance without slot labels.
        if np.all(free):
            j=rng.integers(N)
            P[j*M:(j+1)*M,0]+=1.e-7
            assert abs(pair_energy(P,M)-e)<1.e-8
        # Collocating a pair violates the exclusion.
        P[1]=P[0]
        assert np.isinf(pair_energy(P,M))
    assert yes>300 and no>100
    print('direct pair sums vs fluctuation coordinates: allowed',yes,'forbidden',no)

def T(beta,order,shift=0.):
    z,weight=roots_legendre(order)
    x=w*z/2
    return np.outer(weight,weight)**.5/2*np.exp(-beta*kappa*(shift+x[None,:]-x[:,None])**2)
def pressure(beta,order):
    return E*beta+log(eigvalsh(T(beta,order))[-1])

def main():
    test()
    vals=[]
    for order in (24,48,96):
        H=lambda z:pressure(z,order)
        root=brentq(H,1.,100.)
        vals.append(root)
        m=T(root,order)
        lam=eigvalsh(m)[-1]
        vec=np.sqrt(roots_legendre(order)[1]/2)
        j=vec@m@vec/lam
        h=1.e-4
        slope=(H(root+h)-H(root-h))/(2*h)
        assert 0<j<1 and slope>0
        print('free rows',order,'beta_c, j, latent heat, entropy jump',
              *['%.9f'%x for x in (root,j,slope,root*slope)])
    assert np.ptp(vals)<1.e-8
    for s in (0.,.05,.2,.5,1.,4.):
        m=T(root,48,s)
        q=svd(m,compute_uv=False)[0]/lam
        assert abs(q-1.)<1.e-11 if s==0 else q<1.
        print('offset %.2f, singular ratio %.9f'%(s,q))
    # Limiting inactive phase increment characteristic function.
    p=1.-2*(R+w)/a
    for n in (8,16,32,64):
        k=np.arange(1,10001)
        freq=2*np.pi*k/a
        phase=np.sinc(p*k)**n
        assert n%2==0
        # Even powers at end twist zero, bound on omitted second derivative from |sinc|<=1/(pi p k).
        tail=2*(2*np.pi/a)**2*(np.pi*p)**(-n)*10000.**(3-n)/(n-3)
        d=2*np.sum(phase*freq**2)/(1+2*phase.sum())
        print('n increments',n,'limiting-chain -log curvature %.6g, tail %.2g'%(d,tail))
        assert tail<1.e-18
    print('uniform horizontal fluctuation: spacing variance %.9f'%(w*w/6))

if __name__=='__main__':main()
