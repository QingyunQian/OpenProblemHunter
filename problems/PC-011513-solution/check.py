# SPDX-License-Identifier: Apache-2.0
"""Truncated stationary chain and a Poisson-equation boundary error estimate."""
import numpy as np
from scipy.special import expit
from scipy.sparse import coo_matrix, bmat, csc_matrix
from scipy.sparse.linalg import spsolve

def mode(D,ga,N,E=1.,moving=True):
    f=lambda x:expit(-x)
    bose=lambda x:1. if x==0 else x/np.expm1(x)
    p0,m0=3*bose(1.),3*bose(-1.)
    A=D if moving else 0.
    pp,mp=.5*bose(1-A),.5*bose(A-1)
    i=np.arange(2*N+2)
    n,x=divmod(i,2)
    full=np.zeros((len(i),8))
    r,c,v=[],[],[]
    def add(rate,target,column,sign):
        full[:,column]+=rate*sign
        keep=(target>=0)&(target<len(i))
        r.extend(i[keep]);c.extend(target[keep]);v.extend(rate[keep])
    for b,z in [(p0,0),(pp,1)]:add(b*(n+1),i+2,z,1.)
    for b,z in [(m0,0),(mp,1)]:add(b*n,i-2,z,-1.)
    for cost,amp,z in [(E,1.,2),(E-D,.3,3)]:
        add(np.where(x==0,f(cost),f(-cost))*amp,i+1-2*x,z,1-2*x)
    for sign,z in [(-1,4),(1,5)]:
        cost=E+sign-D
        dn=sign*(1-2*x)
        add(ga*(n+(dn>0))*np.where(x==0,f(cost),f(-cost)),
            i+1-2*x+2*dn,z,1-2*x)
    full[:,6]=n
    full[:,7]=x
    q=coo_matrix((v,(r,c)),shape=(len(i),len(i))).tocsc()
    q.setdiag(-np.asarray(q.sum(axis=1)).ravel())
    one=csc_matrix(np.ones((len(i),1)))
    L=bmat([[q,one],[one.T,None]],format='csc')
    u=spsolve(L,np.vstack((full,np.zeros((1,8)))))
    h,mean=u[:-1],u[-1]
    assert np.max(abs(q @ h+mean-full))<1.e-7
    amax=p0+pp+ga*max(f(E+1-D),f(-E+1+D))
    bmin=m0+mp+ga*min(f(E-1-D),f(-E-1+D))
    z=amax/bmin
    assert z<1
    # Infinite drift of each observable at the truncation wall is retained.
    wall=(N+1)*amax*z**N*abs(h[-1]-h[-2])
    intercept=abs(full[:2]-mean).max(axis=0)
    slope=abs(full[2:4]-full[:2]).max(axis=0)
    tail=z**(N+1)/(1-z)*(intercept+(N+1+z/(1-z))*slope)
    assert abs(mean[2:6].sum())<1.e-9
    assert abs(mean[0]+mean[1]-mean[4]+mean[5])<1.e-9
    heat=-mean[0]-(1-A)*mean[1]-E*mean[2]-(E-D)*mean[3]-(E-D-1)*mean[4]-(E-D+1)*mean[5]
    assert abs(heat-A*mean[1]-D*mean[3:6].sum())<1.e-8
    return mean,max(wall+tail)
def state(v,ga,N,moving=True):
    p,ep=mode(v,ga,N,moving=moving)
    m,em=mode(-v,ga,N,moving=moving)
    return p,m,ep+em
for ga in (0.,.004,.04,.4):
    print("assisted coefficient",ga)
    print("v direct assisted ratio powers: generator direct sideband | source fractions | bath heat fraction | n+ n-")
    err=drift=0.
    for v in (.001,.01,.1,.5,1.,1.5):
        p,m,e=state(v,ga,100)
        r,s,_=state(v,ga,180)
        err=max(err,e)
        drift=max(drift,max(abs(p-r)),max(abs(m-s)))
        J=p+m
        D=v*(p-m)
        d=J[3];a=J[4]+J[5]
        W=np.array([D[1],D[3],D[4]+D[5]])
        assert W.sum()>0
        print(f"{v:.3f}",*(f"{u:.7g}" for u in [d,a,a/d,*W,*list(W/W.sum()),-J[0]/W.sum(),p[6],m[6]]))
    print(f"max truncation allowance {err:.2e}, numerical shift {drift:.2e}")

for v in (.001,.1,.5,1.,1.5):
    print('effect of shifting the phonon generator',v)
    for ga in (.004,.04,.4):
        p,m,e=state(v,ga,100)
        p0,m0,e0=state(v,ga,100,moving=False)
        s=p+m;s0=p0+m0
        print(ga,*(f'{z:.7g}' for z in [
            s[4:6].sum(),s0[4:6].sum(),1-s0[4:6].sum()/s[4:6].sum(),
            1-s0[3:6].sum()/s[3:6].sum()]))
