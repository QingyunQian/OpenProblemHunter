# SPDX-License-Identifier: Apache-2.0
"""Truncated stationary chain and a Poisson-equation boundary error estimate."""
import numpy as np
from scipy.special import expit
from scipy.sparse import coo_matrix, bmat, csc_matrix
from scipy.sparse.linalg import spsolve

def mode(D,ga,N,E=1.,moving=True,k=1.,g0=3.,gp=.5,t=.3):
    f=lambda x:expit(-x)
    bose=lambda x:1. if x==0 else x/np.expm1(x)
    p0,m0=g0*bose(1.),g0*bose(-1.)
    A=D if moving else 0.
    D=k*D
    pp,mp=gp*bose(1-A),gp*bose(A-1)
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
    for cost,amp,z in [(E,1.,2),(E-D,t,3)]:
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

def pair(v, N, ga=.04,k=1.,g0=3.,gp=.5,t=.3,E=1.,moving=True):
    (p,e1),(m,e2)=[mode(sign*v,ga,N,E,moving,k,g0,gp,t) for sign in (1,-1)]
    j=p+m
    w=v*(p-m)
    power=np.array([w[1]*moving,k*w[3],k*(w[4]+w[5])])
    assert power.sum()>0
    assert abs(j[3])>1.e-11
    return np.r_[j[3],j[4]+j[5],(j[4]+j[5])/j[3],power/power.sum(),power[0]/sum(power[1:]),-j[0]/power.sum()],e1+e2

print('v parameter value Jd Ja Ja/Jd Pp/P Pd/P Pa/P Pp/(Pd+Pa) stationary_heat/P')
for v in [.001,.1]:
    for key,values in [('k',[.25,.5,1.,2.,4.]),('gp',[.003,.05,2.,8.]),('g0',[.1,1.,10.]),
                       ('t',[.03,1.,3.]),('E',[.25,2.,4.]),('ga',[.004,.4]),('moving',[False])]:
        for val in values:
            y,e=pair(v,120,**{key:val})
            x,_=pair(v,180,**{key:val})
            assert e<1e-23 and np.max(abs(x-y))<.0002, (key,val,e,x-y)
            print(v,key,val,*(f'{w:.8g}' for w in x),flush=True)
