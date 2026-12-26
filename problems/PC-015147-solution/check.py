# SPDX-License-Identifier: Apache-2.0
"""Finite active-space algebra check in E_B units, g factored out."""
import numpy as np
from scipy.linalg import expm
from itertools import combinations
from numpy.linalg import norm,eigvalsh
from math import sqrt

w=1.32
lev=[(v,n) for v in (-1,1) for n in (0,-1,1,-2,2)]
energy=np.array([np.sign(n)*sqrt(abs(n)) for v,n in lev])
def state(v,n):
    z=np.zeros((2,3))
    if n==0:
        z[(v+1)//2,0]=1
    elif v==1:
        z[0,abs(n)-1]=1/sqrt(2)
        z[1,abs(n)]=np.sign(n)/sqrt(2)
    else:
        z[0,abs(n)]=1/sqrt(2)
        z[1,abs(n)-1]=-np.sign(n)/sqrt(2)
    return z

def matrix(h):
    m=np.zeros((len(lev),)*2)
    for i,(v,a) in enumerate(lev):
        for j,(u,b) in enumerate(lev):
            if u!=v: continue
            T=np.array([[0,v-h],[v+h,0]])/sqrt(2)
            m[i,j]=(state(v,a)*(T@state(v,b))).sum()
            if abs(a)!=abs(b)-h: assert abs(m[i,j])<1e-14
    return m

basis=list(combinations(range(len(lev)),2))
def cdagc(i,j,b):
    if j not in b:return None,0
    z=list(b)
    s=(-1)**z.index(j)
    z.remove(j)
    if i in z:return None,0
    return tuple(sorted(z+[i])),s*(-1)**sum(x<i for x in z)

def lift(one):
    ans=np.zeros((len(basis),)*2)
    for k,b in enumerate(basis):
        for i,j in zip(*np.nonzero(one)):
            a,s=cdagc(i,j,b)
            if s:ans[basis.index(a),k]+=s*one[i,j]
    return ans

E=np.array([energy[list(b)].sum() for b in basis])
D=np.diag(-.0001*E)  # illustrative Peierls vacuum coefficient
for h in (1,-1):
    m=matrix(h)
    t=lift(m)
    l=lift(m/(w+energy[:,None]-energy[None,:]))
    assert norm(l-t/(w+E[:,None]-E[None,:]))<1e-12
    corr=D-(t.T@l+l.T@t)/2
    assert norm(corr-corr.T)<1e-12
    print("helicity",h,"zero-level additions, no other zero states occupied")
    for v in (-1,1):
        z=lev.index((v,0))
        def shift(n):
            return -sum(m[i,j]**2/(w+energy[i]-energy[j])
                for i in range(len(lev)) if i not in n for j in n)
        sea={i for i,e in enumerate(energy) if e<0}
        d=shift(sea|{z})-shift(sea)
        print(v,round(d,10))
        assert abs(d-h/(w+1))<1e-12
    pair=corr-D+lift((m.T@(m/(w+energy[:,None]-energy[None,:]))+
                    (m/(w+energy[:,None]-energy[None,:])).T@m)/2)
    print("pair operator Frobenius norm",norm(pair))
    assert norm(pair)>1
    zero=0*t
    G=np.block([[zero,-l.T],[l,zero]])
    err=[]
    for g in (.01,.005,.0025):
        # Zero and one photon suffice for vacuum perturbation through g^2.
        H=np.block([[np.diag(E)+g*g*D,g*t.T],
                    [g*t,np.diag(E+w)+3*g*g*D]])
        U=expm(g*G)
        Y=(U@H@U.T)[:len(E),:len(E)]
        err.append(norm(Y-np.diag(E)-g*g*corr))
    print("vacuum block errors",err)
    assert min(np.array(err[:-1])/err[1:])>15
