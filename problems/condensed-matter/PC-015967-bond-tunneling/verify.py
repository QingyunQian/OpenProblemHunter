"""Unstressed disordered central-force cell. Strain amplitudes are displacement gradients."""
import numpy as np
from itertools import product
r=np.random.default_rng(15967)
N=4
sites=list(product(range(N),repeat=3))
idx={v:i for i,v in enumerate(sites)}
dist=r.uniform(-.13,.13,(len(sites),3))
B=[];L=[];kk=[]
for i,u in enumerate(sites):
    for dv in product([-1,0,1],repeat=3):
        if dv<=(0,0,0) or sum(x*x for x in dv)>2:continue
        j=idx[tuple((np.array(u)+dv)%N)]
        d=dv+dist[j]-dist[i]
        row=np.zeros_like(dist)
        row[j]=d/np.linalg.norm(d)
        row[i]=-row[j]
        B.append(row.ravel()[3:])
        L.append(d[0]*row[j]) # L, T1, T2
        kk.append(r.uniform(.5,2.0))
k=np.array(kk)
A=np.sqrt(k)[:,None]*np.array(B)
F=np.sqrt(k)[:,None]*np.array(L)
W=F-A@np.linalg.solve(A.T@A,A.T@F)
assert np.max(abs(A.T@W))<1.e-11
V=N**3
M=W.T@W/V
print('bonds',len(W),'relaxed acoustic matrix',M,'affine',F.T@F/V)
# Each local switch shifts one weighted bond coordinate by plus or minus q.
q=.08
def energy(e,rhs):
    f=F@e-rhs
    u=np.linalg.lstsq(A,-f,rcond=None)[0]
    return .5*np.linalg.norm(f+A@u)**2
for j in [5,65,203]:
    b=np.zeros(len(W));b[j]=q
    e=r.normal(size=3)
    assert abs(energy(e,b)-energy(e,-b)+2*q*W[j]@e)<1.e-10
for w in [np.ones(len(W)),1+.1*np.sin(np.arange(len(W))),
          .1+5*F[:,0]**2]:
    Z=(W.T*w)@W/V
    ratio=np.diag(Z)/np.diag(M)
    print('strengths / common scale',ratio,'L/T1',ratio[0]/ratio[1])
    assert min(ratio)>min(w)-1.e-10 and max(ratio)<max(w)+1.e-10
    if np.all(w==1): assert np.max(abs(Z-M))<1.e-12
