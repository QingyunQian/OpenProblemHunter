# SPDX-License-Identifier: Apache-2.0
"""Enumerate all partial orders of the identified-source outgoing poset, then check cones."""
from itertools import combinations,product
import numpy as np
from collections import Counter
def partitions(a):
    if not a:
        yield []
        return
    i,*rest = a
    for p in partitions(rest):
        yield [(i,)]+p
        for j in range(len(p)):
            yield p[:j]+[(i,)+p[j]]+p[j+1:]
count=Counter()
# Vertices carrying incoming legs have already been shown to coincide at the source.
# Include possible outgoing legs on this same vertex.
for p in partitions([0,3,4,5,6]):
    p.sort(key=lambda block: 0 not in block)
    assert 0 in p[0]
    n=len(p)
    for order in product([-1,0,1],repeat=(n-1)*(n-2)//2):
        rel={(0,j) for j in range(1,n)}
        for (i,j),t in zip(combinations(range(1,n),2),order):
            if t: rel.add((i,j) if t>0 else (j,i))
        if any((i,k) not in rel for i,j in rel for h,k in rel if j==h):
            continue
        maximal=[i for i in range(n) if all(a!=i for a,b in rel)]
        if any(len(p[i])==1 for i in maximal):
            continue
        if len(maximal)==2:
            assert n==3 and all(len(p[i])==2 for i in maximal)
            count['split']+=1
        else:
            assert len(maximal)==1
            top=maximal[0]
            assert all((i,top) in rel for i in range(n) if i!=top)
            count['common top']+=1
print("allowed labeled orders", sorted(count.items()))
def norm2(x): return np.sum(x[1:]**2)-x[0]**2
rng=np.random.default_rng(3011)
for _ in range(500):
    Y=np.array([1.,0.,0.,0.])
    def point():
        t=rng.uniform()
        x=rng.normal(size=3)
        x *= min(t,1-t)*rng.uniform()/np.linalg.norm(x)
        return np.r_[t,x]
    U,V=point(),point()
    rays={(0,1):U/2,(0,2):U/2,(3,1):V/2,(3,2):V/2,(1,2):Y-(U+V)/2}
    assert all(r[0]>=0 and norm2(r)<=1e-12 for r in rays.values())
    for i,target in enumerate((U,Y,Y,V)):
        assert np.allclose(sum(v for edge,v in rays.items() if i in edge),target)
directions=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
for speed in (0.4,1/np.sqrt(3),0.8):
    tangent=np.column_stack([np.full(4,speed),directions])
    for i,j in combinations(range(4),2):
        assert abs(norm2(tangent[i]+tangent[j])-4*(1/3-speed**2))<1e-12
    print(f"speed {speed:.7f} squared pair norm {norm2(tangent[0]+tangent[1]):.7f}")
print("pair-ray reconstruction and tetrahedral threshold checked")

# An exact shell arc in all-incoming convention, with kernel exp(+i sum p.x).
speed=0.8
axis=np.array([0.,0.,1.])
for eps in (1e-3,1e-5,1e-7):
    z=speed/np.sqrt(1-speed**2)+1j*eps
    E=np.sqrt(1+z*z)
    b=np.sqrt(4*E*E-1)*axis
    p=np.vstack([np.r_[2*E,b],np.r_[2*E,-b],
                 np.column_stack([np.full(4,-E),-z*directions])])
    assert np.max(abs(p.sum(axis=0)))<1e-12
    assert all(abs(norm2(row)+1)<1e-12 for row in p)
    assert np.all(p[:2,0].real>0) and np.all(p[2:,0].real<0)
    for i,j in combinations(range(2,6),2):
        pair=p[i]+p[j]
        assert pair[0].imag<0 and norm2(pair.imag)<0
        assert (-norm2(pair)).imag>0
        # The future null direction maximizing Re[+i pair.Y] at Y^0=1.
        u=pair[1:].imag
        y=np.r_[1.,-u/np.linalg.norm(u)]
        logmod=(1j*(-pair[0]*y[0]+pair[1:]@y[1:])).real
        assert logmod<0 and abs(logmod/eps+2*E.imag/eps-2/np.sqrt(3))<1e-12
    print("all-incoming eps %.0e: worst pair exponent/eps %.9f, Im(s_ij)/eps %.9f"%
          (eps,logmod/eps,(-norm2(pair)).imag/eps))
