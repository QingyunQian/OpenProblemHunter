# SPDX-License-Identifier: Apache-2.0
"""Bookkeeping for the loop in the advancement space. Length of wire is 1."""
from fractions import Fraction as Q
def slide(q,p):
    m=q-1
    assert 0<p<m
    delta=min(p,m-p)
    den=4*m*m
    gaps=[4*m*p+delta*(2*i-m+1) for i in range(m)]
    assert sum(gaps)==den*p and 0<min(gaps)<=max(gaps)<den
    base=[sum(gaps[:i])%den for i in range(m)]
    slots=[base[0]]+base[:]
    a=[0]+gaps[:]
    start=slots[:]
    total=0
    for step in range(m*q):
        i=(step+1)%q
        t=step%m
        assert slots[i]==base[t] and a[i-1]==0 and a[i]==gaps[t]
        slots[i]=(slots[i]+a[i])%den
        total+=a[i]
        a[i-1],a[i]=a[i],0
        assert all((slots[l]+a[l])%den==slots[(l+1)%q] for l in range(q))
    assert total==p*q*den and slots==start and a==[0]+gaps
cases=0
for q in range(3,35):
    for p in range(1,q-1):
        slide(q,p)
        cases+=1
print("slot loops",cases)
# Local parabola (t,t^2) between fixed incident points (-1,0),(1,0).
# Compare each length squared with its squared horizontal projection.
for a in range(11):
    for b in range(11):
        if not a+b:
            continue
        x,y=Q(a,20),Q(b,20)
        pts=[(-1,0),(-x,x*x),(y,y*y),(1,0)]
        dx=[r[0]-l[0] for l,r in zip(pts,pts[1:])]
        ds=[u**2+(r[1]-l[1])**2 for u,l,r in zip(dx,pts,pts[1:])]
        assert sum(dx)==2 and min(dx)>0
        assert all(v>=u*u for u,v in zip(dx,ds))
        assert any(v>u*u for u,v in zip(dx,ds))
print("strict double tangent detours 120")
