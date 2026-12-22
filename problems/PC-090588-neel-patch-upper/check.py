# SPDX-License-Identifier: Apache-2.0
"""PC-90588. NumPy/SciPy only suggest a scaling. All acceptance tests are exact."""
from fractions import Fraction as F
from collections import defaultdict
from math import lcm
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

def require(ok):
    if not ok: raise ValueError("failed exact certificate")
n=4
L=n*n
D=1<<L
c=F(4196,10000)
B=F(668,1000)
w=[F(j,10**6) for j in (-72037,-388803,922444,-209760,-250000,459152,
    117729,-83817,376007,399614,-73277,-582102,-60735,740036,-18521,
    475531,178045,-722620,-58264,125991,-6354,-112814,194310)]
h=sum(w[:3])
require(h>0)
Dg=defaultdict(F)
Dg[0]=B+c*h
def kind(i):
    return int(0<i//n<n-1)+int(0<i%n<n-1)
for r in range(3):
    group=[i for i in range(L) if kind(i)==r]
    for i in group: Dg[1<<i]-=w[r]/(2*len(group))
edges=[[] for _ in range(4)]
for i in range(L):
    for j in (i+1,i+n):
        if j>=L or (j==i+1 and i//n!=j//n): continue
        edges[kind(i)+kind(j)-1].append((1<<i)|(1<<j))
def weights(offset):
    a=[F(1,4)+v for v in w[offset:9:2]]
    return [1-sum(a)]+a
zz,xy=weights(3),weights(4)
Off={}
for g,r,s in zip(edges,zz,xy):
    require(s>=0)
    for pair in g:
        Dg[pair]-=r/(2*len(g))
        Off[pair]=s/len(g)
def orb(P):
    return sorted({tuple(sorted(((-1 if x else 1)*(d if r else c),
                                  (-1 if y else 1)*(c if r else d)) for c,d in P))
                   for x in range(2) for y in range(2) for r in range(2)})
j=9
for shape in ([(0,0),(1,1)],[(0,0),(0,2)],[(0,0),(1,2)],[(0,0),(1,0),(0,1)],
              [(0,0),(1,0),(2,0)],[(0,0),(1,0),(0,1),(1,1)]):
    pat=set()
    for P in orb(shape):
        for u in range(-3,7):
            for v in range(-3,7):
                if all(0<=x+u<n and 0<=y+v<n for x,y in P):
                    pat.add(tuple((x+u)*n+y+v for x,y in P))
    groups=[]
    while pat:
        p=pat.pop()
        group=set(tuple(((a+3)//2)*n+(b+3)//2 for a,b in Q)
                  for Q in orb([(2*(i//n)-3,2*(i%n)-3) for i in p]))
        pat-=group
        groups.append(sorted(group))
    groups.sort()
    for g in groups[1:]:
        for sign,cl in [(1,g),(-1,groups[0])]:
            for sites in cl:
                Dg[sum(1<<i for i in sites)]+=sign*w[j]/(8*len(cl))
        j+=1
require(j==len(w))
den=lcm(*(a.denominator for a in list(Dg.values())+list(Off.values())))
diag=[int(Dg[i]*den) for i in range(D)]
for k in range(L):
    t=1<<k
    for i in range(D):
        if not i&t: diag[i],diag[i+t]=diag[i]+diag[i+t],diag[i]-diag[i+t]
rows=[[(x^e,int(a*den)) for e,a in Off.items() if a and (x&e) in (0,e)]
      for x in range(D)]
def charge(x):
    return sum((-1)**(i//n+i%n)*(1-2*((x>>i)&1)) for i in range(L))
sectors=defaultdict(list)
for x in range(D): sectors[charge(x)].append(x)
scale=[0]*D
for q,S in sorted(sectors.items()):
    ix={x:i for i,x in enumerate(S)}
    if len(S)==1:
        scale[S[0]]=1
        continue
    data=[]; col=[]; ptr=[0]
    for x in S:
        data.append(diag[x]/den); col.append(ix[x])
        for y,a in rows[x]:
            data.append(-a/den); col.append(ix[y])
        ptr.append(len(data))
    H=csr_matrix((data,col,ptr),shape=(len(S),len(S)))
    v=np.abs(eigsh(H,k=1,which="SA",v0=np.ones(len(S)),tol=1.e-14)[1][:,0])
    v+=1.e-25
    for _ in range(140): v-=H@v/5
    for i,x in enumerate(S): scale[x]=max(1,int(v[i]*10**36))
require(min(scale)>0)
# Irreducibility, eigenvectors, and conservation of the proposed sectors
# are unnecessary for this global integer comparison.
slack=min(diag[x]*scale[x]-sum(a*scale[y] for y,a in rows[x]) for x in range(D))
require(slack>0)
print("verified all",D,"rows, positive diagonal-dominance margin")
print("h =",h,"c =",c,"B =",B,"bound c^2/3 =",c*c/3)
require(c*c/3<F(59,1000))
