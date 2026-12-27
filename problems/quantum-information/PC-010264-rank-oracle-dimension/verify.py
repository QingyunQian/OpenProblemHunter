"""Exhaust a small integer parametrization and test random pencils exactly."""
from itertools import product
from random import Random
from fractions import Fraction

def rank(A):
    M=[list(map(Fraction,row)) for row in A]
    k=0
    for j in range(len(M[0])):
        p=next((i for i in range(k,len(M)) if M[i][j]),None)
        if p is None: continue
        M[k],M[p]=M[p],M[k]
        for i in range(k+1,len(M)):
            a=M[i][j]/M[k][j]
            M[i]=[x-a*y for x,y in zip(M[i],M[k])]
        k+=1
    return k

def grid(t,L):
    for u,v,a in product(range(1,L+1),repeat=3):
        w=t-u*v
        yield (u,1+a*u,v-a*w,w)
L=13
cases=0
for t in (1,2):
    for x,z,y,w in grid(t,L):
        assert x*y+z*w==t
        assert rank([[1,0,x],[0,1,z],[y,w,1]])==t+1
        cases+=1
print("small integer points and sharp 3 by 3 test:",cases)
rng=Random(10264)
peak=0
for it in range(25):
    C=[[rng.randint(-2,2) for _ in range(5)] for j in range(4)]
    for t in (1,2):
        count=0
        for X in grid(t,L):
            a,b,c,d=[sum(x*y for x,y in zip(row,(1,)+X)) for row in C]
            count+=a*d==b*c
        if count<L**3:
            assert count<=6*L**2
            peak=max(peak,count)
print("largest sampled exceptional determinant count",peak,"of",L**3)
