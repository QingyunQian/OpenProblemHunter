def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from random import Random
from math import log2
rng=Random(9206)
# Exact diagonal marginals of pure REF states built from partial matchings
# with distinct R colors. A matching in each color keeps E,F diagonal.
for r in (1,2,4,7):
    for d in (3,8,23,47):
        z=[]
        for c in range(r):
            a=list(range(d))
            rng.shuffle(a)
            for i,j in enumerate(a):z.append((i,j,1<<rng.randrange(60)))
        total=sum(x for i,j,x in z)
        def binof(q):
            t=0
            while 2*q<=total:q*=2;t+=1
            return t
        bins=[[binof(sum(x for i,j,x in z if (i,j)[b]==h)) for h in range(d)] for b in (0,1)]
        for t in range(65):
            mass=sum(x for i,j,x in z if abs(bins[0][i]-bins[1][j])>=t)
            check(mass*(1<<t)<=4*r*total)
# Test the two purities by explicit partial traces for the real isometry
# |0> -> (|00>+|11>)/sqrt(2), |1> -> (|01>+|10>)/sqrt(2).
# Its centered map is the projection on X, hence L=2.
from itertools import product
def purity(vec,keep):
    gram={}
    for v,x in vec.items():
        for u,y in vec.items():
            if all(v[j]==u[j] for j in range(len(v)) if j not in keep):
                key=tuple((v[j],u[j]) for j in keep)
                gram[key]=gram.get(key,0)+x*y
    return F(sum(a*a for a in gram.values()),sum(a*a for a in vec.values())**2)
for _ in range(16):
    inp={t:rng.randrange(-8,9) for t in product(range(2),range(3),range(4))}
    out={(a,a^c,e,f):x for (c,e,f),x in inp.items() for a in (0,1)}
    for i,j in ((1,2),(2,1)):
        check(2*purity(out,[0,i+1])<=purity(inp,[i])+2*purity(inp,[j]))
print('16 exact bin-tail tests and 32 reduced purities passed')
