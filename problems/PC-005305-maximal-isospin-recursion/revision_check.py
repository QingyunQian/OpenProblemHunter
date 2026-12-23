"""Finite checks for the revised argument. Python 3.10 or later."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations, permutations
def check(condition):
    if not condition:
        raise ValueError("check failed")
p=(-11,-6,6,11)
q=(-12,-5,8,9)
def transfers(p,q,tree):
    ans=[]
    for e in tree:
        side={e[0]}
        for _ in range(3):
            for b in tree:
                if b!=e and side.intersection(b):side.update(b)
        if e[1] in side:return []
        ans.append((e,(-sum(p[i] for i in side),sum(q[i] for i in side))))
    return ans
def evaluate(p,q):
    ans=F(0)
    norm=sum(t*t for t in p)
    check(norm==sum(t*t for t in q) and sum(p)==sum(q)==0)
    md=10**9
    count=0
    for out in permutations(q):
        for tree in combinations(combinations(range(4),2),3):
            moves=transfers(p,out,tree)
            if not moves:continue
            for seq in permutations(moves):
                x=[[v,0] for v in p]
                den=1
                for (a,b),delta in seq[:2]:
                    for k in range(2):
                        x[a][k]+=delta[k]
                        x[b][k]-=delta[k]
                    d=norm-sum(u*u+v*v for u,v in x)
                    md=min(md,abs(d))
                    den*=d
                if den==0:return None
                ans+=F(1,den)
                count+=1
    return ans,md,count
r,d,n=evaluate(p,q)
print("F",4*r,"minimum denominator",d,"orders",n)
check(n==2304 and d==4 and -1.509<4*r<-1.508)
check(-18+9*4==18 and -18+9==-8*6*F(3,16))
for z in (3.,5.,7.):
    momentum=sum(exp(-(2*pi*i/z)**2) for i in range(-14,15))/z
    image=sum(exp(-(z*i/2)**2) for i in range(-14,15))/(2*sqrt(pi))
    check(isclose(momentum**3,image**3,rel_tol=1e-12))
print("Issue 5037 revision checks passed")
