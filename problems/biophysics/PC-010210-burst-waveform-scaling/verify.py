"""Exhaustive duration recursion and actual event-driven graph checks."""
from fractions import Fraction as F
from collections import Counter
from random import Random
rng=Random(1178)
def perm(i):
    a=1<<(i.bit_length()-1)
    return 3*a-1-i
def b(i,rev):
    return perm(i) if rev else i
def exact(j,rev):
    # spine i fires in bin i-1, leaves in bin i
    return [1]+[b(i,rev)+int(i<j) for i in range(1,j+1)]
def graph(n,rev):
    E={i:[] for i in range(1,n+1)}
    leaf=-1
    for i in range(1,n+1):
        if i<n:
            E[i].append((i+1,F(i,i+1)))
            E[i+1].append((i,F(1)))
        for _ in range(i if i==n else b(i,rev)):
            E[i].append((leaf,F(1)))
            E[leaf]=[(i,F(1))]
            leaf-=1
    return E
def burst(E):
    act={1};old=set(); y=[];j=0
    while act:
        y.append(len(act))
        new=set()
        for i in act:
            j=max(j,i)
            for k,p in E[i]:
                if k not in old and k not in act and (p==1 or rng.random()<float(p)):
                    new.add(k)
        old,act=act,new
    return j,y
n=64
G=[graph(n,r) for r in (0,1)]
assert Counter(map(len,G[0].values()))==Counter(map(len,G[1].values()))
assert Counter(p for a in G[0].values() for _,p in a)==Counter(p for a in G[1].values() for _,p in a)
for rev in range(2):
    hist=Counter()
    for _ in range(4000):
        j,row=burst(G[rev])
        want=exact(j,rev)
        if j==n: want[-1]=n
        assert row==want
        hist[j]+=1
    print('graph',rev,'4000 trajectories, observed survival at 4,8,16,32',
          [sum(v for k,v in hist.items() if k>=z)/4000 for z in (4,8,16,32)])
    print('T, central test at u=7/8, S/T^2, exact survival at j=T-1')
    for m in [5,7,9,11,13]:
        for T in (2**m,3*2**(m-1)):
            j=T-1
            row=exact(j,rev)
            assert j*(j+1)//2<=sum(row)<=j*(j+1)+j
            q=F(row[7*T//8],T)
            if rev:assert q==(F(5,8) if T==2**m else F(9,8))
            else:assert q==F(7,8)+F(1,T)
            print(T,q,round(sum(row)/T**2,6),F(1,j))
n=2**16-1
assert sorted(map(perm,range(1,n+1)))==list(range(1,n+1))
assert sum(F(1,j*(j+1)) for j in range(1,1024))+F(1,1024)==1
print('degree permutation through',n)

for T in [64,256,1024,4096]:
    i=T//2
    assert F(1+i*i,T*T)==F(1,4)+F(1,T*T)
    e=sum(F(j*j,T**3) for j in range(1,T) if j&(j-1)==0)
    assert e<=F(4,3*T)
    print('T, quadratic midpoint, sparse MSE',T,F(1+i*i,T*T),float(e))
