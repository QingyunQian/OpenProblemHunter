def check(value):
    if not value: raise ArithmeticError("test failed")

from random import Random
from itertools import combinations
p=1009
rng=Random(94512)
def inv(x):
    check(x%p)
    return pow(x,-1,p)
def trial(d,m):
    rows=[]
    for layer in range(m):
        # phases are (1+i*t)/(1-i*t), reduce i to a square root of -1
        I=next(a for a in range(p) if (a*a+1)%p==0)
        ts=[rng.randrange(1,25) for j in range(d)]
        D=[(1+I*t)*inv(1-I*t)%p for t in ts]
        H=[[rng.randrange(1,30) if i==j else 0 for i in range(d)] for j in range(d)]
        for i,j in combinations(range(d),2):
            w=-rng.randrange(1,50)
            H[i][j]=w*D[i]*inv(D[j])%p
            H[j][i]=w*D[j]*inv(D[i])%p
        # complexified off-diagonal infinitesimal similarities E_ab
        def f(a,b,i,j):
            return ((a==i)*H[b][j]-(b==j)*H[i][a])*inv(H[i][j])
        for i,j in combinations(range(1,d),2):
            cyc=[(0,i),(i,j),(j,0)]
            rows.append([sum(f(a,b,u,v)-f(a,b,v,u) for u,v in cyc)%p for a in range(d) for b in range(d) if a!=b])
    rank=0
    for i in range(len(rows[0])):
        pivot=next((j for j in range(rank,len(rows)) if rows[j][i]),None)
        if pivot is None:continue
        rows[rank],rows[pivot]=rows[pivot],rows[rank]
        r=[a*inv(rows[rank][i])%p for a in rows[rank]]
        for j in range(rank+1,len(rows)):
            rows[j]=[(a-b*rows[j][i])%p for a,b in zip(rows[j],r)]
        rank+=1
    return rank,len(rows)
for d,m in ((3,6),(4,4),(5,3),(6,3)):
    r,t=trial(d,m)
    print(d,m,r,t)
    check(r==t)
