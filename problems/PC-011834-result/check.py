def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations, product
from collections import Counter

def patterns(n):
    if not n:
        yield ()
        return
    for p in patterns(n-1):
        for x in range(max(p, default=-1)+2):
            yield p+(x,)

def nc(p):
    return not any(p[i]==p[k]!=p[j]==p[l]
                   for i,j,k,l in combinations(range(len(p)),4))

def finer(p,r):
    return all(x!=p[j] or r[i]==r[j] for i,x in enumerate(p) for j in range(i))

def comp(p):
    n=len(p)
    succ=[]
    for j in range(n):
        k=(j+1)%n
        succ.append(next((k-h)%n for h in range(1,n+1) if p[(k-h)%n]==p[k]))
    a=[-1]*n
    r=0
    for i in range(n):
        if a[i]>=0:
            continue
        j=i
        while a[j]<0:
            a[j]=r
            j=succ[j]
        r+=1
    return tuple(a)

for m in range(1,7):
    Q=[p for p in patterns(m) if nc(p)]
    K={p:comp(p) for p in Q}
    check(set(K.values())==set(Q))
    check(all(finer(x,y)==finer(K[y],K[x]) for x in Q for y in Q))
    mu={}
    exc=[]
    for p in sorted(Q,key=lambda x:-len(set(x))):
        mu[p]=-sum(c for r,c in mu.items() if finer(r,p)) if mu else 1
        if len(set(p))==m:
            continue
        h=min(r for i in range(m) for r in range(1,m)
              if p[i]==p[(i+r)%m] and all(p.count(p[(i+j)%m])==1 for j in range(1,r)))
        if h>2:
            exc.append(p)
            check(m==6 and mu[p]==-1 and sorted(Counter(K[p]).values())==[3,3])
    check(len(exc)==3*(m==6))
    print(m,len(Q),'absolute row sum',sum(map(abs,mu.values())),'exceptional',len(exc))

# Real traceless involution from a four-dimensional Walsh matrix.
D=4
u=[1,1,1j,-1]
A=[[(-1)**((i&j).bit_count())/2 for j in range(D)] for i in range(D)]
B=[[u[i]*A[i][j]*complex(u[j]).conjugate() for j in range(D)] for i in range(D)]
def diag(X,Y):
    return [sum(X[i][j]*Y[j][k]*X[k][i] for j,k in product(range(D),repeat=2))
            for i in range(D)]
a,b=diag(A,B),diag(B,A)
check(a==b and sum(a)==0)
v=sum(x*x for x in a)/D
check(v.real>0)
for t in range(3):
    s=0
    for r in product(range(D),repeat=6):
        if r[t]!=r[t+3]:
            continue
        z=1
        for j,X in enumerate([B,A]*3):
            z*=X[r[j]][r[(j+1)%6]]
        s+=z
    check(s/D==v)
print('three rooted contractions',v)
