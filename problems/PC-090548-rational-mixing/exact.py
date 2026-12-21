"""Integral arithmetic for the average mixing and a nonnegative factor test."""
from math import gcd,lcm

def power_data(g):
    n=len(g)
    p=[[int(i==j) for j in range(n)] for i in range(n)]
    nbr=[[j for j in range(n) if row>>j&1] for row in g]
    diag=[]
    tr=[]
    for _ in range(n):
        h=[p[i][i] for i in range(n)]
        diag.append(h);tr.append(sum(h))
        if len(diag)==n:break
        p=[[sum(p[k][j] for k in nbr[i]) for j in range(n)] for i in range(n)]
    # tr(A^(n-1+i)) via Frobenius products, or continue the same recursion
    for _ in range(n-1):
        p=[[sum(p[k][j] for k in nbr[i]) for j in range(n)] for i in range(n)]
        tr.append(sum(p[i][i] for i in range(n)))
    return [tr[i:i+n]for i in range(n)],diag

def reduce_rows(a,k):
    a=[r[:] for r in a]
    i=0
    piv=[]
    for j in range(k):
        u=next((v for v in range(i,len(a)) if a[v][j]),None)
        if u is None:continue
        a[i],a[u]=a[u],a[i]
        if a[i][j]<0:a[i]=[-x for x in a[i]]
        for b in range(len(a)):
            if b==i or a[b][j]==0:continue
            r=[a[i][j]*x-a[b][j]*y for x,y in zip(a[b],a[i])]
            f=gcd(*r) or 1
            a[b]=[x//f for x in r]
        i+=1;piv.append(j)
    return a,piv

def mix(g):
    n=len(g)
    gram,D=power_data(g)
    a,piv=reduce_rows([x+y for x,y in zip(gram,D)],n)
    if len(piv)<n:return None,None
    if len(set(zip(*D)))<n:return [],[]
    den=lcm(*(r[i] for i,r in enumerate(a)))
    M=[[sum(D[b][i]*a[b][n+j]*(den//a[b][b]) for b in range(n))
        for j in range(n)]for i in range(n)]
    assert all(sum(r)==den and min(r)>0 for r in M)
    a,piv=reduce_rows(D,n)
    assert len(piv)<n
    j=next(i for i in range(n) if i not in piv)
    w=[0]*n
    w[j]=lcm(*(a[i][b] for i,b in enumerate(piv)))
    for i,b in enumerate(piv):w[b]=-a[i][j]*(w[j]//a[i][b])
    assert all(sum(x*y for x,y in zip(row,w))==0 for row in M)
    return M,w

def double_star(M,w):
    P=[i for i,x in enumerate(w) if x>0]
    N=[i for i,x in enumerate(w) if x<0]
    d=[sum(row[k]*w[k] for k in P) for row in M]
    return any(all(row[i]*w[i]-row[j]*w[j]>=v for row,v in zip(M,d)) for i in P for j in N)
