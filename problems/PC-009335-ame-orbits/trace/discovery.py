from itertools import product,permutations
from collections import Counter
import random
mul=((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))
def gen(w):
    L=[(x,y) for x,c in enumerate(w) for _ in range(max(0,c)) for y in range(4)]
    R=[(x,y) for x,c in enumerate(w) for _ in range(max(0,-c)) for y in range(4)]
    ps=[]
    for a in range(4):
        P=[0]*len(L)
        for j in range(4):
            l=[i for i,(x,y) in enumerate(L) if y^mul[x][a]==j]
            r=[i for i,(x,y) in enumerate(R) if y^mul[x][a]==j]
            random.shuffle(r)
            for i,k in zip(l,r): P[i]=k
        ps.append(P)
    return ps
def basis(ps):
    m=len(ps[0])
    mat=[]
    for a,P in enumerate(ps):
        for i,j in enumerate(P):
            v=[0]*(4*m)
            v[2*i:2*i+2]=v[2*(m+j):2*(m+j)+2]=[a,1]
            mat.append(v)
    piv=[]
    for i in range(4*m):
        l=len(piv)
        h=next((j for j in range(l,len(mat)) if mat[j][i]),None)
        if h==None: continue
        mat[l],mat[h]=mat[h],mat[l]
        p=mat[l]
        p=mat[l]=[mul[mul[p[i]][p[i]]][x] for x in p]
        for j,q in enumerate(mat):
            if j!=l and q[i]:
                t=mul[q[i]]
                mat[j]=[x^t[y] for x,y in zip(q,p)]
        piv.append(i)
    b=[]
    for i in range(4*m):
        if i not in piv:
            r=[0]*(4*m)
            r[i]=1
            for j,k in enumerate(piv): r[k]=mat[j][i]
            b.append(r)
    return b
def orbit(v):
    return min(tuple(v[mul[a][x]^b] for x in range(4)) for a in (1,2,3) for b in range(4))
def counts(b):
    m=len(b[0])//4
    c=Counter()
    def add(i,s):
        if i<len(b):
            for a in range(4):
                add(i+1,[x^mul[a][y] for x,y in zip(s,b[i])])
            return
        t=Counter(s[:2*m:2]); t.subtract(s[2*m::2])
        assert all(t[x]%4==0 for x in range(4))
        c[orbit(tuple(t[x]//4 for x in range(4)))]+=1
    add(0,[0]*(4*m))
    return c
random.seed(17)
for w in [(1,1,-1,-1),(2,1,-1,-2)]:
    for k in range(50):
        ps=gen(w)
        b=basis(ps)
        if len(b)==3:
            print(w,k,ps,counts(b));break
    else: raise AssertionError
