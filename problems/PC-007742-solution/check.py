# SPDX-License-Identifier: Apache-2.0
"""Integer tests of the N=4 example and the label synchronization identity."""
from itertools import permutations
from math import prod
from random import Random

def det(A):
    n=len(A)
    a=[row[:] for row in A]
    b,sign=1,1
    for j in range(n-1):
        i=next((i for i in range(j,n) if a[i][j]),None)
        if i is None:return 0
        if i!=j:
            a[i],a[j]=a[j],a[i]
            sign=-sign
        for r in range(j+1,n):
            for k in range(j+1,n):
                v,rem=divmod(a[r][k]*a[j][j]-a[r][j]*a[j][k],b)
                assert not rem
                a[r][k]=v
        b=a[j][j]
    return sign*a[-1][-1]

def coloring(edges):
    # Exhaustive search for the first proper three-coloring in this small example.
    def search(i,used):
        if i==len(edges): return []
        for c in range(3):
            if not edges[i]&used[c]:
                m=used[:]
                m[c]=used[c]|edges[i]
                z=search(i+1,m)
                if z is not None:return [c]+z
    return search(0,[set(),set(),set()])

def split(colors,n):
    out=colors[:]
    while len(set(out))<n:
        i=next(i for i,c in enumerate(out) if out.count(c)>1)
        out[i]=max(out)+1
    return out

rng=Random(7742)
n=5
s=[[0,1,2,3,-6],[1,0,4,5,-10],[2,4,0,-15,9],[3,5,-15,0,7],[-6,-10,9,7,0]]
assert all(sum(r)==0 for r in s) and det([r[:4] for r in s[:4]])
R=[sum(c*c for c in row) for row in s]
assert len(set(R))==n
T=[prod(c for c in row if c) for row in s]
V=prod(a-b for a in R for b in R if a!=b)
perms=list(permutations(range(n)))
def align(a,b):
    return prod(R[b[i]]-R[a[j]] for i in range(n) for j in range(n) if j!=i)
assert all(align(a,b)==(V if a==b else 0) for a in perms for b in perms)
print('PASS row selector on S5',R)
# mixed[i][j] = epsilon_i . k_j, e[i][j] = epsilon_i . epsilon_j
mixed=[]
for i in range(n):
    z=[rng.randint(-7,7) for _ in range(n)]
    z[i]=0
    z[(i+1)%n]-=sum(z)
    mixed.append(z)
e=[[0]*n for _ in range(n)]
for i in range(n):
    for j in range(i):
        e[i][j]=e[j][i]=rng.randint(-5,5)

def gram(a,b):
    return [s[j][:4]+[x[j] for x in a] for j in range(4)]+[x[:4]+y for x,y in zip(a,b)]
def dressed(a,b):
    c=[T[i]//s[i][(i+1)%n]*a[i][(i+1)%n] for i in range(n)]
    m=[[T[i]*a[i][j]-c[i]*s[i][j] for j in range(n)] for i in range(n)]
    g=[[T[i]*T[j]*b[i][j]-c[j]*T[i]*a[i][j]-c[i]*T[j]*a[j][i]+c[i]*c[j]*s[i][j]
        for j in range(n)] for i in range(n)]
    return gram(m,g)
A=dressed(mixed,e)
ans=det(gram(mixed,e))
assert ans!=0 and det(A)==prod(T)**2*ans
for i in range(n):
    b=[row[:] for row in e]
    m=[row[:] for row in mixed]
    for j in range(n):
        b[i][j]+=7*m[j][i]
        b[j][i]+=7*m[j][i]
        m[i][j]+=7*s[i][j]
    assert dressed(m,b)==A
print('PASS polynomial Ward dressing, Lovelock determinant',ans)
count=0
totals=[0,0]
for perm in permutations(range(9)):
    values=[A[i][j] for i,j in enumerate(perm)]
    if not all(values): continue
    count+=1
    edges=[{i,j} & set(range(4,9)) for i,j in enumerate(perm)]
    sign=(-1)**sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
    slots=[i for i,e in enumerate(edges) if e]
    col=coloring([edges[i] for i in slots])
    assert col is not None
    for C in (3,4):
        c=split(col,C)
        v=[1]*C
        used=[set() for _ in v]
        for i,d in zip(slots,c):
            assert not used[d]&edges[i]
            used[d]|=edges[i]
            v[d]*=values[i]
        assert all(used) and all(sum(j in z for z in used)==2 for j in range(4,9))
        totals[C-3]+=sign*prod(v)*prod(values[i] for i in range(9) if i not in slots)
assert totals==[det(A)]*2
print('PASS three and four active copies for',count,'nonzero terms')
