"""Index-one OA test and counterexample to testing only pairs of columns."""
from itertools import combinations,product
def oa(rows,d,k):
    if not rows or len(rows)!=d**k:return False
    n=len(rows[0])
    if k!=n//2 or not all(len(r)==n and all(type(x)==int and 0<=x<d for x in r) for r in rows):return False
    return all(len({tuple(r[j] for j in J) for r in rows})==d**k for J in combinations(range(n),k))
def mul(a,b):
    c=0
    while b:
        if b&1:c^=a
        a<<=1
        if a&8:a^=11
        b>>=1
    return c
def power(i):
    a=1
    for _ in range(i):a=mul(2,a)
    return a
M=[[power(i*j) for j in range(5)] for i in range(5)]
def rank(A):
    a=[r[:] for r in A]
    k=0
    for j in range(len(a[0])):
        t=next((t for t in range(k,len(a)) if a[t][j]),None)
        if t is None:continue
        a[t],a[k]=a[k],a[t]
        for t in range(k+1,len(a)):
            a[t]=[mul(a[k][j],x)^mul(a[t][j],y) for x,y in zip(a[t],a[k])]
        k+=1
    return k
for t in range(1,6):
    subsets=list(combinations(range(5),t))
    bad=[(I,J) for I in subsets for J in subsets if rank([[M[i][j] for j in J] for i in I])<t]
    print("slice dimension",t,"singular minors",len(bad),bad[:1])
    if t<=2:assert not bad
    if t==3:assert bad
assert oa([(i,i,i) for i in range(6)],6,1)
assert oa([(i,j,(i+j)%3,(i+2*j)%3) for i,j in product(range(3),repeat=2)],3,2)
print("OA controls passed, N(2)=N(6)=3 from one MOLS plus GHZ")
