"""Check the raw row file as a CSS code, without any geometry."""
from itertools import combinations
from pathlib import Path
def require(x):
    if not x:
        raise ValueError("invalid certificate")
s=Path(__file__).with_name('rows.txt').read_text().splitlines()
n=162
require(len(s)==42 and all(len(row)==n and set(row)<={'0','1'} for row in s))
rows=[int(x,2) for x in s]
def dual(R):
    a=R[:]
    piv=[]
    for j in range(n):
        i=len(piv)
        k=next((k for k in range(i,len(a)) if a[k]>>j&1),None)
        if k is None:
            continue
        a[k],a[i]=a[i],a[k]
        for l in range(len(a)):
            if l!=i and a[l]>>j&1:
                a[l]^=a[i]
        piv.append(j)
    return [(1<<j)|sum(((a[i]>>j)&1)<<p for i,p in enumerate(piv))
            for j in range(n) if j not in piv]
S=rows[:8]
Z=dual(rows)
require(len(Z)==120 and len(dual(S))==154 and len(dual(Z))==42)
def synd(R,e):
    return sum(((x&e).bit_count()%2)<<j for j,x in enumerate(R))
require(all(synd(Z,g)==0 for g in rows))
for j,g in enumerate(rows):
    for k,h in enumerate(rows):
        require(synd(rows,g&h)==((1<<j) if j==k and j>=8 else 0))
for R in [S,Z]:
    V={synd(R,1<<i)for i in range(n)}
    require(len(V|{0})==n+1)
    print(len(R),'checks: no commuting one- or two-site errors of opposite type')
U=[synd(rows,1<<i) for i in range(n)]
T=[x^y^z for x,y,z in combinations(U,3) if not (x^y^z)&255 and x^y^z]
require({1<<i for i in range(8,42)}<=set(T))
print(len(T),'weight-three logical Z representatives. CSS and trilinear checks PASS')
