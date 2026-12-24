# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
from itertools import permutations
def rank(rows):
    a=[[F(x) for x in row] for row in rows]
    r=0
    for col in range(len(a[0])):
        i=next((i for i in range(r,len(a)) if a[i][col]),None)
        if i is None: continue
        a[i],a[r]=a[r],a[i]
        for j in range(r+1,len(a)):
            f=a[j][col]/a[r][col]
            a[j]=[x-f*y for x,y in zip(a[j],a[r])]
        r+=1
    return r
for d in range(2,9):
    r=d*(d-1)//2
    p=d*d-r-1
    lower=[(i,j) for i in range(d) for j in range(i)]
    coords=lower+[(i,i) for i in range(1,d)]
    rows=[]
    for i,j in coords:
        for unit in (1,1j):
            K=[[0]*d for _ in range(d)]
            H=[[0]*d for _ in range(d)]
            if i==j: H[i][i]=unit
            else: K[i][j],K[j][i]=unit,-unit.conjugate()
            D=[[a+1 if a==b else 0 for b in range(d)] for a in range(d)]
            for a,b in coords:
                H[a][b]+=sum(K[a][k]*D[k][b]-D[a][k]*K[k][b] for k in range(d))
            rows.append([int(v) for a,b in coords for v in (H[a][b].real,H[a][b].imag)])
    assert rank(rows)==2*p
    spec=[F(1,r+1)]*(r+1)+[F(0)]*p
    assert sum(spec[-p:]) < spec[0] == sum(spec[-p-1:])
    assert all(any(i>j for i,j in enumerate(perm)) or perm==tuple(range(d))
               for perm in permutations(range(d)))
    print('d',d,'real rank',2*p,'LS count',p,'counterexample rank',r+1)
