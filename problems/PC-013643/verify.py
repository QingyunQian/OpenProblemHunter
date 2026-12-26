"""Exact local compatibility matrices for periodic divergence-free strains."""
from itertools import combinations_with_replacement as multi
from fractions import Fraction as Q
from functools import lru_cache

D=range(3)
cols=[v for n in (1,2,3) for v in multi(D,n)]
# u = sum a sin(k.x)+b cos(k.x)
waves=[
    ((1,0,0),(0,1,2),(0,2,-1)),
    ((0,1,0),(2,0,-1),(3,0,1)),
    ((0,0,1),(1,2,0),(1,-3,0)),
    ((1,1,0),(1,-1,1),(2,-2,3)),
    ((1,0,1),(2,3,-2),(1,-1,-1)),
    ((0,1,1),(3,1,-1),(2,-1,1)),
    ((1,-1,1),(3,4,1),(1,3,2)),
    ((2,1,-1),(1,-1,1),(1,2,4)),
]
for k,a,b in waves:
    if any(sum(i*j for i,j in zip(k,w)) for w in (a,b)):
        raise ArithmeticError("divergence")
@lru_cache(None)
def S(i,j,d):
    # derivative of twice the strain at the origin
    val=0
    for k,a,b in waves:
        v,s=((a,1),(b,-1),(a,-1),(b,1))[len(d)]
        for h in d:
            s*=k[h]
        val+=s*(v[i]*k[j]+v[j]*k[i])
    return val

def term(row,i,j,d,sign):
    for mask in range(1<<len(d)):
        fd=tuple(sorted(x for idx,x in enumerate(d) if mask>>idx&1))
        sd=tuple(x for idx,x in enumerate(d) if not (mask>>idx&1))
        row[fd]+=sign*S(i,j,sd)

def matrix():
    rows=[]
    for extra in [(),(0,),(1,),(2,)]:
        for i,j in multi(D,2):
            row={d:0 for d in cols+[()]}
            for a,b,t in [((i+1)%3,(i+2)%3,1),((i+2)%3,(i+1)%3,-1)]:
                for c,d,r in [((j+1)%3,(j+2)%3,1),((j+2)%3,(j+1)%3,-1)]:
                    term(row,b,d,(a,c)+extra,r*t)
            if row[()]!=0:
                raise ArithmeticError("constant multiplier")
            rows.append([row[x] for x in cols])
    return rows

def eliminate(A):
    B=[list(map(Q,r)) for r in A]
    order=list(range(len(B)))
    row=0
    det=1
    for col in range(len(cols)):
        t=next((i for i in range(row,len(B)) if B[i][col]),None)
        if t is None:
            continue
        B[t],B[row]=B[row],B[t]
        order[t],order[row]=order[row],order[t]
        v=B[row][col]
        det*=v
        for i in range(row+1,len(B)):
            if B[i][col]:
                h=B[i][col]/v
                B[i]=[p-h*q for p,q in zip(B[i],B[row])]
        row+=1
    return row, order[:row], det
A=matrix()
r,idx,h=eliminate(A)
print("twice strain",[[S(i,j,()) for j in D] for i in D])
print("matrix",len(A),len(cols),"rank",r)
print("ordered row indices (zero based)",idx)
print("minor",h)
if r!=19 or not h or eliminate([A[i] for i in idx])[2]!=h:
    raise ArithmeticError("no certificate")
