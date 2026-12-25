def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations
from math import comb
# trace polynomials. D_7(s)+D_7(-1-s)+1 has degree six.
D=[[2],[0,1]]
for j in range(2,8):
    c=[0]+D[-1]
    for k,x in enumerate(D[-2]): c[k]-=x
    D.append(c)
e=D[7].copy()
e[0]+=1
for j,x in enumerate(D[7]):
    for k in range(j+1): e[k]+=x*(-1)**j*comb(j,k)
check(e[-1]==0 and e[-2]==-7)
print("eliminant low to high",e)
for L in (5,6,7,8,10):
    def cross(i):
        x,y=divmod(i,L)
        return sum(1<<(((x+a)%L)*L+(y+b)%L) for a,b in [(0,0),(1,0),(-1,0),(0,1),(0,-1)])
    B=list(map(cross,range(L*L)))
    # enumerate only disjoint tilings
    def w(p):
        out={}
        def visit(i,mask,left):
            if left==0:
                out[mask]=out.get(mask,0)+1
                return
            for j in range(i,len(B)):
                if not B[j]&mask:
                    visit(j+1,mask|B[j],left-1)
        visit(0,0,p)
        return out
    top=5 if L==5 else (3 if L<=8 else 2)
    W=[w(p) for p in range(top+1)]
    if L==5: check(W[5]=={(1<<25)-1:10})
    print(L,[sum(d.values()) for d in W],max(v for d in W for v in d.values()))
    if L>=7:
        a,b=0,(L//2)*L+L//2
        def box(i):
            return sum(1<<j for j in range(L*L)
                       if all((r-s)%L in [0,1,2,L-1,L-2] for r,s in zip(divmod(i,L),divmod(j,L))))
        for i in (a,b):
            for p in range(1,len(W)):
                def project(d,bits):
                    return {x^bits:c for x,c in d.items() if x&box(i)==bits}
                check(project(W[p],B[i])==project(W[p-1],0))
print("coherent single-island identities verified")
