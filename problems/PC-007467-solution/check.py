# SPDX-License-Identifier: Apache-2.0
"""Exact finite-field specialization and univariate gcd certificates."""
from itertools import product,combinations
from random import Random
p=1000003
pairs=list(combinations(range(4),2))

def add(X,Y,a=1,b=1):
    return tuple((a*x+b*y)%p for x,y in zip(X,Y))

def wedge(U,V):
    return tuple((U[i]*V[j]-U[j]*V[i])%p for i,j in pairs)

def dot(X,Y):
    return sum(s*x*y for s,x,y in zip((1,-1,1,1,-1,1),X,reversed(Y)))%p

def tw(A,B,R,z):
    u=add(*A,b=z)
    U,V=[wedge(u,b) for b in B]
    return add(U,V,-dot(V,R),dot(U,R))

def fp(A,B,R,z):
    a,b=wedge(*A),wedge(*B)
    v=add(a,b,b=z)
    return add(v,R,dot(v,R),-z*dot(a,b))

def middle_disc(op,A,B,R,D):
    a,b,c=[dot(op(A,B,R,z),D) for z in (0,1,-1)]
    return ((b-c)**2-8*a*(b+c-2*a))*pow(4,-1,p)%p

def trim(f):
    while f and not f[-1]:
        f.pop()
    return f

def gcd(f,g):
    f,g=trim(f[:]),trim(g[:])
    while g:
        while len(f)>=len(g):
            q=f[-1]*pow(g[-1],-1,p)%p
            i=len(f)-len(g)
            for j,v in enumerate(g):
                f[i+j]=(f[i+j]-q*v)%p
            trim(f)
        f,g=g,f
    return f

def verify(L):
    rng=Random(593+L)
    def line():
        return [tuple(rng.randrange(1,300) for _ in range(4)) for _ in range(2)]
    pairsAB=[(line(),line()) for _ in range(L)]
    C,D=wedge(*line()),wedge(*line())
    t={}
    for A,B in pairsAB:
        assert middle_disc(fp,A,B,C,D)==middle_disc(tw,A,B,C,D)!=0
        for op,sgn in [(fp,-1),(tw,1)]:
            r=add(op(A,B,C,1),op(A,B,C,-1),1,-1)
            target=8*sgn*dot(wedge(*A),C)*dot(wedge(*B),C)*dot(wedge(*A),wedge(*B))
            assert (dot(r,r)-target)%p==0
    for z in product([0,1,-1],repeat=L):
        R=C
        for (A,B),v in zip(pairsAB,z):
            R=tw(A,B,R,v)
        t[z]=dot(R,D)
    for i,j in product(range(L),repeat=2):
        if i==j:
            continue
        mat=[[] for _ in range(3)]
        for others in product([0,1,-1],repeat=L-2):
            for h,y in enumerate([0,1,-1]):
                z=list(others)
                z.insert(min(i,j),None)
                z.insert(max(i,j),None)
                z[j]=y
                values=[]
                for x in [0,1,-1]:
                    z[i]=x
                    values.append(t[tuple(z)])
                a,b,c=values
                mat[h].append([2*a%p,(b-c)%p,(b+c-2*a)%p])
        g=[]
        infinity=False
        for r,s in combinations(range(3),2):
            for a,b in combinations(range(len(mat[0])),2):
                m=[0]*5
                for k,l in product(range(3),repeat=2):
                    m[k+l]=(m[k+l]+mat[r][a][k]*mat[s][b][l]-mat[r][b][k]*mat[s][a][l])%p
                infinity |= m[4]!=0
                g=gcd(g,m)
        assert len(g)==1 and infinity
    print(L,L*(L-1),"ordered flattenings: gcd 1, no root at infinity")
assert all(p%d for d in range(2,1001))
for n in [4,5]:
    verify(n)
print("endpoint norms and middle discriminants verified")
