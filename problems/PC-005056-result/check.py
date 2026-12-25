def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from itertools import permutations, product
from math import comb
from random import Random

def cap(k):
    return F(k,k+1)**(k+1)

def verify(Q,L):
    d=len(Q)
    b=[1-sum(row) for row in Q]
    v=[F(1)]+[F(0)]*(d-1)
    direct=[F(0)]
    for _ in range(L):
        direct.append(sum(x*y for x,y in zip(v,b)))
        v=[sum(v[i]*Q[i][j] for i in range(d)) for j in range(d)]
    out=[F(0)]*(L+1)
    for k in range(1,d+1):
        for sk in permutations(range(d),k):
            if sk[0]!=0:
                continue
            a=b[sk[-1]]
            for i,j in zip(sk,sk[1:]):
                a*=Q[i][j]
            if not a:
                continue
            poly=[F(a)]+[F(0)]*(L-k)
            allowed=set(range(d))
            for v0 in sk:
                f=[F(0)]
                mass={v0:F(1)}
                for _ in range(L-k):
                    nxt={j:sum(x*Q[i][j] for i,x in mass.items()) for j in allowed}
                    f.append(nxt.pop(v0))
                    mass=nxt
                for s in range(1,L-k+1):
                    poly[s]+=sum(f[j]*poly[s-j] for j in range(1,s+1))
                allowed.remove(v0)
            for i,y in enumerate(poly):
                out[k+i]+=y
    check(out==direct)
    check(all(y<cap(d) for y in direct[d+2:]))
    check(direct[d+1]<=cap(d))
    return direct[d+1]

rng=Random(712)
for d in range(1,6):
    clock=[[F(i==j,d+1)+F(d*(j==i+1),d+1) for j in range(d)] for i in range(d)]
    check(verify(clock,12)==cap(d))
    for _ in range(4):
        Q=[]
        for i in range(d):
            row=[rng.randrange(5) for j in range(d)]
            Q.append([F(x,1+sum(row)) for x in row])
        verify(Q,12)
    def prob(m):
        return comb(d+m-1,m)*F(d,d+m)**d*F(m,d+m)**m
    check(prob(1)==cap(d) and all(prob(i)>prob(i+1) for i in range(1,40)))
    print('dimension',d,'sharp cap',cap(d))

total=0
for n in range(1,13):
    for s in map(''.join,product('01',repeat=n)):
        D=next((j for j in range(1,n) if s[j:] in s[:-1]),n)
        check(s.find(s[D-1:])==D-1)
        if D>2:
            check(any(w in s for w in ('001','110','0100','1011')))
        total+=1
print('binary words',total)
