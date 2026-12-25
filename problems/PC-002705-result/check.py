def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb,factorial
# Euler zigzag numbers by the position of the largest entry
E=[1,1]
for n in range(2,41):
    E.append(sum(comb(n-1,i)*E[i]*E[n-1-i] for i in range(1,n,2)))
p=[F(z,factorial(n)) for n,z in enumerate(E)]
for N in range(4,21,2):
    mask=(1<<N)-1
    A=sum(1<<i for i in range(0,N,2))
    def rot(x):return ((x<<1)&mask)|(x>>(N-1))
    levels=[[] for j in range(N+1)]
    for x in range(1<<N):
        if not x&rot(x):
            y=x^A
            levels[y.bit_count()].append(y)
    f={0:1}
    for k in range(1,N+1):
        for y in levels[k]:
            f[y]=sum(f.get(y^(1<<i),0) for i in range(N) if y>>i&1)
    rem=lambda y:f[rot(mask^y)]
    check(F(f[mask],factorial(N))==p[N-1]/2)
    count=0
    for k,S in enumerate(levels):
        check(sum(f[y]*rem(y) for y in S)==f[mask])
        for y in S:
            up=down=F(0)
            for i in range(N):
                t=y^(1<<i)
                if t not in f:continue
                if y>>i&1:
                    down+=F(k*f[t],f[y])
                    continue
                up+=F((N-k)*rem(t),rem(y))
                w=F((N-k)*(k+1)*rem(t)*f[y],rem(y)*f[t])
                x=(y^A)|(1<<i)
                def gap(sign):
                    return next((j for j in range(1,N//2) if not x>>((i+2*sign*j)%N)&1),None)
                r,s=gap(1),gap(-1)
                h=2 if r is None else p[2*r-1]*p[2*s-1]/p[2*r+2*s-1]
                check(w==h and 2<=w<=3)
                count+=1
            check(up==N-k and down==k)
    print(N,len(f),count,'edges and both flows exact')
