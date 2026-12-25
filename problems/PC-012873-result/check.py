def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from math import sin,pi,cos
from fractions import Fraction as F
from functools import lru_cache
for q in [2,3,4,7]:
    a,b=q*(q+1)//2,q*(q-1)//2
    check(F(a*a-b*b,a*a+b*b)==F(2*q,q*q+1))
for n in range(3,12):
    for j in range(1,n):
        f=lambda i:sin(pi*i/n)
        check(abs((f(j-1)+f(j+1))/2-f(j)*cos(pi/n))<1e-12)
def peel(w):
    ans=0
    while set(w)=={0,1,2}:
        p={w.index(x) for x in range(3)}
        for j in reversed(range(len(w))):
            if any(i>j and abs(w[i]-w[j])<=1 for i in p):p.add(j)
        ans+=1
        w=tuple(x for j,x in enumerate(w) if j not in p)
    return ans
@lru_cache(None)
def optimum(w,seen=0):
    if not w:return 0
    out=0
    for i,x in enumerate(w):
        if any(abs(x-y)<=1 for y in w[:i]):continue
        done=seen|(1<<x)
        out=max(out,int(done==7)+optimum(w[:i]+w[i+1:],0 if done==7 else done))
    return out
for w in product(range(3),repeat=7):
    check(peel(w)==optimum(w))
    c=F(2,5)
    d={1:F(1)}
    for x in w:
        x+=1
        a=d.pop(x,0)
        if a:
            for y in (x-1,x+1):d[y]=d.get(y,0)+a*c
    check(sum(d.get(i,0) for i in (1,2,3))>=c**sum(i<2 for i in w))
print("parity and sine checks, 2187 schedules and swap lower bounds")
