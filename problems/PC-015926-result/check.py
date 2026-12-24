def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,pi,sin,cos
from itertools import product
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def norm(x):return sqrt(dot(x,x))
def unit(x):return tuple(a/norm(x) for a in x)
t=(1+sqrt(5))/2
for N in (4,6):
    if N==4: A=[unit((1,a,b)) for a,b in product([-1,1],repeat=2)]
    else:A=[unit(x[i:]+x[:i]) for x in [(0,1,t),(0,1,-t)] for i in range(3)]
    alpha=(N-3)/(3*(N-1))
    for v in A:
        check(all(abs(dot(u,v)**2-alpha)<1e-12 for u in A if u!=v))
    for v in product(range(-4,5),repeat=3):
        if not any(v):continue
        d=unit(v)
        X=[dot(d,a)**2 for a in A]
        check(abs(sum(X)-N/3)<1e-12)
        check(abs(sum(x*x for x in X)-(6/5 if N==6 else 4*(3-2*sum(b**4 for b in d))/9))<1e-12)
        check(sum(sqrt(max(0,1-x)) for x in X)>=sqrt(2*N*(N-1)/3)-1e-12)
    print(N,"line moments and 728 test directions passed")
for m in range(3,1000):
    check(sum(2*(m-1-2*j)>=m-1 for j in range(m))*4>=m)
print("hyperbolic polynomial bound count passed through 999")
