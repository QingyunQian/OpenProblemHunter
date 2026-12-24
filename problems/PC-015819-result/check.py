def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt
from random import Random
r=Random(203)
def dot(a,b):return sum(x.conjugate()*y for x,y in zip(a,b))
def unit(v):return [x/sqrt(dot(v,v).real) for x in v]
for n in (4,8,16,32):
    for _ in range(30):
        a,b=[unit([complex(r.gauss(0,1),r.gauss(0,1)) for i in range(n)]) for j in range(2)]
        z=dot(a,b)
        b=unit([y-z*x for x,y in zip(a,b)])
        p,q=[[(x+s*y)/sqrt(2) for x,y in zip(a,b)] for s in (1,-1)]
        ids=list(range(n))
        r.shuffle(ids)
        def app(x):return [x[j]*(1j)**j for j in ids]
        x,y=dot(a,app(b)),dot(b,app(a))
        check(abs(dot(p,app(p))-dot(q,app(q))-x-y)<1e-12)
        check(abs(x+y)<=abs(x)+abs(y)+1e-13)
print("120 two-frame identities including complex cross phases passed")
