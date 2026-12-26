"""Rational regression tests for the pair elimination. Standard library only."""
from fractions import Fraction as F
from random import Random

def norm(v):
    return sum(x*x for x in v)

def dist2(v, columns):
    # Exact squared distance to the range. No invertibility hypothesis.
    q=[]
    def subtract(z):
        for u in q:
            a=sum(i*j for i,j in zip(u,z))/norm(u)
            z=[i-a*j for i,j in zip(z,u)]
        return z
    for c in columns:
        r=subtract(c)
        if norm(r):
            q.append(r)
    return norm(subtract(v))

def unit(n,i):
    return [F(j==i) for j in range(n)]

def check(x):
    if not x:
        raise ArithmeticError("primal/dual mismatch")

def run(d,e,v,s):
    # v is a vector on C^d tensor C^e with rational real coordinates.
    # The projection keeps the first s rows. Real data imply real optima.
    u=v[:s*e]+[F(0)]*((d-s)*e)
    p=norm(u)
    lhs=[]
    for j in range(e):
        for k in range(e):
            # (Zu,Z^*v) for a right factor matrix unit |j><k|.
            lhs.append(([u[i*e+k]*a for i in range(d) for a in unit(e,j)],
                        [v[i*e+j]*a for i in range(d) for a in unit(e,k)]))
    rhs=[]
    for i in range(d):
        for h in range(d):
            # (A^*v,Au) for a left factor matrix unit |i><h|.
            rhs.append(([a*v[i*e+j] for a in unit(d,h) for j in range(e)],
                        [a*u[h*e+j] for a in unit(d,i) for j in range(e)]))
    for b in [F(1,10),F(1,2),F(3,4),F(99,100)]:
        t=b*b/(1+b*b)
        z=[F(0)]*(d*e)
        a=dist2([-x/(1-t) for x in u]+z,[x+[b*w for w in y] for x,y in lhs])
        h=p-p/(1-t)+(1-t)*a
        g=p-dist2(u+z,[x+[w/b for w in y] for x,y in rhs])/(1-t)
        check(h==g and 0<=h<=t*(norm(v)-p))

if __name__=='__main__':
    rng=Random(14969)
    count=0
    for d,e in ((2,2),(2,3),(3,2),(3,3),(4,2)):
        for v in (unit(d*e,0),[F(1)]*(d*e),[F(rng.randrange(-4,5)) for _ in range(d*e)]):
            for s in range(d+1):
                run(d,e,v,s)
                count+=4
    print("exact primal and dual values agree:",count)
    print("zero, identity and intermediate projectors included")
